//! Reference sequences: from a FASTA file, or found by their MD5.

use super::{block::invalid, md5};
use crate::hts::{
    bam::Header,
    fai::index_file,
    file::HtsReader,
    log::{error, warning},
};
use std::{
    collections::{HashMap, VecDeque},
    io::{self, BufRead, BufReader, Read},
    ops::Deref,
    path::{Path, PathBuf},
    sync::{Arc, Mutex, PoisonError},
};

/// Gives the content of a URL.
pub type Fetch = Arc<dyn Fn(&str) -> io::Result<Vec<u8>> + Send + Sync>;

/// Bases read at once: slices follow each other.
const AHEAD: i64 = 1 << 20;
/// Parts kept in memory, and the size above which only the last one is.
const PARTS: usize = 8;
const MAX_KEPT: usize = 1 << 29;

/// Bases of a part of a sequence.
#[derive(Clone)]
pub struct Bases {
    data: Arc<Vec<u8>>,
    from: usize,
    to: usize,
}

impl From<Vec<u8>> for Bases {
    fn from(data: Vec<u8>) -> Self {
        Self {
            from: 0,
            to: data.len(),
            data: Arc::new(data),
        }
    }
}

impl Deref for Bases {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        &self.data[self.from..self.to]
    }
}

struct Sequence {
    name: Vec<u8>,
    length: i64,
    md5: Option<String>,
    file: Option<String>,
}

/// Where a sequence is in a file: `width` bases per line of `line` bytes.
#[derive(Clone, Copy)]
struct Place {
    length: i64,
    offset: u64,
    width: u64,
    line: u64,
}

struct Fasta {
    path: PathBuf,
    places: HashMap<Vec<u8>, Place>,
    /// Compressed and uncompressed offsets of the blocks of a BGZF file.
    blocks: Vec<(u64, u64)>,
}

#[derive(Clone)]
enum Source {
    File(Arc<Fasta>, Place),
    Memory(Arc<Vec<u8>>),
}

struct Part {
    tid: i32,
    start: i64,
    data: Arc<Vec<u8>>,
}

#[derive(Default)]
struct State {
    sources: HashMap<i32, Source>,
    files: HashMap<PathBuf, Arc<Fasta>>,
    open: Option<(PathBuf, HtsReader)>,
    parts: VecDeque<Part>,
    keep_all: bool,
}

pub struct References {
    sequences: Vec<Sequence>,
    given: Option<Arc<Fasta>>,
    fetch: Option<Fetch>,
    state: Mutex<State>,
}

/// Values of a field of the `@SQ` lines, by name of sequence.
fn sequence_fields(header: &Header) -> HashMap<&[u8], [Option<String>; 2]> {
    let mut found = HashMap::new();
    for line in header.text.split(|&c| c == b'\n') {
        let Some(fields) = line.strip_prefix(b"@SQ\t") else {
            continue;
        };
        let field = |key: &[u8]| {
            let mut fields = fields.split(|&c| c == b'\t');
            fields.find_map(|field| field.strip_prefix(key))
        };
        if let Some(name) = field(b"SN:") {
            let text = |key| field(key).map(|v| String::from_utf8_lossy(v).into_owned());
            found.entry(name).or_insert([text(b"M5:"), text(b"UR:")]);
        }
    }
    found
}

/// Whether a FASTA file and its index can be used.
pub fn check_reference(name: &str) -> io::Result<()> {
    Fasta::open(name).map(drop)
}

impl References {
    pub fn new(header: &Header, fetch: Option<Fetch>) -> Self {
        let mut fields = sequence_fields(header);
        let sequences = header.names.iter().zip(&header.lengths);
        let sequences = sequences
            .map(|(name, &length)| {
                let [md5, file] = fields.remove(&name[..]).unwrap_or_default();
                Sequence {
                    name: name.clone(),
                    length,
                    md5,
                    file,
                }
            })
            .collect();
        Self {
            sequences,
            given: None,
            fetch,
            state: Mutex::default(),
        }
    }

    /// Takes the sequences of a FASTA file, whose lengths prevail.
    pub fn with_file(mut self, name: &str) -> io::Result<Self> {
        let fasta = Arc::new(Fasta::open(name)?);
        for sequence in &mut self.sequences {
            let Some(place) = fasta.places.get(&sequence.name) else {
                continue;
            };
            if place.length > 0 && place.length != sequence.length {
                warning!(
                    "sanitise_SQ_lines",
                    "Header @SQ length mismatch for ref {}, {} vs {}",
                    String::from_utf8_lossy(&sequence.name),
                    sequence.length,
                    place.length
                );
                sequence.length = place.length;
            }
        }
        self.given = Some(fasta);
        Ok(self)
    }

    pub fn len(&self) -> usize {
        self.sequences.len()
    }

    pub fn name(&self, tid: i32) -> String {
        let sequence = usize::try_from(tid).ok();
        let sequence = sequence.and_then(|tid| self.sequences.get(tid));
        sequence.map_or("?".into(), |s| {
            String::from_utf8_lossy(&s.name).into_owned()
        })
    }

    fn sequence(&self, tid: i32) -> io::Result<&Sequence> {
        let sequence = usize::try_from(tid).ok();
        let sequence = sequence.and_then(|tid| self.sequences.get(tid));
        sequence.ok_or_else(|| invalid(format!("unknown reference number {tid}")))
    }

    pub fn length(&self, tid: i32) -> io::Result<i64> {
        self.sequence(tid).map(|sequence| sequence.length)
    }

    pub fn md5(&self, tid: i32) -> io::Result<Option<&str>> {
        self.sequence(tid).map(|sequence| sequence.md5.as_deref())
    }

    /// The whole of a sequence, which stays in memory: reads that are not sorted
    /// go from one sequence to another.
    pub fn get_all(&self, tid: i32) -> io::Result<Bases> {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        state.keep_all = true;
        drop(state);
        self.get(tid, 0, i64::MAX)
    }

    /// Bases from `start` to `end`, or to the end of the sequence.
    pub fn get(&self, tid: i32, start: i64, end: i64) -> io::Result<Bases> {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        let state = &mut *state;
        let unable = |e: io::Error| {
            let what = format!("{}:{}-{end}", self.name(tid), start + 1);
            io::Error::new(e.kind(), format!("Unable to fetch reference {what}: {e}"))
        };
        let source = match state.sources.get(&tid) {
            Some(source) => source.clone(),
            None => {
                let source = self.find(tid, state).map_err(unable)?;
                state.sources.insert(tid, source.clone());
                source
            }
        };
        let length = source.length();
        let end = end.min(length).max(start);
        let start = start.min(end);
        let cut = |part: &Part| Bases {
            data: part.data.clone(),
            from: (start - part.start) as usize,
            to: (end - part.start) as usize,
        };
        let covers = |part: &Part| {
            let last = part.start + part.data.len() as i64;
            part.tid == tid && part.start <= start && end <= last
        };
        if let Some(i) = state.parts.iter().position(covers) {
            return Ok(cut(&state.parts[i]));
        }
        let part = match &source {
            Source::Memory(data) => Part {
                tid,
                start: 0,
                data: data.clone(),
            },
            Source::File(fasta, place) => {
                let last = end.max(start.saturating_add(AHEAD)).min(length);
                let data = fasta.read(place, start, last, &mut state.open);
                Part {
                    tid,
                    start,
                    data: Arc::new(data.map_err(unable)?),
                }
            }
        };
        let bases = cut(&part);
        if !state.keep_all {
            state.parts.truncate(PARTS - 1);
            if state.parts.iter().map(|p| p.data.len()).sum::<usize>() > MAX_KEPT {
                state.parts.clear();
            }
        }
        state.parts.push_front(part);
        Ok(bases)
    }

    /// Looks for a sequence in the given file, then by its MD5, then in the file
    /// that the header names.
    fn find(&self, tid: i32, state: &mut State) -> io::Result<Source> {
        let sequence = self.sequence(tid)?;
        if let Some(fasta) = &self.given {
            if let Some(place) = fasta.places.get(&sequence.name) {
                return Ok(Source::File(fasta.clone(), *place));
            }
            warning!(
                "cram_get_ref",
                "Reference file given, but ref '{}' not present",
                self.name(tid)
            );
        }
        if let Some(md5) = &sequence.md5 {
            if let Some(source) = self.find_md5(md5)? {
                return Ok(source);
            }
        }
        let missing = |reason| io::Error::new(io::ErrorKind::NotFound, reason);
        let Some(file) = &sequence.file else {
            return Err(missing("no such sequence in the known places"));
        };
        if file.contains("://") && !file.starts_with("file:") {
            return Err(missing(
                "UR tags pointing to remote files are not supported",
            ));
        }
        let file = file.strip_prefix("file:").unwrap_or(file);
        let fasta = match state.files.get(Path::new(file)) {
            Some(fasta) => fasta.clone(),
            None => {
                let fasta = Arc::new(Fasta::open(file)?);
                state.files.insert(file.into(), fasta.clone());
                fasta
            }
        };
        let place = fasta.places.get(&sequence.name).copied();
        place
            .map(|place| Source::File(fasta, place))
            .ok_or_else(|| missing("no such sequence in the file of the header"))
    }

    fn find_md5(&self, name: &str) -> io::Result<Option<Source>> {
        let variable = |name| std::env::var(name).ok().filter(|value| !value.is_empty());
        let cache = variable("REF_CACHE").map(|pattern| expand(&pattern, name));
        if let Some(cache) = cache.as_ref().filter(|path| Path::new(path).is_file()) {
            return whole_file(cache).map(Some);
        }
        let places = variable("REF_PATH").or_else(|| variable("RAWDATA"));
        for place in search_path(&places.unwrap_or_default()) {
            let place = place.strip_prefix('|').unwrap_or(&place);
            let url = place.strip_prefix("URL=");
            if url.is_none() && !is_remote(place) {
                let path = expand(place, name);
                if Path::new(&path).is_file() {
                    return whole_file(&path).map(Some);
                }
                continue;
            }
            let url = url.unwrap_or(place);
            let url = if url.contains("%s") {
                url.replacen("%s", name, 1)
            } else {
                format!("{}/{name}", url.trim_end_matches('/'))
            };
            let data = match (url.strip_prefix("file:"), &self.fetch) {
                (Some(path), _) => std::fs::read(path),
                (None, Some(fetch)) => fetch(&url),
                (None, None) => continue,
            };
            let mut data = match data {
                Ok(data) => data,
                Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
                Err(e) => {
                    warning!("find_file_url", "Failed to open reference \"{url}\": {e}");
                    continue;
                }
            };
            data.make_ascii_uppercase();
            if let Some(cache) = cache.filter(|_| !url.starts_with("file:")) {
                if md5::hex(md5::digest(&data)) != name {
                    return Err(invalid("Mismatching md5sum for downloaded reference"));
                }
                if let Err(e) = store(Path::new(&cache), &data) {
                    // The sequence is there all the same.
                    error!(
                        "cram_populate_ref",
                        "Creating reference at {cache} failed: {e}"
                    );
                }
            }
            return Ok(Some(Source::Memory(Arc::new(data))));
        }
        Ok(None)
    }
}

fn is_remote(place: &str) -> bool {
    let schemes = ["http:", "https:", "ftp:", "s3:", "gs:"];
    schemes.iter().any(|scheme| place.starts_with(scheme))
}

/// A file that holds the bases of one sequence and nothing else.
fn whole_file(path: &str) -> io::Result<Source> {
    let length = std::fs::metadata(path)?.len();
    let place = Place {
        length: length as i64,
        offset: 0,
        width: length.max(1),
        line: length.max(1),
    };
    let fasta = Fasta {
        path: path.into(),
        places: HashMap::new(),
        blocks: Vec::new(),
    };
    Ok(Source::File(Arc::new(fasta), place))
}

/// Writes a file that appears once it is complete.
fn store(path: &Path, data: &[u8]) -> io::Result<()> {
    let folder = path.parent().unwrap_or(Path::new("."));
    std::fs::create_dir_all(folder)?;
    let mut file = tempfile::NamedTempFile::new_in(folder)?;
    io::Write::write_all(&mut file, data)?;
    file.persist(path).map(drop).map_err(|e| e.error)
}

/// Puts an MD5 in a pattern: `%2s` takes its next two letters and `%s` all that
/// remain. What the pattern does not take is a file name in it.
fn expand(pattern: &str, name: &str) -> String {
    let mut out = String::new();
    let mut name = name;
    let mut rest = pattern;
    while let Some((before, after)) = rest.split_once('%') {
        out.push_str(before);
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        let Some(end) = after[digits..].strip_prefix('s') else {
            out.push('%');
            rest = after;
            continue;
        };
        let size = after[..digits].parse().unwrap_or(name.len());
        let (taken, left) = name.split_at(size.min(name.len()));
        out.push_str(taken);
        name = left;
        rest = end;
    }
    out.push_str(rest);
    if !name.is_empty() && !out.is_empty() && !out.ends_with('/') {
        out.push('/');
    }
    out + name
}

/// Splits a list of places, where `::` stands for `:`. The current folder ends
/// the list.
fn search_path(list: &str) -> Vec<String> {
    let separator = if cfg!(windows) { ';' } else { ':' };
    let mut places = vec![String::new()];
    let mut rest = list;
    while let Some(c) = rest.chars().next() {
        let last = places.last_mut();
        let place = last.filter(|p| p.is_empty() && separator == ':');
        // The colons of a URL, up to its path, do not separate places.
        let url = rest.trim_start_matches('|').trim_start_matches("URL=");
        if let Some(place) = place.filter(|_| is_remote(url)) {
            let host = rest.find("//").map_or(0, |i| i + 2);
            let path = rest[host..].find('/').map_or(rest.len(), |i| host + i);
            place.push_str(&rest[..path]);
            rest = &rest[path..];
            continue;
        }
        if let Some(after) = rest.strip_prefix("::") {
            places
                .iter_mut()
                .last()
                .into_iter()
                .for_each(|p| p.push(':'));
            rest = after;
            continue;
        }
        if c == separator {
            places.push(String::new());
        } else {
            places.iter_mut().last().into_iter().for_each(|p| p.push(c));
        }
        rest = &rest[c.len_utf8()..];
    }
    places.retain(|place| !place.is_empty());
    places.push("./".into());
    places
}

impl Source {
    fn length(&self) -> i64 {
        match self {
            Self::File(_, place) => place.length,
            Self::Memory(data) => data.len() as i64,
        }
    }
}

impl Fasta {
    /// Opens a FASTA file, which can be given by its index, or with it after
    /// `##idx##`. The index is built if it is missing.
    fn open(name: &str) -> io::Result<Self> {
        let name = name.strip_prefix("file://").unwrap_or(name);
        let (path, index) = match name.split_once("##idx##") {
            Some((path, index)) => (path, index.to_string()),
            None => match name.strip_suffix(".fai") {
                Some(path) => (path, name.to_string()),
                None => (name, format!("{name}.fai")),
            },
        };
        let failed = |what: &str, name: &str, e: io::Error| {
            error!("refs_load_fai", "Failed to open {what} file '{name}'");
            io::Error::new(
                e.kind(),
                format!("Failed to open {what} file '{name}': {e}"),
            )
        };
        if !Path::new(&index).exists() {
            index_file(Path::new(path), Some(Path::new(&index)), None)
                .map_err(|e| failed("reference", path, e))?;
        }
        let (file, _) =
            HtsReader::open(Path::new(path), 1).map_err(|e| failed("reference", path, e))?;
        let blocks = match file {
            HtsReader::Plain(_) => Vec::new(),
            HtsReader::Bgzf(_) => {
                let index = format!("{path}.gzi");
                block_index(&index).map_err(|e| failed("index", &index, e))?
            }
            HtsReader::Gzip(..) => return Err(invalid("gzip references have no index")),
        };
        let lines = std::fs::File::open(&index).map_err(|e| failed("index", &index, e))?;
        let mut places = HashMap::new();
        for line in BufReader::new(lines).split(b'\n') {
            let line = line?;
            let mut fields = line.split(|c| c.is_ascii_whitespace());
            let name = fields.next().unwrap_or_default().to_vec();
            let mut number = || -> u64 {
                let field = fields.find(|field| !field.is_empty()).unwrap_or_default();
                let text = std::str::from_utf8(field).unwrap_or_default();
                text.parse().unwrap_or(0)
            };
            let place = Place {
                length: number() as i64,
                offset: number(),
                width: number().max(1),
                line: number().max(1),
            };
            places.entry(name).or_insert(place);
        }
        Ok(Self {
            path: path.into(),
            places,
            blocks,
        })
    }

    /// Reads the bases from `start` to `end`, as capital letters.
    fn read(
        &self,
        place: &Place,
        start: i64,
        end: i64,
        open: &mut Option<(PathBuf, HtsReader)>,
    ) -> io::Result<Vec<u8>> {
        if start >= end {
            return Ok(Vec::new());
        }
        let file = match open {
            Some((path, file)) if *path == self.path => file,
            _ => {
                let (file, _) = HtsReader::open(&self.path, 1)?;
                &mut open.insert((self.path.clone(), file)).1
            }
        };
        let offset = |n: i64| {
            let n = n as u64;
            place.offset + n / place.width * place.line + n % place.width
        };
        let (first, last) = (offset(start), offset(end - 1) + 1);
        match file {
            HtsReader::Bgzf(_) => {
                let block = self.blocks.partition_point(|&(_, at)| at <= first);
                let (packed, at) = match block {
                    0 => (0, 0),
                    n => self.blocks[n - 1],
                };
                file.seek(packed << 16)?;
                io::copy(&mut file.take(first - at), &mut io::sink())?;
            }
            _ => file.seek(first)?,
        }
        let mut data = Vec::new();
        file.take(last.saturating_sub(first))
            .read_to_end(&mut data)?;
        let mut bases = Vec::with_capacity((end - start) as usize);
        let mut rest = &data[..];
        let mut size = (place.width - start as u64 % place.width) as usize;
        let gap = place.line.saturating_sub(place.width) as usize;
        while !rest.is_empty() {
            let line = &rest[..size.min(rest.len())];
            bases.extend(line.iter().map(u8::to_ascii_uppercase));
            rest = &rest[(size + gap).min(rest.len())..];
            size = place.width as usize;
        }
        if bases.len() as i64 == end - start {
            Ok(bases)
        } else {
            Err(invalid("Malformed reference file"))
        }
    }
}

/// Reads a `.gzi` index. The first block is not in it.
fn block_index(name: &str) -> io::Result<Vec<(u64, u64)>> {
    let bytes = std::fs::read(name)?;
    let mut numbers = bytes.chunks_exact(8).map(|b| {
        let mut n = [0; 8];
        n.copy_from_slice(b);
        u64::from_le_bytes(n)
    });
    let count = numbers.next().unwrap_or(0) as usize;
    let mut blocks = Vec::with_capacity(count.min(bytes.len() / 16));
    while let (Some(packed), Some(at)) = (numbers.next(), numbers.next()) {
        blocks.push((packed, at));
    }
    if blocks.len() == count {
        Ok(blocks)
    } else {
        Err(invalid("truncated index"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn patterns_take_the_letters_of_the_name() {
        assert_eq!(expand("/c/%2s/%2s/%s", "0123456789"), "/c/01/23/456789");
        assert_eq!(expand("/c/%2s", "0123"), "/c/01/23");
        assert_eq!(expand("dir", "0123"), "dir/0123");
        assert_eq!(expand("100%/%s", "01"), "100%/01");
    }

    #[test]
    #[cfg(not(windows))]
    fn places_can_be_urls() {
        let list = "/a::b:http://host:80/x/%s:|URL=http://h/%s::c:/d";
        let expected = [
            "/a:b",
            "http://host:80/x/%s",
            "|URL=http://h/%s:c",
            "/d",
            "./",
        ];
        assert_eq!(search_path(list), expected);
    }

    #[test]
    fn bases_are_read_across_lines() -> io::Result<()> {
        let folder = tempfile::tempdir()?;
        let path = folder.path().join("a.fa");
        std::fs::write(&path, ">x\nACgT\nNNAC\nG\n>y\nTT\n")?;
        let header = Header::new(
            b"@SQ\tSN:x\tLN:9\n@SQ\tSN:y\tLN:2\n".to_vec(),
            vec![b"x".to_vec(), b"y".to_vec()],
            vec![9, 2],
        );
        let name = path.to_string_lossy();
        let refs = References::new(&header, None).with_file(&name)?;
        for (start, end, expected) in [(0, 9, "ACGTNNACG"), (3, 5, "TN"), (5, 90, "NACG")] {
            assert_eq!(&*refs.get(0, start, end)?, expected.as_bytes());
        }
        assert_eq!(&*refs.get(1, 1, 2)?, b"T");
        assert!(refs.get(2, 0, 1).is_err());
        let default_index = folder.path().join("a.fa.fai");
        let custom = folder.path().join("custom.fai");
        std::fs::rename(&default_index, &custom)?;
        let explicit = format!("{name}##idx##{}", custom.display());
        let refs = References::new(&header, None).with_file(&explicit)?;
        assert_eq!(&*refs.get(1, 0, 2)?, b"TT");
        assert!(!default_index.exists());
        Ok(())
    }
}

//! CRAM files written record by record.

use super::{
    block::{content, push_block, ContainerHeader, Packed},
    encode::{Batch, Encoding},
    md5,
    options::{Embed, Options},
    pack::{Kind, Packer},
    read::read_groups,
    refs::References,
    Setup,
};
use crate::hts::{
    bam::{Header, Record},
    bgzf,
    file::HtsWriter,
    log::warning,
};
use std::{
    collections::{HashMap, VecDeque},
    io::{self, Write},
    panic::{catch_unwind, AssertUnwindSafe},
    sync::{mpsc, Arc, Mutex},
};

const END_2: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];
const END_3: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// Room left after the header, so that it can be changed in place.
const MAX_PADDING: usize = 10_000;

/// A container being encoded, whose records come back to be used again.
type Job = mpsc::Receiver<(io::Result<Vec<u8>>, Batch)>;

pub struct CramWriter {
    out: HtsWriter,
    setup: Setup,
    /// None until the header is written.
    encoding: Option<Arc<Encoding>>,
    batch: Batch,
    /// Bases and tags of the slice, in bytes.
    size: usize,
    /// Records of the last slice, 0 if there is none.
    before: usize,
    counter: i64,
    spare: Vec<Batch>,
    jobs: VecDeque<Job>,
    pool: Option<Arc<rayon::ThreadPool>>,
    /// Whether the next container can have several references.
    several: bool,
    /// Whether positions go back on a reference.
    unsorted: bool,
    failed: bool,
}

fn unsupported((major, minor): (u8, u8)) -> io::Error {
    io::Error::new(
        io::ErrorKind::Unsupported,
        format!("CRAM version {major}.{minor} cannot be written"),
    )
}

/// The path of a file as other programs can open it from anywhere.
fn full_path(name: &str) -> String {
    if name.contains("://") {
        return name.to_string();
    }
    let path = std::path::absolute(name);
    path.map_or(name.into(), |path| path.to_string_lossy().into_owned())
}

/// Gives a value to a field of a header line, at the end if it is new.
fn set_field(line: &mut Vec<u8>, key: &[u8], value: &str) {
    let mut fields: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
    let field = [key, value.as_bytes()].concat();
    match fields.iter_mut().skip(1).find(|old| old.starts_with(key)) {
        Some(old) => *old = &field,
        None => fields.push(&field),
    }
    *line = fields.join(&b'\t');
}

/// Text of a header, with a line for each sequence.
fn whole_text(header: &Header) -> Vec<u8> {
    let mut text = header.text.clone();
    if !text
        .split(|&c| c == b'\n')
        .any(|line| line.starts_with(b"@SQ\t"))
    {
        for (name, length) in header.names.iter().zip(&header.lengths) {
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(format!("\tLN:{length}\n").as_bytes());
        }
    }
    text
}

/// Adds to the `@SQ` lines the MD5 of the sequences, and the file they are in.
/// False if a sequence is not found.
fn describe_references(
    text: &mut Vec<u8>,
    header: &Header,
    refs: &References,
    options: &Options,
) -> io::Result<bool> {
    let file = options.reference.as_deref().map(full_path);
    let mut out = Vec::with_capacity(text.len());
    let mut complete = true;
    for line in text.split_inclusive(|&c| c == b'\n') {
        let mut line = line.strip_suffix(b"\n").unwrap_or(line).to_vec();
        let field = |key: &[u8]| {
            let mut fields = line.split(|&c| c == b'\t');
            fields.find_map(|field| field.strip_prefix(key))
        };
        let name = field(b"SN:").filter(|_| line.starts_with(b"@SQ\t"));
        if let Some(tid) = name.and_then(|name| header.tid(name).ok()?) {
            let known = field(b"M5:").is_some();
            if complete && !known {
                match refs.get(tid, 0, i64::MAX) {
                    Ok(bases) => set_field(&mut line, b"M5:", &md5::hex(md5::digest(&bases))),
                    Err(e) if options.embed_ref != Embed::Auto => return Err(e),
                    Err(_) => complete = false,
                }
            }
            if let Some(file) = file.as_ref().filter(|_| complete) {
                set_field(&mut line, b"UR:", file);
            }
        }
        out.append(&mut line);
        out.push(b'\n');
    }
    *text = out;
    Ok(complete)
}

impl CramWriter {
    pub fn new(out: HtsWriter, setup: Setup) -> io::Result<Self> {
        let version = setup.options.version;
        if version.0 < 2 {
            return Err(unsupported(version));
        }
        let pool = bgzf::pool(setup.threads);
        Ok(Self {
            out,
            setup,
            encoding: None,
            batch: Batch::default(),
            size: 0,
            before: 0,
            counter: 0,
            spare: Vec::new(),
            jobs: VecDeque::new(),
            pool,
            several: false,
            unsorted: false,
            failed: false,
        })
    }

    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let options = self.setup.options.clone();
        let mut text = whole_text(header);
        let load = |header: &Header| -> io::Result<References> {
            let refs = References::new(header, self.setup.fetch.clone());
            match &options.reference {
                Some(name) => refs.with_file(name),
                None => Ok(refs),
            }
        };
        let refs = load(header)?;
        let mut without_refs = false;
        if !options.no_ref && options.embed_ref != Embed::Consensus {
            without_refs = !describe_references(&mut text, header, &refs, &options)?;
            if without_refs {
                for message in [
                    "No M5 tags present and could not find reference",
                    "Enabling embed_ref=2 option",
                    "NOTE: the CRAM file will be bigger than using an external reference",
                ] {
                    warning!("cram_write_SAM_hdr", "{message}");
                }
            }
        }
        let mut groups = HashMap::new();
        for (i, group) in (0..).zip(read_groups(header)) {
            groups.entry(group).or_insert(i);
        }
        self.write_text(&text)?;
        self.out.flush()?;
        self.several = options.multi_ref == Some(true)
            && !matches!(options.embed_ref, Embed::Given | Embed::Consensus);
        self.batch.several = self.several;
        self.encoding = Some(Arc::new(Encoding {
            options,
            groups,
            refs: Arc::new(refs),
            without_refs,
            usable: Mutex::default(),
        }));
        Ok(())
    }

    /// Writes the file definition, and the header in a container of its own.
    fn write_text(&mut self, text: &[u8]) -> io::Result<()> {
        let options = &self.setup.options;
        let (major, minor) = options.version;
        let mut definition = [0; 26];
        definition[..6].copy_from_slice(&[b'C', b'R', b'A', b'M', major, minor]);
        for (to, from) in definition[6..].iter_mut().zip(&options.prefix) {
            *to = *from;
        }
        self.out.write_all(&definition)?;
        let mut data = i32::try_from(text.len())
            .map_err(|_| io::Error::other("Header is too long for CRAM format"))?
            .to_le_bytes()
            .to_vec();
        data.extend_from_slice(text);
        let mut body = Vec::new();
        let mut landmarks = vec![0];
        let mut push = |packed: &Packed| {
            push_block(&mut body, major, content::FILE_HEADER, 0, packed);
            body.len()
        };
        if major >= 3 {
            let end = push(&Packer::new(options).pack(&data, Kind::Other));
            landmarks.push(end as i32);
            push(&Packed::raw(&vec![0; (end / 2).min(MAX_PADDING)]));
        } else {
            data.resize(data.len() + MAX_PADDING, 0);
            push(&Packed::raw(&data));
        }
        let head = ContainerHeader {
            size: body.len(),
            blocks: landmarks.len() as i32,
            landmarks,
            ..ContainerHeader::default()
        };
        self.out.write_all(&head.to_bytes(major))?;
        self.out.write_all(&body)
    }

    fn slice_len(&self) -> usize {
        self.batch.len - self.batch.ends.last().unwrap_or(&0)
    }

    /// Adds a record, which is written later.
    pub fn write(&mut self, record: &Record) -> io::Result<()> {
        let options = &self.setup.options;
        let count = self.slice_len();
        let full = count >= options.seqs_per_slice || self.size >= options.bases_per_slice();
        let last = self.batch.records.get(self.batch.len.wrapping_sub(1));
        let moved = !self.batch.several && last.is_some_and(|last| last.tid != record.tid);
        self.unsorted |= last.is_some_and(|last| last.tid == record.tid && last.pos > record.pos);
        if count > 0 && (full || moved) {
            self.end_slice(record);
            if moved || self.batch.ends.len() >= self.setup.options.slices_per_container {
                self.end_container()?;
            }
        }
        let batch = &mut self.batch;
        if batch.len == batch.records.len() {
            batch.records.push(Record::default());
        }
        let copy = &mut batch.records[batch.len];
        let mut data = std::mem::take(&mut copy.data);
        data.clear();
        data.extend_from_slice(&record.data);
        *copy = Record { data, ..*record };
        batch.len += 1;
        self.size += record.l_seq as usize + record.aux().len();
        Ok(())
    }

    /// Ends a slice, and decides whether the next ones have several references:
    /// it pays when there are few records on each of them.
    fn end_slice(&mut self, next: &Record) {
        let options = &self.setup.options;
        let count = self.slice_len();
        let few = |n: usize| n > 0 && n < options.seqs_per_slice / 4 + 10;
        let embed = self.encoding.as_ref().map(|encoding| encoding.embed());
        let several = match (options.multi_ref, embed.unwrap_or(options.embed_ref)) {
            (_, Embed::Given) | (Some(false), _) => false,
            // Such a file has no use for a consensus.
            (_, Embed::Consensus) if !self.unsorted => false,
            (Some(true), _) => true,
            (None, _) if self.batch.several => {
                let start = self.batch.len - count;
                let slice = &self.batch.records[start..self.batch.len];
                slice.iter().any(|record| record.tid != slice[0].tid)
            }
            (None, _) => few(count) && few(self.before) && next.tid >= 0,
        };
        self.several = several;
        self.before = count;
        self.size = 0;
        self.batch.ends.push(self.batch.len);
    }

    fn end_container(&mut self) -> io::Result<()> {
        let encoding = self.encoding.clone();
        let encoding = encoding.ok_or_else(|| io::Error::other("CRAM file without a header"))?;
        let mut next = self.spare.pop().unwrap_or_default();
        next.len = 0;
        next.ends.clear();
        next.several = self.several;
        let mut batch = std::mem::replace(&mut self.batch, next);
        batch.counter = self.counter;
        self.counter += batch.len as i64;
        let encode = move || {
            let bytes = catch_unwind(AssertUnwindSafe(|| encoding.container(&batch)));
            let stopped = |_| Err(io::Error::other("CRAM encoding stopped"));
            (bytes.unwrap_or_else(stopped), batch)
        };
        let Some(pool) = &self.pool else {
            let (bytes, batch) = encode();
            return self.put(bytes, batch);
        };
        let (sender, receiver) = mpsc::channel();
        pool.spawn(move || {
            let _ = sender.send(encode());
        });
        let most = 2 * pool.current_num_threads();
        self.jobs.push_back(receiver);
        self.wait(most)
    }

    fn put(&mut self, bytes: io::Result<Vec<u8>>, batch: Batch) -> io::Result<()> {
        self.spare.push(batch);
        let done = bytes.and_then(|bytes| self.out.write_all(&bytes));
        self.failed |= done.is_err();
        done
    }

    /// Writes the containers that are ready, in order, and waits until no more
    /// than `most` are not.
    fn wait(&mut self, most: usize) -> io::Result<()> {
        while let Some(job) = self.jobs.front() {
            let done = if self.jobs.len() > most {
                job.recv().map_err(io::Error::other)?
            } else {
                match job.try_recv() {
                    Ok(done) => done,
                    Err(_) => break,
                }
            };
            self.jobs.pop_front();
            self.put(done.0, done.1)?;
        }
        Ok(())
    }

    pub fn tell(&mut self) -> io::Result<u64> {
        self.out.tell()
    }

    /// Writes all the records, which ends the current container.
    pub fn flush(&mut self) -> io::Result<()> {
        if self.slice_len() > 0 {
            self.batch.ends.push(self.batch.len);
        }
        if self.batch.len > 0 {
            self.end_container()?;
        }
        self.wait(0)?;
        self.out.flush()
    }

    /// Writes everything. The end marker is left out if records are missing.
    pub fn finish(&mut self) -> io::Result<()> {
        self.flush()?;
        if self.encoding.is_some() && !self.failed {
            self.out.write_all(match self.setup.options.version {
                (2, 0) => &[],
                (2, _) => &END_2,
                _ => &END_3,
            })?;
        }
        self.out.finish()
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Crai, CramReader, Range, Refusal};
    use super::*;
    use crate::hts::{bam::Header, file::HtsReader, sam};
    use std::path::{Path, PathBuf};

    const LINES: [&str; 8] = [
        "a\t99\t1\t3\t60\t4M\t=\t9\t10\tGTAC\tIIII\tXX:Z:a b\tNM:i:0\tMD:Z:4\tRG:Z:g",
        "b\t0\t1\t3\t7\t2S3M1I2M1D1M2H\t*\t0\t0\tNNGTACCCA\t*\tXB:B:s,1,-2\tXA:A:c",
        "c\t16\t1\t4\t0\t2M3N2M\t*\t0\t0\tTRNN\tABCD\tXi:i:70000\tXf:f:1.5",
        "d\t256\t1\t5\t0\t5M\t*\t0\t0\t*\t*",
        "a\t147\t1\t9\t60\t4M\t=\t3\t-10\tGTAC\tJJJJ\tNM:i:9",
        "e\t73\t1\t11\t5\t2M\t=\t11\t0\tAC\t##",
        "e\t133\t1\t11\t0\t*\t=\t11\t0\tACN\t#A#",
        "f\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*",
    ];

    /// Writes lines with some options in a folder, and gives the name of the file.
    fn write(
        folder: &Path,
        lines: &[&str],
        options: &[&str],
        threads: usize,
    ) -> io::Result<PathBuf> {
        let (fasta, path) = (folder.join("r.fa"), folder.join("r.cram"));
        std::fs::write(&fasta, ">1\nACGTACGTACGT\n")?;
        std::fs::write(folder.join("r.fa.fai"), "1\t12\t3\t12\t13\n")?;
        let mut settings = Options::default();
        for option in options {
            let option = option.replace("FASTA", &fasta.to_string_lossy());
            let refused = |refusal: Refusal| io::Error::other(format!("{refusal:?}"));
            settings.set(&option).map_err(refused)?;
        }
        let header = Header::from_text(b"@HD\tVN:1.6\n@SQ\tSN:1\tLN:12\n@RG\tID:g\n".to_vec())?;
        let setup = Setup {
            options: settings,
            threads,
            fetch: None,
        };
        let file = std::fs::File::create(&path)?;
        let mut writer = CramWriter::new(HtsWriter::plain(Box::new(file)), setup)?;
        writer.write_header(&header)?;
        let mut record = Record::default();
        for line in lines {
            sam::parse_line(line.as_bytes(), &header, &mut record)?;
            writer.write(&record)?;
        }
        writer.finish()?;
        Ok(path)
    }

    fn open(path: &Path, threads: usize) -> io::Result<CramReader> {
        let mut setup = Setup {
            threads,
            ..Setup::default()
        };
        setup.options.decode_md = false;
        CramReader::new(HtsReader::open(path, 1)?.0, setup)
    }

    fn rest(reader: &mut CramReader) -> io::Result<Vec<String>> {
        let mut record = Record::default();
        let mut found = Vec::new();
        while reader.read(&mut record)? {
            let mut line = Vec::new();
            sam::format_line(&record, reader.header(), &mut line)?;
            found.push(String::from_utf8_lossy(&line).into_owned());
        }
        Ok(found)
    }

    /// The lines of a file written with some options, then read.
    fn copy(lines: &[&str], options: &[&str], threads: usize) -> io::Result<Vec<String>> {
        let folder = tempfile::tempdir()?;
        let path = write(folder.path(), lines, options, threads)?;
        rest(&mut open(&path, threads)?)
    }

    #[test]
    fn indexes_lead_to_the_records() -> io::Result<()> {
        let folder = tempfile::tempdir()?;
        for slices in ["seqs_per_slice=2", "multi_seq_per_slice=1"] {
            let options = ["reference=FASTA", "store_md=1", "store_nm=1", slices];
            let path = write(folder.path(), &LINES, &options, 1)?;
            let index = folder.path().join("r.cram.crai");
            std::fs::write(&index, open(&path, 1)?.index()?)?;
            let index = Crai::open(&index, 1)?;
            for (tid, start, end, expected) in
                [(0, 10, 10, "ca"), (0, 12, 12, "ae"), (-1, 0, 0, "f")]
            {
                for threads in [1, 2] {
                    let mut reader = open(&path, threads)?;
                    reader.query(&index, Range::Of { tid, start, end })?;
                    let names = rest(&mut reader)?.into_iter();
                    let names: String = names.map(|line| line[..1].to_owned()).collect();
                    assert_eq!(names, expected, "{slices}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn records_are_read_back() -> io::Result<()> {
        let kept = ["store_md=1", "store_nm=1"];
        for version in ["version=2.1", "version=3.0", "version=3.1"] {
            for source in ["reference=FASTA", "no_ref=1", "embed_ref=2"] {
                for slices in [
                    "seqs_per_slice=2",
                    "seqs_per_slice=100",
                    "multi_seq_per_slice=1",
                ] {
                    let options = [version, source, slices, kept[0], kept[1]];
                    // Versions before 3 cannot tell that a read has no sequence.
                    let missing = version == "version=2.1";
                    let lines = LINES.iter().filter(|l| !missing || !l.starts_with("d"));
                    let lines: Vec<&str> = lines.copied().collect();
                    for threads in [1, 3] {
                        assert_eq!(copy(&lines, &options, threads)?, lines, "{options:?}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn computed_tags_are_left_out() -> io::Result<()> {
        let found = copy(&LINES, &["reference=FASTA"], 1)?;
        assert_eq!(found[0], LINES[0].replace("\tNM:i:0\tMD:Z:4", ""));
        // A wrong value is kept.
        assert_eq!(found[4], LINES[4]);
        Ok(())
    }

    #[test]
    fn unusual_records_are_kept() -> io::Result<()> {
        let sorted = "x\t0\t1\t9\t0\t8M\t*\t0\t0\tACGTACGT\t*\tXX:Z:a";
        let before = "x\t0\t1\t2\t0\t2=1X\t*\t0\t0\tCGT\tIII";
        let lines = [sorted, before];
        let expected = [sorted, &before.replace("2=1X", "3M")];
        assert_eq!(copy(&lines, &["reference=FASTA"], 1)?, expected);
        assert_eq!(copy(&lines, &[], 1)?, expected);
        Ok(())
    }
}

//! Changes to a header, line by line, as htslib makes them.

use crate::hts::bam::Header;
use std::{
    collections::{HashMap, HashSet},
    io,
};

/// samtools version whose output these commands reproduce.
pub(super) const VERSION: &str = "1.24";

#[derive(Clone, Debug)]
pub(super) struct Line {
    pub kind: [u8; 2],
    /// Fields with their name, or the whole text of a comment.
    pub fields: Vec<Vec<u8>>,
}

impl Line {
    pub fn new(kind: &[u8; 2], fields: &[(&str, &[u8])]) -> Self {
        let field = |(key, value): &(&str, &[u8])| [key.as_bytes(), b":", value].concat();
        Self {
            kind: *kind,
            fields: fields.iter().map(field).collect(),
        }
    }

    pub fn get(&self, key: &[u8; 2]) -> Option<&[u8]> {
        if self.kind == *b"CO" {
            return None;
        }
        self.fields
            .iter()
            .find(|f| f.starts_with(key))
            .map(|f| &f[3..])
    }

    pub fn set(&mut self, key: &[u8; 2], value: Option<&[u8]>) {
        let at = self.fields.iter().position(|f| f.starts_with(key));
        match (at, value) {
            (Some(at), Some(value)) => self.fields[at] = [&key[..], b":", value].concat(),
            (None, Some(value)) => self.fields.push([&key[..], b":", value].concat()),
            (Some(at), None) => drop(self.fields.remove(at)),
            (None, None) => {}
        }
    }
}

#[derive(Clone, Debug)]
pub(super) struct Lines {
    pub lines: Vec<Line>,
    /// Number of the next identifier made from a name that is already taken.
    next_id: u32,
}

impl Default for Lines {
    fn default() -> Self {
        Self {
            lines: Vec::new(),
            next_id: 1,
        }
    }
}

impl Lines {
    pub fn parse(header: &Header) -> io::Result<Self> {
        let malformed = || io::Error::new(io::ErrorKind::InvalidData, "malformed header line");
        let end = header.text.iter().position(|&c| c == 0);
        let text = &header.text[..end.unwrap_or(header.text.len())];
        let mut this = Self::default();
        for line in text.split(|&c| c == b'\n').filter(|l| !l.is_empty()) {
            let (b'@', Some(&kind)) = (line[0], line.get(1..3).and_then(|k| k.first_chunk()))
            else {
                return Err(malformed());
            };
            let rest = &line[3..];
            let line = Line {
                kind,
                fields: match rest.strip_prefix(b"\t") {
                    None if rest.is_empty() => Vec::new(),
                    None => return Err(malformed()),
                    Some(rest) if kind == *b"CO" => vec![rest.to_vec()],
                    Some(rest) => rest.split(|&c| c == b'\t').map(<[u8]>::to_vec).collect(),
                },
            };
            if kind != *b"CO" && line.fields.iter().any(|f| f.len() < 3 || f[2] != b':') {
                return Err(malformed());
            }
            // The first line describes the file, wherever it was.
            if kind == *b"HD" && this.lines.first().is_none_or(|l| l.kind != *b"HD") {
                this.lines.insert(0, line);
            } else {
                this.lines.push(line);
            }
        }
        // References that only the table of a BAM header has.
        let described: HashSet<Vec<u8>> = this
            .of(b"SQ")
            .filter_map(|l| l.get(b"SN").map(<[u8]>::to_vec))
            .collect();
        for (name, length) in header.names.iter().zip(&header.lengths) {
            if !described.contains(name) {
                let length = length.to_string();
                this.add(Line::new(b"SQ", &[("SN", name), ("LN", length.as_bytes())]));
            }
        }
        Ok(this)
    }

    pub fn of<'a>(&'a self, kind: &'a [u8; 2]) -> impl Iterator<Item = &'a Line> {
        self.lines.iter().filter(move |l| l.kind == *kind)
    }

    /// Adds a line after those of its kind, or at the end.
    pub fn add(&mut self, line: Line) {
        let last = self.lines.iter().rposition(|l| l.kind == line.kind);
        match last {
            Some(at) => self.lines.insert(at + 1, line),
            None if line.kind == *b"HD" => self.lines.insert(0, line),
            None => self.lines.push(line),
        }
    }

    pub fn add_comment(&mut self, text: String) {
        self.add(Line {
            kind: *b"CO",
            fields: vec![text.into_bytes()],
        });
    }

    /// The line that describes the file, made if there is none.
    pub fn first_line(&mut self) -> &mut Line {
        if self.lines.first().is_none_or(|l| l.kind != *b"HD") {
            self.lines.insert(0, Line::new(b"HD", &[("VN", b"1.6")]));
        }
        &mut self.lines[0]
    }

    pub fn text(&self) -> Vec<u8> {
        let mut out = Vec::new();
        for line in &self.lines {
            out.push(b'@');
            out.extend(line.kind);
            for field in &line.fields {
                out.push(b'\t');
                out.extend(field);
            }
            out.push(b'\n');
        }
        out
    }

    /// Records the command that writes the file, at the end of every chain of
    /// programs (`sam_hdr_add_pg`).
    pub fn add_program(&mut self, command_line: &[u8]) {
        let programs: Vec<&Line> = self.of(b"PG").collect();
        let ids: Vec<&[u8]> = programs
            .iter()
            .map(|l| l.get(b"ID").unwrap_or_default())
            .collect();
        let places: HashMap<&[u8], usize> = ids.iter().zip(0..).map(|(&id, i)| (id, i)).collect();
        let mut chain = vec![0; ids.len()];
        let mut is_end = vec![true; ids.len()];
        for (i, line) in programs.iter().enumerate() {
            let previous = line.get(b"PP").and_then(|id| places.get(id));
            if let Some(&previous) = previous.filter(|&&p| p != i) {
                is_end[previous] = false;
                chain[i] = chain[previous] + 1;
            }
        }
        let ends =
            |linked: bool| (0..ids.len()).filter(move |&i| is_end[i] && (chain[i] > 0 || !linked));
        let mut last: Vec<Option<Vec<u8>>> =
            ends.clone()(true).map(|i| Some(ids[i].to_vec())).collect();
        if last.is_empty() {
            last.push(ends(false).next_back().map(|i| ids[i].to_vec()));
        }
        let mut taken: HashSet<Vec<u8>> = ids.iter().map(|id| id.to_vec()).collect();
        for previous in last {
            let mut id = b"samtools".to_vec();
            while taken.contains(&id) {
                id = format!("samtools.{}", self.next_id).into_bytes();
                self.next_id += 1;
            }
            taken.insert(id.clone());
            let mut fields = vec![("ID", &id[..]), ("PN", b"samtools")];
            fields.extend(previous.as_deref().map(|p| ("PP", p)));
            fields.extend([("VN", VERSION.as_bytes()), ("CL", command_line)]);
            self.add(Line::new(b"PG", &fields));
        }
    }
}

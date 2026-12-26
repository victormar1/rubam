//! The index of a CRAM file: where the slices are, and what they cover.

use super::block::invalid;
use crate::hts::file::HtsReader;
use std::{collections::HashMap, io, path::Path};

#[derive(Clone, Copy, Debug)]
struct Entry {
    /// Last position, from 1.
    end: i64,
    /// Offset of the container.
    offset: u64,
}

#[derive(Debug, Default)]
pub struct Crai {
    /// By reference, in the order of the file. The records without a reference
    /// are at -1.
    slices: HashMap<i32, Vec<Entry>>,
}

impl Crai {
    pub fn open(path: &Path, references: usize) -> io::Result<Self> {
        let (mut reader, _) = HtsReader::open(path, 1)?;
        let mut this = Self::default();
        let mut line = Vec::new();
        while reader.line(&mut line)? {
            if line.is_empty() {
                continue;
            }
            let mut numbers = line.split(|&c| c == b'\t').map(|field| {
                let text = std::str::from_utf8(field).ok();
                text.and_then(|text| text.trim().parse::<i64>().ok())
                    .ok_or_else(|| invalid("malformed CRAM index"))
            });
            let mut number = || {
                let missing = || invalid("malformed CRAM index");
                numbers.next().ok_or_else(missing)?
            };
            let (tid, start, span, offset) = (number()?, number()?, number()?, number()?);
            let tid = i32::try_from(tid)
                .ok()
                .filter(|&tid| tid >= -1 && i64::from(tid) < references as i64)
                .ok_or_else(|| invalid("malformed CRAM index"))?;
            // A placed record can consume no reference bases. Its position
            // still belongs to the range searched by the record filter.
            let end = start
                .checked_add(span.max(1) - 1)
                .filter(|_| span >= 0)
                .ok_or_else(|| invalid("malformed CRAM index"))?;
            this.slices.entry(tid).or_default().push(Entry {
                end,
                offset: u64::try_from(offset).map_err(|_| invalid("malformed CRAM index"))?,
            });
        }
        Ok(this)
    }

    /// Offset of the first container that can have records of a reference from
    /// a position, which counts from 1.
    pub fn find(&self, tid: i32, start: i64) -> Option<u64> {
        let entries = self.slices.get(&tid)?;
        let entry = entries.iter().find(|entry| tid < 0 || entry.end >= start);
        entry.or(entries.last()).map(|entry| entry.offset)
    }

    /// Whether a record has a reference.
    pub fn has_placed(&self) -> bool {
        self.slices.keys().any(|&tid| tid >= 0)
    }

    /// Offset of the first container of all.
    pub fn first(&self) -> Option<u64> {
        self.slices.values().flatten().map(|e| e.offset).min()
    }
}

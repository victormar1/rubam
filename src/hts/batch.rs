//! Records that a thread prepares for another one.

use super::bam::Record;
use std::io;

struct Item<T> {
    /// What comes with the record.
    note: T,
    /// The record without its data, and where they end.
    record: Record,
    end: usize,
    failure: Option<io::Error>,
}

/// Records read in order. All their data are in one piece, which is faster to get
/// from the memory of another processor.
pub struct Batch<T> {
    items: Vec<Item<T>>,
    data: Vec<u8>,
    /// Next record to give, and where its data start.
    next: usize,
    start: usize,
}

impl<T> Default for Batch<T> {
    fn default() -> Self {
        Self::with_capacity(0, 0)
    }
}

impl<T> Batch<T> {
    pub fn with_capacity(records: usize, bytes: usize) -> Self {
        Self {
            items: Vec::with_capacity(records),
            data: Vec::with_capacity(bytes),
            next: 0,
            start: 0,
        }
    }

    /// Makes room for records, or fails if the memory has none.
    pub fn reserve(&mut self, records: usize, bytes: usize) -> io::Result<()> {
        let items = self.items.try_reserve_exact(records);
        items
            .and_then(|()| self.data.try_reserve_exact(bytes))
            .map_err(|_| io::ErrorKind::OutOfMemory.into())
    }

    /// Number of records that are still to be given.
    pub fn len(&self) -> usize {
        self.items.len() - self.next
    }

    /// Adds a copy of a record, or the reason why it could not be read.
    pub fn push(&mut self, note: T, record: &Record, done: io::Result<()>) {
        self.data.extend_from_slice(&record.data);
        self.items.push(Item {
            note,
            record: Record {
                data: Vec::new(),
                ..*record
            },
            end: self.data.len(),
            failure: done.err(),
        });
    }
}

impl<T: Copy> Batch<T> {
    /// Reads the next record in place.
    pub fn next(&mut self, record: &mut Record) -> Option<(T, io::Result<()>)> {
        let item = self.items.get_mut(self.next)?;
        let bytes = self.data.get(self.start..item.end).unwrap_or_default();
        (self.next, self.start) = (self.next + 1, item.end);
        if let Some(failure) = item.failure.take() {
            return Some((item.note, Err(failure)));
        }
        let mut data = std::mem::take(&mut record.data);
        data.clear();
        data.extend_from_slice(bytes);
        *record = Record {
            data,
            ..item.record
        };
        Some((item.note, Ok(())))
    }
}

//! Bins of one reference, in the order htslib writes them to an index.
//!
//! That order is the one of its hash table, khash: the same insertions must end
//! in the same slots for two indexes of a file to be identical.

#[derive(Clone, Debug, Default)]
pub struct Bin {
    pub first_offset: u64,
    pub chunks: Vec<(u64, u64)>,
}

#[derive(Clone, Debug, Default)]
enum Slot {
    #[default]
    Empty,
    Deleted,
    Full(u32, Bin),
}

#[derive(Clone, Debug, Default)]
pub struct Bins {
    slots: Vec<Slot>,
    len: usize,
    /// Slots that are not empty, deleted ones included.
    used: usize,
}

fn capacity(slots: usize) -> usize {
    (slots as f64 * 0.77 + 0.5) as usize
}

/// Slots to try for a key, by growing steps.
fn probes(key: u32, slots: usize) -> impl Iterator<Item = usize> {
    let mask = slots.wrapping_sub(1);
    (1..=slots).scan(key as usize & mask, move |at, step| {
        let here = *at;
        *at = (here + step) & mask;
        Some(here)
    })
}

impl Bins {
    pub fn len(&self) -> usize {
        self.len
    }

    fn find(&self, key: u32) -> Option<usize> {
        for at in probes(key, self.slots.len()) {
            match &self.slots[at] {
                Slot::Full(k, _) if *k == key => return Some(at),
                Slot::Empty => return None,
                _ => {}
            }
        }
        None
    }

    pub fn contains(&self, key: u32) -> bool {
        self.find(key).is_some()
    }

    pub fn get(&self, key: u32) -> Option<&Bin> {
        match &self.slots[self.find(key)?] {
            Slot::Full(_, bin) => Some(bin),
            _ => None,
        }
    }

    pub fn get_mut(&mut self, key: u32) -> Option<&mut Bin> {
        let at = self.find(key)?;
        match &mut self.slots[at] {
            Slot::Full(_, bin) => Some(bin),
            _ => None,
        }
    }

    /// The bin of that number, created if it is not there.
    pub fn entry(&mut self, key: u32) -> &mut Bin {
        if self.used >= capacity(self.slots.len()) {
            if self.slots.len() > self.len << 1 {
                self.rehash(self.slots.len() - 1);
            } else {
                self.rehash(self.slots.len() + 1);
            }
        }
        let mut place = None;
        for at in probes(key, self.slots.len()) {
            match &self.slots[at] {
                Slot::Full(k, _) if *k == key => {
                    place = Some(at);
                    break;
                }
                Slot::Full(..) => {}
                Slot::Deleted => place = Some(at),
                Slot::Empty => {
                    place = place.or(Some(at));
                    break;
                }
            }
        }
        let slot = &mut self.slots[place.unwrap_or(0)];
        if !matches!(slot, Slot::Full(..)) {
            self.used += usize::from(matches!(slot, Slot::Empty));
            self.len += 1;
            *slot = Slot::Full(key, Bin::default());
        }
        match slot {
            Slot::Full(_, bin) => bin,
            _ => unreachable!("the slot was just filled"),
        }
    }

    pub fn remove(&mut self, key: u32) -> Option<Bin> {
        let at = self.find(key)?;
        self.len -= 1;
        match std::mem::replace(&mut self.slots[at], Slot::Deleted) {
            Slot::Full(_, bin) => Some(bin),
            _ => None,
        }
    }

    fn rehash(&mut self, slots: usize) {
        let slots = slots.next_power_of_two().max(4);
        if self.len >= capacity(slots) {
            return;
        }
        let mut old = std::mem::take(&mut self.slots);
        self.slots.resize_with(slots, Slot::default);
        for i in 0..old.len() {
            let mut moved = std::mem::take(&mut old[i]);
            // An item takes the place of the one that waits there, which then
            // looks for its own.
            while let Slot::Full(key, _) = moved {
                let place = probes(key, slots).find(|&at| matches!(self.slots[at], Slot::Empty));
                let Some(at) = place else { break };
                let waiting = old.get_mut(at).map(std::mem::take).unwrap_or_default();
                self.slots[at] = std::mem::replace(&mut moved, waiting);
            }
        }
        self.used = self.len;
    }

    pub fn iter(&self) -> impl Iterator<Item = (u32, &Bin)> {
        self.slots.iter().filter_map(|slot| match slot {
            Slot::Full(key, bin) => Some((*key, bin)),
            _ => None,
        })
    }

    pub fn iter_mut(&mut self) -> impl Iterator<Item = (u32, &mut Bin)> {
        self.slots.iter_mut().filter_map(|slot| match slot {
            Slot::Full(key, bin) => Some((*key, bin)),
            _ => None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slots_follow_khash() {
        let mut bins = Bins::default();
        // The first four buckets hold three items; 5 collides with 1.
        for key in [1, 5, 2] {
            bins.entry(key).chunks.push((u64::from(key), 0));
        }
        assert_eq!(bins.iter().map(|b| b.0).collect::<Vec<_>>(), [1, 5, 2]);
        bins.entry(9);
        assert_eq!(bins.iter().map(|b| b.0).collect::<Vec<_>>(), [1, 2, 9, 5]);
        assert_eq!(bins.remove(9).map(|b| b.chunks.len()), Some(0));
        assert!(!bins.contains(9) && bins.contains(5) && bins.len() == 3);
        assert_eq!(bins.get(5).map(|b| b.chunks[0].0), Some(5));
        for key in 0..5000 {
            bins.entry(key * 7).first_offset = u64::from(key);
        }
        assert!((0..5000).all(|k| bins
            .get(k * 7)
            .is_some_and(|b| b.first_offset == u64::from(k))));
        assert_eq!(bins.iter().count(), bins.len());
    }
}

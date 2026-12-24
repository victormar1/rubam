//! Compression of blocks, with the codecs that their version allows.

use super::{
    block::{crc32, method, Packed},
    options::{Options, Profile},
    rans, tok3,
};
use flate2::{Compress, Compression, FlushCompress, Status};
use std::{borrow::Cow, cell::RefCell};

/// What a block holds, which tells what may compress it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Names,
    /// Bases and qualities, for which repeats do not matter.
    Letters,
    /// Integers of a fixed number of bytes.
    Numbers(usize),
    Other,
}

/// Data on which the codecs are compared.
const SAMPLE: usize = 1 << 15;

#[derive(Clone, Copy, Debug)]
pub struct Packer {
    version: (u8, u8),
    level: u32,
}

#[derive(Clone, Copy)]
enum Method {
    Gzip,
    Rans,
    Stripes(usize),
}

thread_local! {
    static DEFLATE: RefCell<Option<(u32, Compress)>> = const { RefCell::new(None) };
}

fn gzip(data: &[u8], level: u32) -> Option<Vec<u8>> {
    let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];
    // Longer than the data means that the data is better as it is.
    out.reserve(data.len() + 16);
    let done = DEFLATE.with_borrow_mut(|slot| {
        let state = match slot {
            Some((known, state)) if *known == level => state,
            _ => {
                &mut slot
                    .insert((level, Compress::new(Compression::new(level), false)))
                    .1
            }
        };
        state.reset();
        state.compress_vec(data, &mut out, FlushCompress::Finish)
    });
    if !matches!(done, Ok(Status::StreamEnd)) {
        return None;
    }
    out.extend(crc32(data).to_le_bytes());
    out.extend((data.len() as u32).to_le_bytes());
    Some(out)
}

impl Packer {
    pub fn new(options: &Options) -> Self {
        let given = options.level.and_then(|level| u32::try_from(level).ok());
        let level = given.unwrap_or(match options.profile {
            Profile::Fast => 1,
            Profile::Normal => 5,
            Profile::Small => 6,
            Profile::Archive => 7,
        });
        Self {
            version: options.version,
            level: level.min(9),
        }
    }

    fn apply(&self, method: Method, data: &[u8]) -> Option<(u8, Vec<u8>)> {
        match method {
            Method::Gzip => gzip(data, self.level).map(|data| (method::GZIP, data)),
            Method::Rans if self.version >= (3, 1) => {
                Some((method::RANS_NX16, rans::encode_nx16(data)))
            }
            Method::Rans => Some((method::RANS_4X8, rans::encode_4x8(data))),
            Method::Stripes(n) => Some((method::RANS_NX16, rans::encode_stripes(data, n))),
        }
    }

    fn methods(&self, kind: Kind) -> &'static [Method] {
        use Method::*;
        match kind {
            _ if self.version < (3, 0) => &[Gzip],
            Kind::Letters => &[Rans],
            Kind::Numbers(4) if self.version >= (3, 1) => &[Gzip, Rans, Stripes(4)],
            Kind::Numbers(2) if self.version >= (3, 1) => &[Gzip, Rans, Stripes(2)],
            _ => &[Gzip, Rans],
        }
    }

    /// Compresses with the codec that does best on the start of the data.
    fn best(&self, data: &[u8], kind: Kind) -> Option<(u8, Vec<u8>)> {
        if kind == Kind::Names && self.version >= (3, 1) {
            if let Some(packed) = tok3::encode(data) {
                return Some((method::TOK3, packed));
            }
        }
        let methods = self.methods(kind);
        if let [only] = methods {
            return self.apply(*only, data);
        }
        let sample = &data[..data.len().min(SAMPLE)];
        let tries = methods.iter().filter_map(|&method| {
            let (id, packed) = self.apply(method, sample)?;
            Some((packed.len(), method, id, packed))
        });
        let (_, method, id, packed) = tries.min_by_key(|(size, ..)| *size)?;
        if sample.len() == data.len() {
            Some((id, packed))
        } else {
            self.apply(method, data)
        }
    }

    pub fn pack<'a>(&self, data: &'a [u8], kind: Kind) -> Packed<'a> {
        let small = data.len() < 8 || self.level == 0;
        let packed = if small { None } else { self.best(data, kind) };
        match packed.filter(|(_, packed)| packed.len() < data.len()) {
            Some((method, packed)) => Packed {
                method,
                size: data.len(),
                data: Cow::Owned(packed),
            },
            None => Packed::raw(data),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::block::{push_block, Block};
    use super::*;

    #[test]
    fn blocks_are_read_back() -> std::io::Result<()> {
        let numbers: Vec<u8> = (0..30_000u32).flat_map(|i| (i * 7).to_le_bytes()).collect();
        let names: Vec<u8> = (0..999)
            .flat_map(|i| format!("run:{}:{}\0", i / 7, i * 3).into_bytes())
            .collect();
        for version in [(2, 1), (3, 0), (3, 1)] {
            let packer = Packer::new(&Options {
                version,
                ..Options::default()
            });
            for (data, kind) in [
                (&numbers, Kind::Numbers(4)),
                (&numbers, Kind::Letters),
                (&names, Kind::Names),
                (&names, Kind::Other),
                (&vec![1, 2, 3], Kind::Other),
                (&Vec::new(), Kind::Other),
            ] {
                let mut out = Vec::new();
                push_block(&mut out, version.0, 4, 9, &packer.pack(data, kind));
                assert!(out.len() < data.len().max(20), "{version:?} {kind:?}");
                let block = Block::read(&mut &out[..], version.0, true)?;
                assert_eq!(&*block.inflate()?, data, "{version:?} {kind:?}");
            }
        }
        Ok(())
    }
}

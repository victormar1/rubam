//! FLAG values given by number or by name.

use crate::hts::tbx::parse_integer;

pub(super) const PAIRED: u16 = 1;
pub(super) const PROPER_PAIR: u16 = 2;
pub(super) const UNMAP: u16 = 4;
pub(super) const MUNMAP: u16 = 8;
pub(super) const REVERSE: u16 = 16;
pub(super) const MREVERSE: u16 = 32;
pub(super) const READ1: u16 = 64;
pub(super) const READ2: u16 = 128;
pub(super) const SECONDARY: u16 = 256;
pub(super) const QCFAIL: u16 = 512;
pub(super) const DUP: u16 = 1024;
pub(super) const SUPPLEMENTARY: u16 = 2048;

const NAMES: [&str; 12] = [
    "PAIRED",
    "PROPER_PAIR",
    "UNMAP",
    "MUNMAP",
    "REVERSE",
    "MREVERSE",
    "READ1",
    "READ2",
    "SECONDARY",
    "QCFAIL",
    "DUP",
    "SUPPLEMENTARY",
];

/// `bam_str2flag`: a number, or names separated by commas.
pub(super) fn parse(text: &[u8]) -> Option<i32> {
    let (value, read) = parse_integer(text, 0);
    if read > 0 {
        return i32::try_from(value).ok().filter(|n| *n >= 0);
    }
    let mut flag = 0;
    if text.is_empty() {
        return Some(flag);
    }
    for name in text.split(|&c| c == b',') {
        let bit = NAMES
            .iter()
            .position(|n| n.as_bytes().eq_ignore_ascii_case(name))?;
        flag |= 1 << bit;
    }
    Some(flag)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flags_have_numbers_and_names() {
        assert_eq!(parse(b"0x904"), Some(0x904));
        assert_eq!(parse(b"unmap,DUP"), Some(1028));
        assert_eq!(parse(b"READ"), None);
        assert_eq!(parse(b"-1"), None);
    }
}

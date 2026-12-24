//! VCF and BCF with htslib semantics.
//!
//! A record is kept in its BCF form, whatever the file it comes from: typed
//! values, their sentinels and their padding are those of htslib, so a file
//! that is read and written again is what htslib would write.

pub mod header;
pub mod io;
pub mod number;
pub mod parse;
pub mod record;
pub mod typed;

pub use header::{Header, Hrec};
pub use record::Record;

/// Kinds of header lines (`BCF_HL_*`). The first three share one dictionary.
pub const FILTER: usize = 0;
pub const INFO: usize = 1;
pub const FORMAT: usize = 2;
pub const CONTIG: usize = 3;
/// `##TAG=<A=..,B=..>`
pub const STRUCTURED: usize = 4;
/// `##key=value`
pub const GENERIC: usize = 5;

/// Value types of the header (`BCF_HT_*`).
pub const HT_FLAG: u32 = 0;
pub const HT_INT: u32 = 1;
pub const HT_REAL: u32 = 2;
pub const HT_STR: u32 = 3;

/// Meaning of `Number` (`BCF_VL_*`).
pub const VL_FIXED: u32 = 0;
pub const VL_VAR: u32 = 1;
pub const VL_A: u32 = 2;
pub const VL_G: u32 = 3;
pub const VL_R: u32 = 4;
pub const VL_P: u32 = 5;
pub const VL_LA: u32 = 6;
pub const VL_LG: u32 = 7;
pub const VL_LR: u32 = 8;
pub const VL_M: u32 = 9;

/// Problems met while a record was read (`BCF_ERR_*`).
pub const ERR_CTG_UNDEF: u32 = 1;
pub const ERR_TAG_UNDEF: u32 = 2;
pub const ERR_NCOLS: u32 = 4;
pub const ERR_LIMITS: u32 = 8;
pub const ERR_CHAR: u32 = 16;
pub const ERR_CTG_INVALID: u32 = 32;
pub const ERR_TAG_INVALID: u32 = 64;

/// Versions of the format, as major * 1000000 + minor * 1000.
pub const V4_2: i64 = 4_002_000;
pub const V4_4: i64 = 4_004_000;
pub const V4_5: i64 = 4_005_000;

/// Text of an error mask.
pub fn describe_errors(mask: u32) -> String {
    const NAMES: [(u32, &str); 7] = [
        (ERR_CTG_UNDEF, "Contig not defined in header"),
        (ERR_TAG_UNDEF, "Tag not defined in header"),
        (ERR_NCOLS, "Incorrect number of columns"),
        (ERR_LIMITS, "Limits reached"),
        (ERR_CHAR, "Invalid character"),
        (ERR_CTG_INVALID, "Invalid contig"),
        (ERR_TAG_INVALID, "Invalid tag"),
    ];
    let known = NAMES.iter().filter(|(bit, _)| mask & bit != 0);
    known.map(|(_, name)| *name).collect::<Vec<_>>().join(",")
}

/// Place of a byte, by the search of the standard library, which is vectorised.
pub(crate) fn find_byte(s: &[u8], byte: u8) -> Option<usize> {
    let mut rest = s;
    let n = std::io::BufRead::skip_until(&mut rest, byte).ok()?;
    n.checked_sub(1).filter(|i| s[*i] == byte)
}

/// Bytes for a message.
pub(crate) fn text(bytes: &[u8]) -> std::borrow::Cow<'_, str> {
    String::from_utf8_lossy(bytes)
}

/// Quotes a line for a message.
pub(crate) fn quoted(line: &[u8], quote: char) -> String {
    quoted_within(320, line, quote)
}

/// Quotes text for a message, without its control characters
/// (`hts_strprint` with a buffer of this size).
pub(crate) fn quoted_within(size: usize, line: &[u8], quote: char) -> String {
    let mut out = String::from(quote);
    for &c in line {
        let shown = match c {
            b'\n' => "\\n".to_string(),
            b'\r' => "\\r".to_string(),
            b'\t' => "\\t".to_string(),
            0 => "\\0".to_string(),
            b'\\' => "\\\\".to_string(),
            _ if c as char == quote => format!("\\{quote}"),
            b' '..=b'~' => (c as char).to_string(),
            _ => format!("\\x{c:02X}"),
        };
        if out.len() + shown.len() + 1 >= size {
            out.truncate(size - 5);
            out.push(quote);
            out.push_str("...");
            return out;
        }
        out.push_str(&shown);
    }
    out.push(quote);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hts::file::{HtsReader, HtsWriter};
    use std::io::Write;

    const HEADER: &str = "##fileformat=VCFv4.2
##FILTER=<ID=q10,Description=\"q\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"a\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"b\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
##contig=<ID=1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
";
    /// Lines, and what htslib makes of them.
    const LINES: [(&str, &str); 5] = [
        (
            "1 10 rs1 A G,<DEL> 29.50 PASS DP=070;AF=0.50,1e-5;DB GT:AD 0|1:1,300,. ./.",
            "1 10 rs1 A G,<DEL> 29.5 PASS DP=70;AF=0.5,1e-05;DB GT:AD 0|1:1,300,. ./.:.",
        ),
        (
            "1 20 . AT . . q10;PASS . GT 0/1/2 1",
            "1 20 . AT . . q10;PASS . GT 0/1/2 1",
        ),
        (
            "1 30 a;b N <INS> 1e10 . DP=-121;AF=nan AD:GT 70000:. .,-1:.|3",
            "1 30 a;b N <INS> 1e+10 . DP=-121;AF=nan AD:GT 70000:. .,-1:.|3",
        ),
        (
            "1 40 . a c -0 . DP=2147483647,x;DB=1 GT 0 0|0",
            "1 40 . a c -0 . DP=2147483647,.;DB=1 GT 0 0|0",
        ),
        (
            "2 0 . A T 123456789 new X=1,2;Y GT:Z 0/1:v .:w",
            "2 0 . A T 1.23457e+08 new X=1,2;Y GT:Z 0/1:v .:w",
        ),
    ];

    fn tabs(line: &str) -> Vec<u8> {
        (line.replace(' ', "\t") + "\n").into_bytes()
    }

    #[test]
    fn records_print_as_htslib_does_from_vcf_and_bcf() -> std::io::Result<()> {
        let mut header = Header::default();
        assert_eq!(header.parse(HEADER.as_bytes()), Ok(()));
        let mut scratch = parse::Scratch::default();
        let mut records = Vec::new();
        for (line, want) in LINES {
            let line = tabs(line);
            let read = parse::parse(&line[..line.len() - 1], &mut header, 0, &mut scratch);
            let mut record = read.map_err(|mask| std::io::Error::other(describe_errors(mask)))?;
            let mut out = Vec::new();
            assert_eq!(record.write_line(&header, &mut out), Ok(()));
            assert_eq!(text(&out), text(&tabs(want)));
            record.errors = 0;
            records.push(record);
        }

        let folder = tempfile::tempdir()?;
        let path = folder.path().join("a.bcf");
        let mut writer = HtsWriter::bgzf(Box::new(std::fs::File::create(&path)?), 6, 1)?;
        let mut txt = Vec::new();
        header.write(&mut txt, true);
        io::write_header(&mut writer, txt, true)?;
        for record in &mut records {
            let mut out = Vec::new();
            assert_eq!(record.write_bcf(&header, &mut out), Ok(()));
            writer.write_all(&out)?;
        }
        writer.finish()?;

        let (mut reader, _) = HtsReader::open(&path, 1)?;
        let read = io::read_header(&mut reader, true, None);
        let header = read.map_err(|_| std::io::Error::other("header"))?;
        for (_, want) in LINES {
            let record = io::read_bcf(&mut reader)?;
            let mut record = record.ok_or(std::io::ErrorKind::UnexpectedEof)?;
            assert_eq!(io::check(&mut record, &header), Ok(()));
            let mut out = Vec::new();
            assert_eq!(record.write_line(&header, &mut out), Ok(()));
            assert_eq!(text(&out), text(&tabs(want)));
        }
        assert!(io::read_bcf(&mut reader)?.is_none());
        Ok(())
    }

    #[test]
    fn numbers_are_those_of_c() {
        for (value, want) in [
            (0.1, "0.1"),
            (1e-5, "1e-05"),
            (0.0001, "0.0001"),
            (999_999.0, "999999"),
            (1_234_567.0, "1.23457e+06"),
            (f32::NEG_INFINITY, "-inf"),
        ] {
            let mut out = Vec::new();
            number::write_float(&mut out, value);
            assert_eq!(text(&out), want);
        }
        assert_eq!(number::strtod(b" -0x1p3z"), (-8.0, 7));
        assert_eq!(number::strtod(b"1e+"), (1.0, 1));
        let (nan, end) = number::strtod(b"nan(19999999999)");
        assert_eq!(((nan as f32).to_bits(), end), (0x7fc0_0025, 16));
    }

    #[test]
    fn a_header_keeps_the_first_of_two_lines() {
        let mut header = Header::default();
        let again = HEADER.replace("##contig", "##INFO=<ID=DP,Number=2,Type=Float>\n##contig");
        assert_eq!(header.parse(again.as_bytes()), Ok(()));
        let depth = header
            .ids
            .find(b"DP")
            .map(|e| (e.number(INFO), e.value_type(INFO)));
        assert_eq!(depth, Some((1, HT_INT)));
        assert_eq!(header.ids.id(b"PASS"), 0);
        assert_eq!(header.samples().len(), 2);
    }
}

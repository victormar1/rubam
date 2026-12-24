//! File format detection, with the results htslib reports.

use super::input::Input;
use std::io::{self, Read};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    Unknown,
    Alignments,
    Variants,
    Index,
    Regions,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Unknown,
    Binary,
    Text,
    Sam,
    Bam,
    Bai,
    Cram,
    Crai,
    Vcf,
    Bcf,
    Csi,
    Gzi,
    Tbi,
    Bed,
    Htsget,
    Empty,
    Fasta,
    Fastq,
    Fai,
    Fqi,
    Crypt4gh,
    D4,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    None,
    Gzip,
    Bgzf,
    Custom,
    Bzip2,
    Razf,
    Xz,
    Zstd,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Format {
    pub category: Category,
    pub kind: Kind,
    pub major: i16,
    pub minor: i16,
    pub compression: Compression,
}

impl Format {
    pub const fn new(category: Category, kind: Kind, compression: Compression) -> Self {
        Self {
            category,
            kind,
            major: -1,
            minor: -1,
            compression,
        }
    }

    /// The wording of `hts_format_description`.
    pub fn description(&self) -> String {
        use Compression as C;
        use Kind as K;
        let mut text = match self.kind {
            K::Sam => "SAM",
            K::Bam => "BAM",
            K::Cram => "CRAM",
            K::Fasta => "FASTA",
            K::Fastq => "FASTQ",
            K::Vcf => "VCF",
            K::Bcf if self.major == 1 => "Legacy BCF",
            K::Bcf => "BCF",
            K::Bai => "BAI",
            K::Crai => "CRAI",
            K::Csi => "CSI",
            K::Fai => "FASTA-IDX",
            K::Fqi => "FASTQ-IDX",
            K::Gzi => "GZI",
            K::Tbi => "Tabix",
            K::Bed => "BED",
            K::D4 => "D4",
            K::Htsget => "htsget",
            K::Crypt4gh => "crypt4gh",
            K::Empty => "empty",
            K::Unknown | K::Binary | K::Text => "unknown",
        }
        .to_owned();
        if self.major >= 0 {
            text += &format!(" version {}", self.major);
            if self.minor >= 0 {
                text += &format!(".{}", self.minor);
            }
        }
        text += match self.compression {
            C::Bzip2 => " bzip2-compressed",
            C::Razf => " legacy-RAZF-compressed",
            C::Xz => " XZ-compressed",
            C::Zstd => " Zstandard-compressed",
            C::Custom => " compressed",
            C::Gzip => " gzip-compressed",
            C::Bgzf if matches!(self.kind, K::Bam | K::Bcf | K::Csi | K::Tbi) => " compressed",
            C::Bgzf => " BGZF-compressed",
            C::None if matches!(self.kind, K::Bam | K::Bcf | K::Cram | K::Csi | K::Tbi) => {
                " uncompressed"
            }
            C::None => "",
        };
        text += match self.category {
            Category::Alignments => " sequence",
            Category::Variants => " variant calling",
            Category::Index => " index",
            Category::Regions => " genomic region",
            Category::Unknown => "",
        };
        text += match (self.compression, self.kind) {
            (
                C::None,
                K::Text
                | K::Sam
                | K::Crai
                | K::Vcf
                | K::Bed
                | K::Fai
                | K::Fqi
                | K::Fasta
                | K::Fastq
                | K::Htsget,
            ) => " text",
            (C::None, K::Empty) => "",
            _ => " data",
        };
        text
    }
}

fn text_only(s: &[u8]) -> bool {
    s.iter()
        .all(|&c| c >= b' ' || matches!(c, b'\t' | b'\r' | b'\n'))
}

fn is_base(c: u8) -> bool {
    matches!(
        c.to_ascii_uppercase(),
        b'A' | b'C'
            | b'M'
            | b'G'
            | b'R'
            | b'S'
            | b'V'
            | b'T'
            | b'W'
            | b'Y'
            | b'H'
            | b'K'
            | b'D'
            | b'B'
            | b'N'
            | b'U'
            | b'0'..=b'3'
    )
}

fn fastaq(s: &[u8]) -> bool {
    let Some(eol) = s.iter().position(|&c| c == b'\n') else {
        return text_only(s);
    };
    if !text_only(&s[..eol]) {
        return false;
    }
    let rest = &s[eol + 1..];
    match rest.iter().position(|&c| !is_base(c)) {
        None => true,
        Some(i) => matches!(rest[i], b'\r' | b'\n'),
    }
}

/// Column types of the first line: `i` number, `C` CIGAR, `O` optional field,
/// `s` strand, `Z` other text. The flag tells whether the line was complete.
fn columns(s: &[u8]) -> Option<(Vec<u8>, bool)> {
    const LIMIT: usize = 23;
    let mut found = Vec::new();
    let mut start = 0;
    for (i, &c) in s.iter().enumerate() {
        if (b' '..0x80).contains(&c) {
            continue;
        }
        if !matches!(c, b'\t' | b'\r' | b'\n') {
            return None;
        }
        found.push(column(&s[start..i]));
        if c != b'\t' || found.len() >= LIMIT {
            return Some((found, true));
        }
        start = i + 1;
    }
    Some((found, false))
}

fn column(s: &[u8]) -> u8 {
    let (mut digit, mut sign, mut operator, mut other) = (false, false, false, false);
    for (i, &c) in s.iter().enumerate() {
        if c.is_ascii_digit() {
            digit = true;
        } else if i == 0 && matches!(c, b'+' | b'-') {
            sign = true;
        } else if i > 0 && b"MIDNSHP=XB".contains(&c) && s[i - 1].is_ascii_digit() {
            operator = true;
        } else {
            other = true;
        }
    }
    match (digit, sign, operator, other) {
        (true, _, false, false) => b'i',
        (true, false, true, false) => b'C',
        _ => match s {
            b"*" => b'C',
            b"+" | b"-" | b"." => b's',
            _ if s.len() >= 5 && s[2] == b':' && s[4] == b':' => b'O',
            _ => b'Z',
        },
    }
}

fn matching(columns: &[u8], pattern: &[u8]) -> usize {
    for (i, &c) in columns.iter().enumerate() {
        match pattern.get(i) {
            Some(b'+') => return i,
            Some(&p) if p == c || p == b'Z' => {}
            _ => return 0,
        }
    }
    columns.len()
}

fn version(s: &[u8]) -> (i16, i16) {
    let number = |s: &[u8]| -> (i16, usize) {
        let n = s.iter().take_while(|c| c.is_ascii_digit()).count();
        let value = s[..n].iter().fold(0i16, |v, c| {
            v.wrapping_mul(10).wrapping_add(i16::from(c - b'0'))
        });
        (value, n)
    };
    let (major, n) = number(s);
    match s.get(n) {
        None => (-1, -1),
        Some(b'.') => {
            let (minor, m) = number(&s[n + 1..]);
            (major, if n + 1 + m < s.len() { minor } else { -1 })
        }
        Some(_) => (major, 0),
    }
}

fn extension(name: Option<&str>) -> String {
    let Some(name) = name.filter(|n| *n != "-") else {
        return String::new();
    };
    let name = name.split("##idx##").next().unwrap_or(name);
    let file = name.rsplit(['/', '\\']).next().unwrap_or(name);
    let mut parts = file.rsplit('.');
    let last = parts.next().unwrap_or_default().to_ascii_lowercase();
    if matches!(last.as_str(), "gz" | "bgz" | "bgzf") {
        parts.next().unwrap_or_default().to_ascii_lowercase()
    } else {
        last
    }
}

/// Identifies the content at the current position, without consuming it.
pub fn detect(input: &mut Input, name: Option<&str>) -> io::Result<Format> {
    use Category as G;
    use Kind as K;
    let mut found = Format::new(G::Unknown, K::Unknown, Compression::None);
    let head = input.peek(18)?.to_vec();
    let s: Vec<u8>;
    if head.starts_with(&[0x1f, 0x8b]) {
        found.compression = Compression::Gzip;
        if head.len() >= 18 && head[3] & 4 != 0 {
            if &head[12..16] == b"BC\x02\x00" {
                found.compression = Compression::Bgzf;
            } else if &head[12..16] == b"RAZF" {
                found.compression = Compression::Razf;
            }
        }
        let raw = input.peek(64 * 1024)?;
        let mut out = vec![0; 1024];
        let mut decoder = flate2::read::MultiGzDecoder::new(raw);
        let mut n = 0;
        while n < out.len() {
            match decoder.read(&mut out[n..]) {
                Ok(0) | Err(_) => break,
                Ok(got) => n += got,
            }
        }
        out.truncate(n);
        s = out;
    } else if head.len() >= 10
        && head.starts_with(b"BZh")
        && (&head[4..10] == b"\x31\x41\x59\x26\x53\x59"
            || &head[4..10] == b"\x17\x72\x45\x38\x50\x90")
    {
        found.compression = Compression::Bzip2;
        if head[4] == 0x31 {
            return Ok(found);
        }
        s = Vec::new();
    } else if head.starts_with(b"\xfd7zXZ\0") {
        found.compression = Compression::Xz;
        return Ok(found);
    } else if head.starts_with(b"\x28\xb5\x2f\xfd") {
        found.compression = Compression::Zstd;
        return Ok(found);
    } else {
        s = input.peek(1024)?.to_vec();
    }
    if s.is_empty() {
        found.kind = K::Empty;
        return Ok(found);
    }
    let set = |category, kind, (major, minor)| Format {
        category,
        kind,
        major,
        minor,
        ..found
    };
    let extension = extension(name);
    if s.len() >= 6 && s.starts_with(b"CRAM") && (1..=7).contains(&s[4]) && s[5] <= 7 {
        found.compression = Compression::Custom;
        return Ok(Format {
            category: G::Alignments,
            kind: K::Cram,
            major: i16::from(s[4]),
            minor: i16::from(s[5]),
            ..found
        });
    }
    if s.len() >= 4 && s[3] <= 4 {
        let format = match &s[..4] {
            b"BAM\x01" => set(G::Alignments, K::Bam, (1, -1)),
            b"BAI\x01" => set(G::Index, K::Bai, (-1, -1)),
            b"BCF\x04" => set(G::Variants, K::Bcf, (1, -1)),
            b"BCF\x02" => {
                let minor = s.get(4).filter(|&&v| v <= 2).map_or(0, |&v| i16::from(v));
                set(G::Variants, K::Bcf, (2, minor))
            }
            b"CSI\x01" => set(G::Index, K::Csi, (1, -1)),
            b"TBI\x01" => set(G::Index, K::Tbi, (-1, -1)),
            _ if extension == "gzi" => set(G::Index, K::Gzi, (-1, -1)),
            _ => found,
        };
        return Ok(format);
    }
    if s.starts_with(b"##fileformat=VCF") {
        let v = if s.len() >= 21 && s[16] == b'v' {
            version(&s[17..])
        } else {
            (-1, -1)
        };
        return Ok(set(G::Variants, K::Vcf, v));
    }
    if [&b"@HD\t"[..], b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"]
        .iter()
        .any(|tag| s.starts_with(tag))
    {
        let v = if s.starts_with(b"@HD\tVN:") {
            version(&s[7..])
        } else {
            (1, -1)
        };
        return Ok(set(G::Alignments, K::Sam, v));
    }
    if s.starts_with(b"d4\xdd\xdd") {
        return Ok(set(G::Regions, K::D4, (-1, -1)));
    }
    let dense: Vec<u8> = s
        .iter()
        .copied()
        .filter(|c| !c.is_ascii_whitespace())
        .take(10)
        .collect();
    if dense == b"{\"htsget\":" {
        return Ok(set(G::Unknown, K::Htsget, (-1, -1)));
    }
    if s.len() > 8 && s.starts_with(b"crypt4gh") {
        return Ok(set(G::Unknown, K::Crypt4gh, (-1, -1)));
    }
    if s[0] == b'>' && fastaq(&s) {
        return Ok(set(G::Alignments, K::Fasta, (-1, -1)));
    }
    if s[0] == b'@' && fastaq(&s) {
        return Ok(set(G::Alignments, K::Fastq, (-1, -1)));
    }
    if let Some((cols, complete)) = columns(&s) {
        let gzip = found.compression == Compression::Gzip;
        if matching(&cols, b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+") >= 9 + 2 * usize::from(complete) {
            return Ok(set(G::Alignments, K::Sam, (1, -1)));
        }
        if gzip && matching(&cols, b"iiiiii") == 6 {
            return Ok(set(G::Index, K::Crai, (-1, -1)));
        }
        if extension.contains("fqi") && matching(&cols, b"Ziiiii") == 6 {
            return Ok(set(G::Index, K::Fqi, (-1, -1)));
        }
        if extension.contains("fai") && matching(&cols, b"Ziiii") == 5 {
            return Ok(set(G::Index, K::Fai, (-1, -1)));
        }
        if matching(&cols, b"Zii+") >= 3 {
            return Ok(set(G::Regions, K::Bed, (-1, -1)));
        }
    }
    if text_only(&s) {
        found.kind = K::Text;
    }
    Ok(found)
}

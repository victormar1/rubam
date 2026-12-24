//! Regions such as `chr1:1,000-2k`, as htslib reads them.

use crate::hts::{
    bam::Header,
    index::{MAX_POS, NOCOOR, START},
    log,
};

/// `hts_parse_decimal`: a number with thousands separators, a fraction, an
/// exponent or a suffix, and what follows it.
fn decimal(text: &[u8]) -> (i64, &[u8]) {
    let blank = text.iter().take_while(|c| c.is_ascii_whitespace()).count();
    let mut at = blank;
    let peek = |at: usize| text.get(at).copied().unwrap_or(0);
    let negative = peek(at) == b'-';
    at += usize::from(matches!(peek(at), b'-' | b'+'));
    let (mut n, mut digits, mut exponent) = (0i64, 0, 0i32);
    let mut push = |c: u8| {
        n = n.wrapping_mul(10).wrapping_add(i64::from(c - b'0'));
        digits += 1;
    };
    while peek(at).is_ascii_digit() || peek(at) == b',' {
        if peek(at) != b',' {
            push(peek(at));
        }
        at += 1;
    }
    if peek(at) == b'.' {
        at += 1;
        while peek(at).is_ascii_digit() {
            push(peek(at));
            exponent -= 1;
            at += 1;
        }
    }
    match peek(at) {
        b'e' | b'E' => {
            at += 1;
            let down = peek(at) == b'-';
            at += usize::from(matches!(peek(at), b'-' | b'+'));
            let mut value = 0i32;
            while peek(at).is_ascii_digit() {
                value = value
                    .saturating_mul(10)
                    .saturating_add(i32::from(peek(at) - b'0'));
                at += 1;
            }
            exponent = exponent.saturating_add(if down { -value } else { value });
        }
        b'k' | b'K' => (exponent, at) = (exponent + 3, at + 1),
        b'm' | b'M' => (exponent, at) = (exponent + 6, at + 1),
        b'g' | b'G' => (exponent, at) = (exponent + 9, at + 1),
        _ => {}
    }
    if digits == 0 {
        return (0, text);
    }
    while exponent != 0 && n != 0 {
        if exponent > 0 {
            n = n.wrapping_mul(10);
            exponent -= 1;
        } else {
            n /= 10;
            exponent += 1;
        }
    }
    (if negative { n.wrapping_neg() } else { n }, &text[at..])
}

fn refuse<T>(message: std::fmt::Arguments<'_>) -> Option<T> {
    log::error!("hts_parse_region", "{message}");
    None
}

/// Reference and half-open interval. `.` is the whole file, `*` the records
/// without a position. `None` if the region is invalid or its name unknown.
pub(super) fn parse(text: &[u8], header: &Header) -> Option<(i32, i64, i64)> {
    find(text, |name| header.tid(name).ok().flatten())
}

/// Like `parse`, with another list of names.
pub(crate) fn find(text: &[u8], tid: impl Fn(&[u8]) -> Option<i32>) -> Option<(i32, i64, i64)> {
    match text {
        b"." => return Some((START, 0, 0)),
        b"*" => return Some((NOCOOR, 0, 0)),
        _ => {}
    }
    let show = String::from_utf8_lossy;
    let unexpected = |rest| {
        refuse(format_args!(
            "Unexpected string \"{}\" after region",
            show(rest)
        ))
    };
    let (name, rest) = if let Some(quoted) = text.strip_prefix(b"{") {
        let Some(close) = quoted.iter().position(|&c| c == b'}') else {
            return refuse(format_args!("Mismatching braces in \"{}\"", show(text)));
        };
        let after = &quoted[close + 1..];
        match after.strip_prefix(b":") {
            Some(rest) => (&quoted[..close], rest),
            None => {
                let whole = &quoted[..quoted.len() - 1];
                return tid(whole).map(|tid| (tid, 0, MAX_POS));
            }
        }
    } else {
        let colon = text.iter().rposition(|&c| c == b':');
        let Some(colon) = colon else {
            return tid(text).map(|tid| (tid, 0, MAX_POS));
        };
        if let Some(whole) = tid(text) {
            // The name of a reference may look like a region of another one.
            if tid(&text[..colon]).is_some() {
                let (name, rest) = (show(&text[..colon]), show(&text[colon..]));
                let quoted = format_args!("{{{name}{rest}}} or {{{name}}}{rest}");
                return refuse(format_args!("Range is ambiguous. Use {quoted} instead"));
            }
            return Some((whole, 0, MAX_POS));
        }
        (&text[..colon], &text[colon + 1..])
    };
    let tid = tid(name)?;
    let (start, after) = decimal(rest);
    let start = start - 1;
    let next = after.first().copied().unwrap_or(0);
    if start < 0 {
        if start != -1 && next == b'-' && !rest.is_empty() {
            return refuse(format_args!("Coordinates must be > 0"));
        }
        if next.is_ascii_digit() || next == 0 || next == b',' {
            let end = if start == -1 { MAX_POS } else { -(start + 1) };
            return Some((tid, 0, end));
        }
        if start < -1 {
            return unexpected(after);
        }
    }
    let end = match next {
        0 => MAX_POS,
        b'-' => {
            let (end, after) = decimal(&after[1..]);
            if !matches!(after.first(), None | Some(b',')) {
                return unexpected(after);
            }
            end
        }
        _ => return unexpected(after),
    };
    let end = if end == 0 { MAX_POS } else { end };
    (start < end).then_some((tid, start, end))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regions_are_read_like_htslib() {
        let names = ["chr1", "chr1:5-6", "HLA:01"];
        let names: Vec<_> = names.iter().map(|n| n.as_bytes().to_vec()).collect();
        let header = Header::new(Vec::new(), names, vec![1000; 3]);
        let read = |text: &str| parse(text.as_bytes(), &header);
        assert_eq!(read("chr1"), Some((0, 0, MAX_POS)));
        assert_eq!(read("chr1:1,000-2k"), Some((0, 999, 2000)));
        assert_eq!(read("chr1:10-"), Some((0, 9, MAX_POS)));
        assert_eq!(read("chr1:-100"), Some((0, 0, 100)));
        assert_eq!(read("chr1:5-6"), None);
        assert_eq!(read("{chr1:5-6}:2-3"), Some((1, 1, 3)));
        assert_eq!(read("HLA:01"), Some((2, 0, MAX_POS)));
        assert_eq!(read("HLA:01:1.5e2-200"), Some((2, 149, 200)));
        assert_eq!(read("chr1:20-10"), None);
        assert_eq!(read("chr1:0-10"), Some((0, -1, 10)));
        assert_eq!(read("*"), Some((NOCOOR, 0, 0)));
        assert_eq!(read("chr2:1-2"), None);
    }
}

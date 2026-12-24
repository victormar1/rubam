//! Numbers in the text of a VCF, read and written as C and htslib do.

/// `hts_str2int`: value, length read, and whether it did not fit in 64 bits.
pub fn read_int(s: &[u8]) -> (i64, usize, bool) {
    let negative = s.first() == Some(&b'-');
    let sign = usize::from(matches!(s.first(), Some(b'-' | b'+')));
    let limit = i64::MAX as u64 + u64::from(negative);
    let mut n = 0u64;
    let mut i = sign;
    let mut overflow = false;
    while let Some(d) = s.get(i).map(|c| c.wrapping_sub(b'0')).filter(|d| *d < 10) {
        i += 1;
        if overflow {
            continue;
        }
        match n.checked_mul(10).and_then(|n| n.checked_add(u64::from(d))) {
            Some(next) if next <= limit => n = next,
            _ => {
                n = limit;
                overflow = true;
            }
        }
    }
    // A sign alone is read, and is zero.
    let value = if negative { n.wrapping_neg() } else { n } as i64;
    (value, i, overflow)
}

/// `hts_str2uint` limited to `bits`.
pub fn read_uint(s: &[u8], bits: u32) -> (u64, usize, bool) {
    let limit = u64::MAX >> (64 - bits);
    let mut n = 0u64;
    let mut i = usize::from(s.first() == Some(&b'+'));
    let mut overflow = false;
    while let Some(d) = s.get(i).map(|c| c.wrapping_sub(b'0')).filter(|d| *d < 10) {
        i += 1;
        if overflow {
            continue;
        }
        match n.checked_mul(10).and_then(|n| n.checked_add(u64::from(d))) {
            Some(next) if next <= limit => n = next,
            _ => {
                n = limit;
                overflow = true;
            }
        }
    }
    (n, i, overflow)
}

const POWERS: [f64; 16] = [
    1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
];

fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t'..=b'\r')
}

/// `hts_str2dbl`: value and length read, 0 if there is no number.
pub fn read_float(s: &[u8]) -> (f64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = s.iter().take_while(|c| is_space(**c)).count();
    let negative = at(i) == b'-';
    if matches!(at(i), b'-' | b'+') {
        i += 1;
    }
    let plain = match at(i) {
        b'1'..=b'9' => true,
        b'0' => at(i + 1) | 0x20 != b'x',
        _ => false,
    };
    if !plain {
        return strtod(s);
    }
    while at(i) == b'0' {
        i += 1;
    }
    // Up to 14 characters, the point included: exact in a double.
    let end = i + 14;
    let mut n = 0u64;
    while i < end && at(i).is_ascii_digit() {
        n = n * 10 + u64::from(at(i) - b'0');
        i += 1;
    }
    let mut decimals = 0;
    if i < end && at(i) == b'.' {
        i += 1;
        // The point has used one more character.
        let start = i;
        while i < end && at(i).is_ascii_digit() {
            n = n * 10 + u64::from(at(i) - b'0');
            i += 1;
        }
        decimals = i - start;
    }
    if i == end || matches!(at(i), b'e' | b'E') {
        return strtod(s);
    }
    let value = n as f64 / POWERS[decimals];
    (if negative { -value } else { value }, i)
}

/// The low bits glibc gives to `nan(text)`: `text` as `strtoull` reads it in
/// any base, 0 if it is not a whole number.
fn nan_payload(text: &[u8]) -> u64 {
    let (digits, base) = match text {
        [b'0', b'x' | b'X', digits @ ..] if !digits.is_empty() => (digits, 16),
        [b'0', digits @ ..] if !digits.is_empty() => (digits, 8),
        _ => (text, 10),
    };
    let mut value = 0u64;
    for c in digits {
        let Some(digit) = char::from(*c).to_digit(base) else {
            return 0;
        };
        let next = value.checked_mul(base.into());
        value = next
            .and_then(|v| v.checked_add(digit.into()))
            .unwrap_or(u64::MAX);
    }
    value & 0x0007_ffff_ffff_ffff
}

/// C `strtod`: value and length read, 0 if there is no number.
pub fn strtod(s: &[u8]) -> (f64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let word = |i: usize, w: &[u8]| {
        s.get(i..i + w.len())
            .is_some_and(|t| t.eq_ignore_ascii_case(w))
    };
    let start = s.iter().take_while(|c| is_space(**c)).count();
    let negative = at(start) == b'-';
    let i = start + usize::from(matches!(at(start), b'-' | b'+'));
    let signed = |v: f64| if negative { -v } else { v };

    if word(i, b"infinity") {
        return (signed(f64::INFINITY), i + 8);
    }
    if word(i, b"inf") {
        return (signed(f64::INFINITY), i + 3);
    }
    if word(i, b"nan") {
        let mut end = i + 3;
        let mut payload = 0;
        if at(end) == b'(' {
            let inside = s[end + 1..]
                .iter()
                .take_while(|c| c.is_ascii_alphanumeric() || **c == b'_')
                .count();
            if at(end + 1 + inside) == b')' {
                payload = nan_payload(&s[end + 1..end + 1 + inside]);
                end += inside + 2;
            }
        }
        let quiet = 0x7ff8_0000_0000_0000;
        return (signed(f64::from_bits(quiet | payload)), end);
    }
    if at(i) == b'0' && at(i + 1) | 0x20 == b'x' {
        if let Some((value, end)) = hexadecimal(s, i + 2) {
            return (signed(value), end);
        }
    }

    let digits = |from: usize| {
        let rest = s.get(from..).unwrap_or_default();
        rest.iter().take_while(|c| c.is_ascii_digit()).count()
    };
    let whole = digits(i);
    let mut end = i + whole;
    let mut fraction = 0;
    if at(end) == b'.' {
        fraction = digits(end + 1);
        if whole + fraction > 0 {
            end += 1 + fraction;
        }
    }
    if whole + fraction == 0 {
        return (0.0, 0);
    }
    if at(end) | 0x20 == b'e' {
        let sign = usize::from(matches!(at(end + 1), b'-' | b'+'));
        let exponent = digits(end + 1 + sign);
        if exponent > 0 {
            end += 1 + sign + exponent;
        }
    }
    let value = std::str::from_utf8(&s[i..end])
        .ok()
        .and_then(|t| t.parse::<f64>().ok())
        .unwrap_or(0.0);
    (signed(value), end)
}

fn hexadecimal(s: &[u8], from: usize) -> Option<(f64, usize)> {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let mut i = from;
    let (mut mantissa, mut exponent, mut digits, mut point) = (0u64, 0i64, 0u32, false);
    loop {
        if at(i) == b'.' && !point {
            point = true;
        } else if let Some(d) = (at(i) as char).to_digit(16) {
            digits = 1;
            if mantissa >> 58 == 0 {
                mantissa = mantissa << 4 | u64::from(d);
                exponent -= if point { 4 } else { 0 };
            } else {
                // Beyond the precision: only the size and a sticky bit count.
                mantissa |= u64::from(d != 0);
                exponent += if point { 0 } else { 4 };
            }
        } else {
            break;
        }
        i += 1;
    }
    if digits == 0 {
        return None;
    }
    if at(i) | 0x20 == b'p' {
        let rest = s.get(i + 1..).unwrap_or_default();
        let sign = usize::from(matches!(rest.first(), Some(b'-' | b'+')));
        if rest.get(sign).is_some_and(u8::is_ascii_digit) {
            let (value, used) = crate::hts::tbx::parse_integer(rest, 10);
            exponent = exponent.saturating_add(value);
            i += 1 + used;
        }
    }
    let power = exponent.clamp(-2000, 2000) as i32;
    // Two steps, so that the power itself neither overflows nor vanishes.
    let half = power / 2;
    Some((
        mantissa as f64 * 2f64.powi(half) * 2f64.powi(power - half),
        i,
    ))
}

/// Digits of the numbers below 1000, then how many they are.
static SMALL: [[u8; 4]; 1000] = {
    let mut out = [[0; 4]; 1000];
    let mut n = 0;
    while n < 1000 {
        let (a, b, c) = (n / 100, n / 10 % 10, n % 10);
        let (a, b, c) = (b'0' + a as u8, b'0' + b as u8, b'0' + c as u8);
        out[n] = match n {
            0..10 => [c, 0, 0, 1],
            10..100 => [b, c, 0, 2],
            _ => [a, b, c, 3],
        };
        n += 1;
    }
    out
};

/// `kputw`
pub fn write_int(out: &mut Vec<u8>, value: i64) {
    if let Some([digits @ .., n]) = usize::try_from(value).ok().and_then(|n| SMALL.get(n)) {
        // A copy of fixed size is faster than one digit at a time.
        let end = out.len() + usize::from(*n);
        out.extend_from_slice(digits);
        out.truncate(end);
        return;
    }
    let mut buffer = [0u8; 20];
    let mut at = buffer.len();
    let mut n = value.unsigned_abs();
    loop {
        at -= 1;
        buffer[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    if value < 0 {
        out.push(b'-');
    }
    out.extend_from_slice(&buffer[at..]);
}

/// C `%g` of a positive number, an infinity or a NaN.
fn general(out: &mut Vec<u8>, d: f64) {
    if d.is_nan() {
        out.extend_from_slice(if d.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
        return;
    }
    if d.is_infinite() {
        out.extend_from_slice(b"inf");
        return;
    }
    let text = format!("{d:.5e}");
    let (mantissa, exponent) = text.split_once('e').unwrap_or((&text, "0"));
    let exponent: i32 = exponent.parse().unwrap_or(0);
    let trim = |t: &str| {
        let kept = match t.contains('.') {
            true => t.trim_end_matches('0').trim_end_matches('.'),
            false => t,
        };
        kept.to_owned()
    };
    if (-4..6).contains(&exponent) {
        let fixed = format!("{:.*}", (5 - exponent) as usize, d);
        out.extend_from_slice(trim(&fixed).as_bytes());
    } else {
        let sign = if exponent < 0 { '-' } else { '+' };
        let size = exponent.unsigned_abs();
        out.extend_from_slice(format!("{}e{sign}{size:02}", trim(mantissa)).as_bytes());
    }
}

/// `kputd`: `%g`, with htslib's own rounding for common sizes.
pub fn write_float(out: &mut Vec<u8>, value: f32) {
    let mut d = f64::from(value);
    if d == 0.0 {
        out.extend_from_slice(if d.is_sign_negative() { b"-0" } else { b"0" });
        return;
    }
    if d < 0.0 {
        out.push(b'-');
        d = -d;
    }
    if !(0.0001..=999_999.0).contains(&d) {
        return general(out, d);
    }
    // Six significant digits as an integer, and the place of the point.
    let (scale, decimals) = match d {
        _ if d < 0.001 => (1e9, 9),
        _ if d < 0.01 => (1e8, 8),
        _ if d < 0.1 => (1e7, 7),
        _ if d < 1.0 => (1e6, 6),
        _ if d < 10.0 => (1e5, 5),
        _ if d < 100.0 => (1e4, 4),
        _ if d < 1000.0 => (1e3, 3),
        _ if d < 10_000.0 => (1e2, 2),
        _ if d < 100_000.0 => (1e1, 1),
        _ => (1.0, 0),
    };
    let mut n = (d * scale).round_ties_even() as u32;
    let mut decimals = decimals;
    while decimals > 0 && n.is_multiple_of(10) {
        n /= 10;
        decimals -= 1;
    }
    let mut buffer = [b'0'; 12];
    let mut at = buffer.len();
    let mut written = 0;
    while n > 0 || written <= decimals {
        if written == decimals && decimals > 0 {
            at -= 1;
            buffer[at] = b'.';
        }
        at -= 1;
        buffer[at] = b'0' + (n % 10) as u8;
        n /= 10;
        written += 1;
    }
    out.extend_from_slice(&buffer[at..]);
}

//! The rANS codecs of CRAM: 4x8 (3.0) and Nx16 (3.1).

use super::block::{invalid, push_uint7, Take};
use std::{cell::RefCell, io};

const ORDER_1: u8 = 0x01;
const X32: u8 = 0x04;
pub const STRIPE: u8 = 0x08;
pub const NO_SIZE: u8 = 0x10;
const CAT: u8 = 0x20;
const RLE: u8 = 0x40;
pub const PACK: u8 = 0x80;

/// Bits of the frequencies of order 0.
const BITS: u32 = 12;
const LOW_4X8: u32 = 1 << 23;
const LOW_NX16: u32 = 1 << 15;

/// Size of the data that is worth 32 states.
const MANY: usize = 50_000;

type Frequencies = [u32; 256];

/// Decoding tables of the 256 contexts, one after the other.
type Contexts = [u32; 256 << BITS];

thread_local! {
    /// Kept, because so much memory takes longer to get than to use. All 0
    /// between uses.
    static CONTEXTS: RefCell<Vec<u32>> = const { RefCell::new(Vec::new()) };
}

fn bad() -> io::Error {
    invalid("bad rANS data")
}

// An entry of a decoding table is the symbol, the place in its range (12 bits
// from bit 8) and its frequency less one (from bit 20).

/// Fills the table of one context, and returns the number of slots left.
fn fill(table: &mut [u32], frequencies: &Frequencies) -> io::Result<usize> {
    let mut rest = table;
    for (symbol, &n) in (0u32..).zip(frequencies).filter(|(_, n)| **n > 0) {
        let (range, others) = rest.split_at_mut_checked(n as usize).ok_or_else(bad)?;
        for (place, slot) in (0u32..).zip(range) {
            *slot = (n - 1) << 20 | place << 8 | symbol;
        }
        rest = others;
    }
    Ok(rest.len())
}

#[inline(always)]
fn advance(state: u32, slot: u32, bits: u32) -> u32 {
    ((slot >> 20) + 1)
        .wrapping_mul(state >> bits)
        .wrapping_add(slot >> 8 & 0xfff)
}

/// Goes through a list of symbols where a run follows two neighbours.
fn alphabet(
    src: &mut &[u8],
    mut found: impl FnMut(&mut &[u8], usize) -> io::Result<()>,
) -> io::Result<()> {
    let mut symbol = src.byte()?;
    let mut run = 0;
    loop {
        found(src, usize::from(symbol))?;
        if run > 0 {
            run -= 1;
            symbol = symbol.checked_add(1).ok_or_else(bad)?;
            continue;
        }
        let next = src.byte()?;
        if next == 0 {
            return Ok(());
        }
        if Some(next) == symbol.checked_add(1) {
            run = src.byte()?;
        }
        symbol = next;
    }
}

fn symbols(src: &mut &[u8]) -> io::Result<[bool; 256]> {
    let mut used = [false; 256];
    alphabet(src, |_, symbol| {
        used[symbol] = true;
        Ok(())
    })?;
    Ok(used)
}

fn states<const N: usize>(src: &mut &[u8]) -> io::Result<[u32; N]> {
    let mut states = [0; N];
    for state in &mut states {
        *state = src.u32()?;
    }
    Ok(states)
}

fn zeros(size: usize) -> io::Result<Vec<u8>> {
    let mut out = Vec::new();
    out.try_reserve_exact(size).map_err(|_| bad())?;
    out.resize(size, 0);
    Ok(out)
}

fn fill_4x8(table: &mut [u32], src: &mut &[u8]) -> io::Result<()> {
    let mut frequencies = [0; 256];
    alphabet(src, |src, symbol| {
        let mut n = u32::from(src.byte()?);
        if n >= 0x80 {
            n = (n & 0x7f) << 8 | u32::from(src.byte()?);
        }
        frequencies[symbol] = if n == 0 { 1 << BITS } else { n };
        Ok(())
    })?;
    // Some writers leave the last slot out.
    if fill(table, &frequencies)? > 1 {
        return Err(bad());
    }
    Ok(())
}

/// Runs `decode` with empty tables, then empties those of the contexts it says.
fn with_contexts<T>(bits: u32, decode: impl FnOnce(&mut Contexts, &mut [bool; 256]) -> T) -> T {
    CONTEXTS.with_borrow_mut(|tables| {
        tables.resize(256 << BITS, 0);
        let mut used = [false; 256];
        let tables: &mut Contexts = tables.as_mut_slice().try_into().expect("size set above");
        let result = decode(tables, &mut used);
        for (table, _) in tables
            .chunks_exact_mut(1 << bits)
            .zip(used)
            .filter(|(_, used)| *used)
        {
            table.fill(0);
        }
        result
    })
}

#[inline(always)]
fn renew_4x8(state: &mut u32, src: &mut &[u8]) {
    // Written so as to compile without a branch for the first byte, which would
    // be mispredicted. The second one is rare.
    for _ in 0..2 {
        let Some((&byte, rest)) = src.split_first() else {
            return;
        };
        let low = *state < LOW_4X8;
        let next = *state << 8 | u32::from(byte);
        *state = if low { next } else { *state };
        *src = if low { rest } else { src };
        if *state >= LOW_4X8 {
            return;
        }
    }
}

/// `renew_4x8` from the next bytes of the source, of which `taken` are gone.
#[inline(always)]
fn take_4x8(state: &mut u32, bytes: &[u8; 8], taken: &mut usize) {
    let low = *state < LOW_4X8;
    let next = *state << 8 | u32::from(bytes[*taken % 8]);
    *state = if low { next } else { *state };
    *taken += usize::from(low);
    if *state < LOW_4X8 {
        *state = *state << 8 | u32::from(bytes[*taken % 8]);
        *taken += 1;
    }
}

pub fn decode_4x8(mut src: &[u8], expected: usize) -> io::Result<Vec<u8>> {
    let order = src.byte()?;
    let packed = src.u32()? as usize;
    let size = src.u32()? as usize;
    if packed != src.len() || size != expected || order > 1 {
        return Err(bad());
    }
    if order == 0 {
        let mut table = [0; 1 << BITS];
        fill_4x8(&mut table, &mut src)?;
        return order_0_by_4(src, size, &table, take_4x8, renew_4x8);
    }
    with_contexts(BITS, |tables, used| {
        alphabet(&mut src, |src, context| {
            used[context] = true;
            fill_4x8(&mut tables[context << BITS..][..1 << BITS], src)
        })?;
        order_1_by_4::<BITS>(src, size, tables, take_4x8, renew_4x8)
    })
}

/// Four symbols, one per state. `find` gives the slot of a state from the last
/// symbol. The compiler does not unroll loops on so few states, which would then
/// be in memory: they are apart.
#[inline(always)]
fn round_of_4<const BITS: u32>(
    [a, b, c, d]: &mut [u32; 4],
    last: [u8; 4],
    src: &mut &[u8],
    find: impl Fn(u32, u8) -> u32,
    take: impl Fn(&mut u32, &[u8; 8], &mut usize),
    renew: impl Fn(&mut u32, &mut &[u8]),
) -> [u8; 4] {
    let slots = [
        find(*a, last[0]),
        find(*b, last[1]),
        find(*c, last[2]),
        find(*d, last[3]),
    ];
    *a = advance(*a, slots[0], BITS);
    *b = advance(*b, slots[1], BITS);
    *c = advance(*c, slots[2], BITS);
    *d = advance(*d, slots[3], BITS);
    if let Some(bytes) = src.first_chunk() {
        let mut taken = 0;
        take(a, bytes, &mut taken);
        take(b, bytes, &mut taken);
        take(c, bytes, &mut taken);
        take(d, bytes, &mut taken);
        *src = &src[taken..];
    } else {
        renew(a, src);
        renew(b, src);
        renew(c, src);
        renew(d, src);
    }
    slots.map(|slot| slot as u8)
}

fn order_0_by_4(
    mut src: &[u8],
    size: usize,
    table: &[u32; 1 << BITS],
    take: impl Fn(&mut u32, &[u8; 8], &mut usize),
    renew: impl Fn(&mut u32, &mut &[u8]),
) -> io::Result<Vec<u8>> {
    let mut states = states::<4>(&mut src)?;
    let mut out = zeros(size)?;
    let find = |state: u32, _| table[state as usize % (1 << BITS)];
    let (rounds, rest) = out.as_chunks_mut::<4>();
    for round in rounds {
        *round = round_of_4::<BITS>(&mut states, [0; 4], &mut src, find, &take, &renew);
    }
    for (state, byte) in states.iter().zip(rest) {
        *byte = find(*state, 0) as u8;
    }
    Ok(out)
}

/// Each state decodes its part of the output, and the last one what remains.
fn order_1_by_4<const BITS: u32>(
    mut src: &[u8],
    size: usize,
    table: &Contexts,
    take: impl Fn(&mut u32, &[u8; 8], &mut usize),
    renew: impl Fn(&mut u32, &mut &[u8]),
) -> io::Result<Vec<u8>> {
    let mut states = states::<4>(&mut src)?;
    let mut out = zeros(size)?;
    let find =
        |state: u32, last: u8| table[(usize::from(last) << BITS) | (state as usize % (1 << BITS))];
    let mut last = [0; 4];
    let (a, rest) = out.split_at_mut(size / 4);
    let (b, rest) = rest.split_at_mut(size / 4);
    let (c, d) = rest.split_at_mut(size / 4);
    let (d, rest) = d.split_at_mut(size / 4);
    for (((a, b), c), d) in a.iter_mut().zip(b).zip(c).zip(d) {
        last = round_of_4::<BITS>(&mut states, last, &mut src, find, &take, &renew);
        [*a, *b, *c, *d] = last;
    }
    let (state, last) = (&mut states[3], &mut last[3]);
    for byte in rest {
        let slot = find(*state, *last);
        *last = slot as u8;
        *byte = *last;
        *state = advance(*state, slot, BITS);
        renew(state, &mut src);
    }
    Ok(out)
}

#[inline(always)]
fn renew_nx16(state: &mut u32, src: &mut &[u8]) {
    if let Some((word, rest)) = src.split_first_chunk::<2>() {
        // Written so as to compile without a branch, which would be mispredicted.
        let low = *state < LOW_NX16;
        let next = *state << 16 | u32::from(u16::from_le_bytes(*word));
        *state = if low { next } else { *state };
        *src = if low { rest } else { src };
    }
}

/// `renew_nx16` from the next bytes of the source, of which `taken` are gone.
#[inline(always)]
fn take_nx16(state: &mut u32, bytes: &[u8; 8], taken: &mut usize) {
    let low = *state < LOW_NX16;
    let word = [bytes[*taken % 8], bytes[(*taken + 1) % 8]];
    let next = *state << 16 | u32::from(u16::from_le_bytes(word));
    *state = if low { next } else { *state };
    *taken += 2 * usize::from(low);
}

/// Leaves the symbols of the slots, one per state. What the states do not share
/// is in a loop of its own, for the compiler to make vector instructions of it.
#[inline(always)]
fn step_by_32<const BITS: u32>(states: &mut [u32; 32], slots: &[u32; 32], src: &mut &[u8]) {
    for (state, &slot) in states.iter_mut().zip(slots) {
        *state = advance(*state, slot, BITS);
    }
    let Some(words) = src.as_chunks::<2>().0.first_chunk::<32>() else {
        states.iter_mut().for_each(|state| renew_nx16(state, src));
        return;
    };
    let mut taken = 0;
    for state in states {
        let low = *state < LOW_NX16;
        let next = *state << 16 | u32::from(u16::from_le_bytes(words[taken % 32]));
        *state = if low { next } else { *state };
        taken += usize::from(low);
    }
    *src = &src[2 * taken..];
}

fn order_0_by_32(mut src: &[u8], size: usize, table: &[u32; 1 << BITS]) -> io::Result<Vec<u8>> {
    let mut states = states(&mut src)?;
    let mut out = zeros(size)?;
    let (rounds, rest) = out.as_chunks_mut();
    for round in rounds {
        let slots = states.map(|state| table[state as usize % (1 << BITS)]);
        *round = slots.map(|slot| slot as u8);
        step_by_32::<BITS>(&mut states, &slots, &mut src);
    }
    for (state, byte) in states.iter().zip(rest) {
        *byte = table[*state as usize % (1 << BITS)] as u8;
    }
    Ok(out)
}

fn order_1_by_32<const BITS: u32>(
    mut src: &[u8],
    size: usize,
    table: &Contexts,
) -> io::Result<Vec<u8>> {
    let mut states = states::<32>(&mut src)?;
    let mut out = zeros(size)?;
    let part = size / 32;
    let mut parts = out.chunks_exact_mut(part.max(1));
    let mut parts: [_; 32] = std::array::from_fn(|_| parts.next().unwrap_or_default());
    // The context of a symbol is the one before it.
    let find = |slot: u32, state: u32| {
        let context = usize::from(slot as u8);
        table[(context << BITS) | (state as usize % (1 << BITS))]
    };
    let mut slots = [0; 32];
    for i in 0..part {
        for (slot, state) in slots.iter_mut().zip(&states) {
            *slot = find(*slot, *state);
        }
        for (part, slot) in parts.iter_mut().zip(&slots) {
            if let Some(byte) = part.get_mut(i) {
                *byte = *slot as u8;
            }
        }
        step_by_32::<BITS>(&mut states, &slots, &mut src);
    }
    let (mut state, mut slot) = (states[31], slots[31]);
    for byte in &mut out[part * 32..] {
        slot = find(slot, state);
        *byte = slot as u8;
        state = advance(state, slot, BITS);
        renew_nx16(&mut state, &mut src);
    }
    Ok(out)
}

/// Scales frequencies whose sum is a smaller power of two.
fn scale(frequencies: &mut Frequencies, bits: u32) -> io::Result<()> {
    let total = frequencies
        .iter()
        .try_fold(0u32, |sum, &n| sum.checked_add(n))
        .filter(|&total| total <= 1 << bits && total.is_power_of_two())
        .ok_or_else(bad)?;
    let shift = bits - total.ilog2();
    frequencies.iter_mut().for_each(|n| *n <<= shift);
    Ok(())
}

fn order_0(mut src: &[u8], size: usize, many: bool) -> io::Result<Vec<u8>> {
    let mut frequencies = symbols(&mut src)?.map(u32::from);
    for n in frequencies.iter_mut().filter(|n| **n > 0) {
        *n = src.uint7()?;
    }
    scale(&mut frequencies, BITS)?;
    let mut table = [0; 1 << BITS];
    fill(&mut table, &frequencies)?;
    if many {
        order_0_by_32(src, size, &table)
    } else {
        order_0_by_4(src, size, &table, take_nx16, renew_nx16)
    }
}

/// Fills the decoding tables of every context, and returns what follows them.
fn contexts<'a>(
    mut src: &'a [u8],
    bits: u32,
    tables: &mut Contexts,
    used: &mut [bool; 256],
) -> io::Result<&'a [u8]> {
    *used = symbols(&mut src)?;
    for context in (0..256).filter(|&c| used[c]) {
        let mut frequencies = [0; 256];
        let mut zeros = 0;
        for symbol in (0..256).filter(|&s| used[s]) {
            if zeros > 0 {
                zeros -= 1;
                continue;
            }
            frequencies[symbol] = src.uint7()?;
            if frequencies[symbol] == 0 {
                zeros = src.byte()?;
            }
        }
        if frequencies != [0; 256] {
            scale(&mut frequencies, bits)?;
            fill(&mut tables[context << bits..][..1 << bits], &frequencies)?;
        }
    }
    Ok(src)
}

fn order_1(mut src: &[u8], size: usize, many: bool) -> io::Result<Vec<u8>> {
    let head = src.byte()?;
    let bits = u32::from(head >> 4);
    if bits != 10 && bits != 12 {
        return Err(bad());
    }
    with_contexts(bits, |tables, used| {
        if head & 1 != 0 {
            let size = src.uint7()? as usize;
            let packed = src.uint7()? as usize;
            let packed = order_0(src.cut(packed)?, size, false)?;
            contexts(&packed, bits, tables, used)?;
        } else {
            src = contexts(src, bits, tables, used)?;
        }
        // The loops are faster when the size of the tables is a constant.
        match (many, bits) {
            (true, 10) => order_1_by_32::<10>(src, size, tables),
            (true, _) => order_1_by_32::<12>(src, size, tables),
            (false, 10) => order_1_by_4::<10>(src, size, tables, take_nx16, renew_nx16),
            (false, _) => order_1_by_4::<12>(src, size, tables, take_nx16, renew_nx16),
        }
    })
}

/// Decodes a stream, whose size is needed only if it does not have it.
pub fn decode_nx16(mut src: &[u8], size: Option<usize>) -> io::Result<Vec<u8>> {
    let flags = src.byte()?;
    if flags & STRIPE != 0 {
        return stripes(src, size);
    }
    let size = match size {
        _ if flags & NO_SIZE == 0 => {
            let own = src.uint7()? as usize;
            if size.is_some_and(|size| own > size) || own >= i32::MAX as usize {
                return Err(bad());
            }
            own
        }
        Some(size) => size,
        None => return Err(bad()),
    };
    let many = flags & X32 != 0;
    let entropy = |order: u8, src: &[u8], size| match order {
        0 => order_0(src, size, many),
        _ => order_1(src, size, many),
    };
    let mut packed_size = size;
    let mut map: &[u8] = &[];
    if flags & PACK != 0 {
        let count = match src.byte()? {
            0 => 256,
            n => usize::from(n),
        };
        if count <= 16 {
            map = src.cut(count)?;
        }
        packed_size = src.uint7()? as usize;
        if packed_size > size {
            return Err(bad());
        }
    }
    let mut runs = None;
    let mut literals = packed_size;
    if flags & RLE != 0 {
        let head = src.uint7()? as usize;
        literals = src.uint7()? as usize;
        if literals > packed_size {
            return Err(bad());
        }
        runs = Some(if head & 1 != 0 {
            src.cut((head / 2).min(src.len()))?.to_vec()
        } else {
            let packed = src.uint7()? as usize;
            entropy(0, src.cut(packed)?, head / 2)?
        });
    }
    let mut data = if src.is_empty() {
        Vec::new()
    } else if flags & CAT != 0 {
        src.cut(literals)?.to_vec()
    } else {
        entropy(flags & ORDER_1, src, literals)?
    };
    if let Some(runs) = runs {
        data = expand_runs(&data, &runs, packed_size)?;
    }
    if flags & PACK != 0 && !map.is_empty() {
        data = unpack(&data, map, size)?;
    }
    Ok(data)
}

fn stripes(mut src: &[u8], expected: Option<usize>) -> io::Result<Vec<u8>> {
    let size = src.uint7()? as usize;
    let count = usize::from(src.byte()?);
    if count == 0 || size >= i32::MAX as usize || expected.is_some_and(|n| n != size) {
        return Err(bad());
    }
    let packed: Vec<_> = (0..count).map(|_| src.uint7()).collect::<io::Result<_>>()?;
    let mut out = zeros(size)?;
    for (i, &packed) in packed.iter().enumerate() {
        let part = size / count + usize::from(size % count > i);
        let part_data = decode_nx16(src.cut(packed as usize)?, Some(part))?;
        if part_data.len() != part {
            return Err(bad());
        }
        for (to, from) in out.iter_mut().skip(i).step_by(count).zip(part_data) {
            *to = from;
        }
    }
    Ok(out)
}

fn expand_runs(literals: &[u8], runs: &[u8], most: usize) -> io::Result<Vec<u8>> {
    let mut runs = runs;
    let count = match runs.byte()? {
        0 => 256,
        n => usize::from(n),
    };
    // All bits of the symbols which are followed by a number.
    let mut repeated = [0; 256];
    for &symbol in runs.cut(count)? {
        repeated[usize::from(symbol)] = 0xff;
    }
    // Short runs are written as if they were this long, which is faster.
    const SHORT: usize = 16;
    let mut out = zeros(most + SHORT)?;
    let mut at = 0;
    for &symbol in literals {
        // No branch depends on the symbol, which would be mispredicted.
        let repeated = repeated[usize::from(symbol)];
        let more = runs.first().unwrap_or(&0x80) & repeated;
        let n = 1 + if more < 0x80 {
            runs = &runs[usize::from(repeated & 1)..];
            usize::from(more)
        } else {
            runs.uint7()? as usize
        };
        if n > most - at {
            return Err(bad());
        }
        match out[at..].first_chunk_mut() {
            Some(run) if n <= SHORT => *run = [symbol; SHORT],
            _ => out[at..at + n].fill(symbol),
        }
        at += n;
    }
    out.truncate(at);
    Ok(out)
}

/// Bits of a symbol in packed data.
fn width(symbols: usize) -> u32 {
    match symbols {
        0..=1 => 0,
        2 => 1,
        3..=4 => 2,
        _ => 4,
    }
}

fn unpack(data: &[u8], map: &[u8], size: usize) -> io::Result<Vec<u8>> {
    let bits = width(map.len());
    if bits == 0 {
        return Ok(vec![map[0]; size]);
    }
    let per_byte = 8 / bits as usize;
    if data.len() < size.div_ceil(per_byte) {
        return Err(bad());
    }
    let mut symbols = [0; 16];
    symbols[..map.len()].copy_from_slice(map);
    let mut groups = [[0u8; 8]; 256];
    for (byte, group) in groups.iter_mut().enumerate() {
        for (i, symbol) in group.iter_mut().take(per_byte).enumerate() {
            *symbol = symbols[byte >> (i as u32 * bits) & ((1 << bits) - 1)];
        }
    }
    let mut out = zeros(size)?;
    match per_byte {
        2 => unpack_groups::<2>(data, &groups, &mut out),
        4 => unpack_groups::<4>(data, &groups, &mut out),
        _ => unpack_groups::<8>(data, &groups, &mut out),
    }
    Ok(out)
}

fn unpack_groups<const N: usize>(data: &[u8], groups: &[[u8; 8]; 256], out: &mut [u8]) {
    let (whole, last) = out.as_chunks_mut::<N>();
    for (round, &byte) in whole.iter_mut().zip(data) {
        *round = std::array::from_fn(|i| groups[usize::from(byte)][i]);
    }
    if let Some(&byte) = data.get(whole.len()) {
        last.copy_from_slice(&groups[usize::from(byte)][..last.len()]);
    }
}

/// What it takes to encode a symbol without a division.
#[derive(Clone, Copy, Default)]
struct Encoder {
    limit: u32,
    inverse: u32,
    shift: u32,
    bias: u32,
    rest: u32,
}

impl Encoder {
    /// `unit` is the first state too high for a frequency of 1.
    fn new(start: u32, n: u32, bits: u32, unit: u32) -> Self {
        let limit = unit * n;
        let rest = (1 << bits) - n;
        if n < 2 {
            return Self {
                limit,
                inverse: u32::MAX,
                shift: 0,
                bias: start + (1 << bits) - 1,
                rest,
            };
        }
        let shift = 32 - (n - 1).leading_zeros();
        Self {
            limit,
            inverse: (1u64 << (shift + 31)).div_ceil(u64::from(n)) as u32,
            shift: shift - 1,
            bias: start,
            rest,
        }
    }

    fn table(frequencies: &Frequencies, bits: u32, unit: u32) -> [Self; 256] {
        let mut start = 0;
        frequencies.map(|n| {
            start += n;
            Self::new(start - n, n, bits, unit)
        })
    }

    fn table_nx16(frequencies: &Frequencies, bits: u32) -> [Self; 256] {
        Self::table(frequencies, bits, LOW_NX16 >> bits << 16)
    }

    fn table_4x8(frequencies: &Frequencies) -> [Self; 256] {
        Self::table(frequencies, BITS, LOW_4X8 >> BITS << 8)
    }

    #[inline(always)]
    fn push(&self, state: &mut u32, out: &mut Vec<u16>) {
        if *state >= self.limit {
            out.push(*state as u16);
            *state >>= 16;
        }
        self.advance(state);
    }

    #[inline(always)]
    fn push_4x8(&self, state: &mut u32, out: &mut Vec<u8>) {
        while *state >= self.limit {
            out.push(*state as u8);
            *state >>= 8;
        }
        self.advance(state);
    }

    #[inline(always)]
    fn advance(&self, state: &mut u32) {
        let quotient = ((u64::from(*state) * u64::from(self.inverse)) >> 32) as u32 >> self.shift;
        *state = *state + self.bias + quotient * self.rest;
    }
}

/// Ends a stream written backwards.
fn finish(states: &[u32], mut words: Vec<u16>, out: &mut Vec<u8>) {
    for &state in states.iter().rev() {
        words.extend([(state >> 16) as u16, state as u16]);
    }
    out.extend(words.iter().rev().flat_map(|word| word.to_le_bytes()));
}

/// Makes the sum of frequencies `1 << bits`, and none of them zero.
fn normalize(frequencies: &mut Frequencies, bits: u32) {
    let total: u64 = frequencies.iter().map(|&n| u64::from(n)).sum();
    let target = 1i64 << bits;
    let mut sum = 0;
    for n in frequencies.iter_mut().filter(|n| **n > 0) {
        *n = ((u64::from(*n) << bits) / total).max(1) as u32;
        sum += i64::from(*n);
    }
    while sum != target {
        let Some(largest) = frequencies.iter_mut().max() else {
            return;
        };
        // Taking all the excess from one symbol could leave it nothing.
        let change = (target - sum).max(-i64::from(*largest / 2));
        *largest = (i64::from(*largest) + change) as u32;
        sum += change;
    }
}

fn push_alphabet(out: &mut Vec<u8>, used: impl Fn(usize) -> bool) {
    push_alphabet_with(out, used, |_, _| {});
}

/// Writes the symbols that are used, each followed by its own data.
fn push_alphabet_with(
    out: &mut Vec<u8>,
    used: impl Fn(usize) -> bool,
    mut push: impl FnMut(&mut Vec<u8>, usize),
) {
    let mut run = 0;
    for symbol in (0..256).filter(|&s| used(s)) {
        if run > 0 {
            run -= 1;
        } else {
            out.push(symbol as u8);
            if symbol > 0 && used(symbol - 1) {
                run = (symbol + 1..256).take_while(|&s| used(s)).count();
                out.push(run as u8);
            }
        }
        push(out, symbol);
    }
    out.push(0);
}

fn encode_order_0<const N: usize>(data: &[u8], out: &mut Vec<u8>) {
    let mut frequencies = histogram(data);
    normalize(&mut frequencies, BITS);
    push_alphabet(out, |s| frequencies[s] > 0);
    for &n in frequencies.iter().filter(|n| **n > 0) {
        push_uint7(out, n);
    }
    let encoders = Encoder::table_nx16(&frequencies, BITS);
    let mut states = [LOW_NX16; N];
    let mut words = Vec::with_capacity(data.len() / 2 + 2 * N);
    for (i, &symbol) in data.iter().enumerate().rev() {
        encoders[usize::from(symbol)].push(&mut states[i % N], &mut words);
    }
    finish(&states, words, out);
}

/// Frequencies of each symbol after each other one.
type Pairs = Box<[Frequencies]>;

fn encode_order_1<const N: usize>(data: &[u8], mut pairs: Pairs, out: &mut Vec<u8>) {
    add_first_pairs::<N>(data, &mut pairs);
    let mut used = [false; 256];
    used[0] = true;
    data.iter().for_each(|&s| used[usize::from(s)] = true);
    let bits = order_1_bits(&pairs);
    let mut head = Vec::new();
    push_alphabet(&mut head, |s| used[s]);
    let mut encoders = vec![[Encoder::default(); 256]; 256];
    for context in (0..256).filter(|&c| used[c]) {
        let frequencies = &mut pairs[context];
        if frequencies.iter().any(|&n| n > 0) {
            normalize(frequencies, bits);
            encoders[context] = Encoder::table_nx16(frequencies, bits);
        }
        let mut zeros = 0u8;
        for symbol in (0..256).filter(|&s| used[s]) {
            let n = frequencies[symbol];
            if n > 0 {
                if zeros > 0 {
                    head.extend([0, zeros - 1]);
                    zeros = 0;
                }
                push_uint7(&mut head, n);
            } else if zeros == u8::MAX {
                head.extend([0, zeros - 1]);
                zeros = 1;
            } else {
                zeros += 1;
            }
        }
        if zeros > 0 {
            head.extend([0, zeros - 1]);
        }
    }
    let mut packed = Vec::new();
    if head.len() > 1000 {
        encode_order_0::<4>(&head, &mut packed);
    }
    let mark = (bits as u8) << 4;
    if packed.is_empty() || packed.len() + 6 > head.len() {
        out.push(mark);
        out.append(&mut head);
    } else {
        out.push(mark | 1);
        push_uint7(out, head.len() as u32);
        push_uint7(out, packed.len() as u32);
        out.append(&mut packed);
    }
    let mut states = [LOW_NX16; N];
    let mut words = Vec::with_capacity(data.len() / 2 + 2 * N);
    order_1_encode(data, &mut states, |state, context, symbol| {
        encoders[usize::from(context)][usize::from(symbol)].push(state, &mut words);
    });
    finish(&states, words, out);
}

/// The first symbol of each part has the context 0.
fn add_first_pairs<const N: usize>(data: &[u8], pairs: &mut Pairs) {
    let part = data.len() / N;
    for z in 1..N {
        pairs[0][usize::from(data[z * part])] += 1;
    }
}

/// Goes through the data in the reverse of the order of the decoder.
#[inline(always)]
fn order_1_encode<const N: usize>(
    data: &[u8],
    states: &mut [u32; N],
    mut push: impl FnMut(&mut u32, u8, u8),
) {
    let part = data.len() / N;
    for i in (part * N..data.len()).rev() {
        push(&mut states[N - 1], data[i - 1], data[i]);
    }
    for i in (0..part).rev() {
        for z in (0..N).rev() {
            let place = z * part + i;
            let context = if i == 0 { 0 } else { data[place - 1] };
            push(&mut states[z], context, data[place]);
        }
    }
}

fn push_frequencies_4x8(out: &mut Vec<u8>, frequencies: &Frequencies) {
    let used = |s: usize| frequencies[s] > 0;
    push_alphabet_with(out, used, |out, symbol| {
        let n = frequencies[symbol];
        if n < 0x80 {
            out.push(n as u8);
        } else {
            out.extend([0x80 | (n >> 8) as u8, n as u8]);
        }
    });
}

/// Encodes for CRAM 3.0, with the order that suits the data.
pub fn encode_4x8(data: &[u8]) -> Vec<u8> {
    let mut out = vec![0; 9];
    let mut bytes = Vec::with_capacity(data.len() / 2 + 16);
    let mut states = [LOW_4X8; 4];
    let mut frequencies = histogram(data);
    let mut pairs = pair_histogram(data);
    if order_1_pays(data, &frequencies, &pairs) {
        out[0] = 1;
        add_first_pairs::<4>(data, &mut pairs);
        let used: Vec<bool> = pairs.iter().map(|f| f.iter().any(|&n| n > 0)).collect();
        let mut encoders = vec![[Encoder::default(); 256]; 256];
        push_alphabet_with(
            &mut out,
            |context| used[context],
            |out, context| {
                normalize(&mut pairs[context], BITS);
                push_frequencies_4x8(out, &pairs[context]);
                encoders[context] = Encoder::table_4x8(&pairs[context]);
            },
        );
        order_1_encode(data, &mut states, |state, context, symbol| {
            encoders[usize::from(context)][usize::from(symbol)].push_4x8(state, &mut bytes);
        });
    } else {
        normalize(&mut frequencies, BITS);
        push_frequencies_4x8(&mut out, &frequencies);
        let encoders = Encoder::table_4x8(&frequencies);
        for (i, &symbol) in data.iter().enumerate().rev() {
            encoders[usize::from(symbol)].push_4x8(&mut states[i % 4], &mut bytes);
        }
    }
    out.extend(states.iter().flat_map(|state| state.to_le_bytes()));
    out.extend(bytes.iter().rev());
    let packed = (out.len() - 9) as u32;
    out[1..5].copy_from_slice(&packed.to_le_bytes());
    out[5..9].copy_from_slice(&(data.len() as u32).to_le_bytes());
    out
}

fn histogram(data: &[u8]) -> Frequencies {
    let mut counts = [0; 256];
    data.iter().for_each(|&s| counts[usize::from(s)] += 1);
    counts
}

fn pair_histogram(data: &[u8]) -> Pairs {
    let mut pairs = vec![[0; 256]; 256].into_boxed_slice();
    let mut context = 0;
    for &symbol in data {
        pairs[usize::from(context)][usize::from(symbol)] += 1;
        context = symbol;
    }
    pairs
}

/// Bits it takes to encode symbols with these frequencies.
fn entropy(frequencies: &Frequencies) -> f64 {
    let total = f64::from(frequencies.iter().sum::<u32>());
    let used = frequencies.iter().filter(|n| **n > 0);
    used.map(|&n| f64::from(n) * (total / f64::from(n)).log2())
        .sum()
}

/// 10 bits decode faster than 12, unless a rare symbol is too rare for them.
fn order_1_bits(pairs: &Pairs) -> u32 {
    let (mut exact, mut rounded) = (0.0, 0.0);
    for frequencies in pairs.iter() {
        let total = f64::from(frequencies.iter().sum::<u32>());
        exact += entropy(frequencies);
        for &n in frequencies.iter().filter(|n| **n > 0) {
            let share = (f64::from(n) / total).max(1.0 / 1024.0);
            rounded += f64::from(n) * -share.log2() + if share * 1024.0 < 1.5 { 8.0 } else { 0.0 };
        }
    }
    if rounded > exact * 1.02 {
        12
    } else {
        10
    }
}

/// Whether order 1 gives less than order 0. Its tables take room too.
fn order_1_pays(data: &[u8], counts: &Frequencies, pairs: &Pairs) -> bool {
    let bits: f64 = pairs.iter().map(entropy).sum();
    let used = pairs.iter().filter(|f| f.iter().any(|&n| n > 0)).count();
    let table = pairs.iter().flatten().filter(|n| **n > 0).count() + used;
    data.len() >= 32 && bits + 10.0 * (table as f64) < entropy(counts)
}

/// Encodes with the options that suit the data. The size is written.
pub fn encode_nx16(data: &[u8]) -> Vec<u8> {
    let mut out = vec![0];
    push_uint7(&mut out, data.len() as u32);
    let mut flags = 0;
    let counts = histogram(data);
    let map: Vec<u8> = (0..=255).filter(|&s| counts[usize::from(s)] > 0).collect();
    let packed;
    let mut rest = data;
    if (1..=16).contains(&map.len()) && data.len() > 16 {
        flags |= PACK;
        out.push(map.len() as u8);
        out.extend_from_slice(&map);
        packed = pack(data, &map);
        push_uint7(&mut out, packed.len() as u32);
        rest = &packed;
    }
    if rest.len() < 32 {
        flags |= CAT;
        out.extend_from_slice(rest);
        out[0] = flags;
        return out;
    }
    let pairs = pair_histogram(rest);
    let order_1 = order_1_pays(rest, &histogram(rest), &pairs);
    let many = rest.len() >= MANY;
    let mark = out.len();
    match (order_1, many) {
        (false, false) => encode_order_0::<4>(rest, &mut out),
        (false, true) => encode_order_0::<32>(rest, &mut out),
        (true, false) => encode_order_1::<4>(rest, pairs, &mut out),
        (true, true) => encode_order_1::<32>(rest, pairs, &mut out),
    }
    if out.len() - mark < rest.len() {
        flags |= if many { X32 } else { 0 } | if order_1 { ORDER_1 } else { 0 };
    } else {
        flags |= CAT;
        out.truncate(mark);
        out.extend_from_slice(rest);
    }
    out[0] = flags;
    out
}

/// Encodes apart the bytes of each rank in groups of `count`, such as integers.
pub fn encode_stripes(data: &[u8], count: usize) -> Vec<u8> {
    let parts: Vec<_> = (0..count)
        .map(|i| {
            let part: Vec<u8> = data.iter().skip(i).step_by(count).copied().collect();
            encode_nx16(&part)
        })
        .collect();
    let mut out = vec![STRIPE];
    push_uint7(&mut out, data.len() as u32);
    out.push(count as u8);
    parts
        .iter()
        .for_each(|part| push_uint7(&mut out, part.len() as u32));
    out.extend(parts.into_iter().flatten());
    out
}

fn pack(data: &[u8], map: &[u8]) -> Vec<u8> {
    let bits = width(map.len());
    if bits == 0 {
        return Vec::new();
    }
    let mut codes = [0u8; 256];
    for (code, &symbol) in (0..).zip(map) {
        codes[usize::from(symbol)] = code;
    }
    let group = |bytes: &[u8]| {
        let codes = bytes.iter().map(|&s| codes[usize::from(s)]);
        codes.rev().fold(0, |byte, code| byte << bits | code)
    };
    data.chunks(8 / bits as usize).map(group).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn noise(size: usize, symbols: u32, skew: u32) -> Vec<u8> {
        let mut seed = 1u32;
        let mut last = 0;
        let mut next = || {
            seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            seed >> 16
        };
        (0..size)
            .map(|_| {
                if next() % skew == 0 {
                    last = (next() % symbols) as u8;
                }
                last
            })
            .collect()
    }

    #[test]
    fn nx16_survives_a_round_trip() -> io::Result<()> {
        for size in [0, 1, 15, 31, 32, 33, 257, 5_003, 60_007] {
            for symbols in [1, 2, 3, 9, 40, 256] {
                for skew in [1, 2, 60] {
                    let data = noise(size, symbols, skew);
                    let packed = encode_nx16(&data);
                    let what = format!("{size} bytes, {symbols} symbols, {skew}");
                    assert!(packed.len() <= size + 24, "{what}: {}", packed.len());
                    assert!(decode_nx16(&packed, None)? == data, "{what}");
                    assert!(decode_nx16(&packed, Some(size))? == data, "{what}");
                    let old = encode_4x8(&data);
                    assert!(size == 0 || decode_4x8(&old, size)? == data, "{what}");
                    let striped = encode_stripes(&data, 4);
                    assert!(decode_nx16(&striped, Some(size))? == data, "{what}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn damaged_streams_do_not_panic() {
        let data = noise(3_000, 40, 2);
        let packed = encode_nx16(&data);
        for i in 0..packed.len().min(400) {
            for bit in 0..8 {
                let mut damaged = packed.clone();
                damaged[i] ^= 1 << bit;
                let _ = decode_nx16(&damaged, Some(data.len()));
                let _ = decode_4x8(&damaged, data.len());
                let _ = decode_nx16(&packed[..i], Some(data.len()));
            }
        }
    }
}

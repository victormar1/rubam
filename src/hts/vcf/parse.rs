//! Reading of a VCF line into a record (`vcf_parse`).

use super::{
    find_byte,
    header::{Header, Order},
    number::{read_float, read_int, read_uint, strtod},
    record::{Counts, Refused, FLT, INF, STR},
    text,
    typed::{self, FLOAT, FLOAT_MISSING, FLOAT_VECTOR_END, MIN_INT32, MISSING, NULL, VECTOR_END},
    Record, ERR_CHAR, ERR_CTG_INVALID, ERR_CTG_UNDEF, ERR_LIMITS, ERR_NCOLS, ERR_TAG_INVALID,
    ERR_TAG_UNDEF, FORMAT, HT_FLAG, HT_INT, HT_REAL, HT_STR, INFO, V4_4,
};
use crate::hts::log::{error, warning};
use std::sync::atomic::{AtomicBool, Ordering};

/// Largest count of FORMAT fields, INFO fields and alleles in BCF.
const MAX_FORMATS: usize = 255;
const MAX_COUNT: usize = 65_535;

/// Whether a message that is given only once was still to be given.
fn first_time(warned: &AtomicBool) -> bool {
    !warned.swap(true, Ordering::Relaxed)
}

static EXTREME_INFO: AtomicBool = AtomicBool::new(false);
static EXTREME_FORMAT: AtomicBool = AtomicBool::new(false);
static NEGATIVE_LENGTH: AtomicBool = AtomicBool::new(false);
static DUPLICATE: AtomicBool = AtomicBool::new(false);
static EXCESSIVE: AtomicBool = AtomicBool::new(false);

#[derive(Default)]
struct Column {
    id: i32,
    kind: u32,
    is_genotype: bool,
    /// Largest count of values, of alleles, and of characters in a sample.
    values: usize,
    alleles: usize,
    chars: usize,
    /// Values per sample, 0 bytes excluded.
    width: usize,
    ignored: bool,
    ints: Vec<i32>,
    bytes: Vec<u8>,
}

/// Memory kept from one line to the next.
#[derive(Default)]
pub struct Scratch {
    columns: Vec<Column>,
    ints: Vec<i32>,
    bits: Vec<u32>,
    info: Order,
    formats: Order,
}

/// Columns of a line. A NUL ends the line, as for C.
struct Columns<'a> {
    line: &'a [u8],
    end: usize,
    at: Option<usize>,
}

impl<'a> Columns<'a> {
    fn next(&mut self) -> Result<&'a [u8], Refused> {
        let start = self.at.ok_or(Refused)?;
        let rest = &self.line[start..self.end];
        let tab = find_byte(rest, b'\t');
        self.at = tab.map(|i| start + i + 1);
        Ok(&rest[..tab.unwrap_or(rest.len())])
    }
}

/// Fields of an INFO column, `name` or `name=value`.
struct Fields<'a>(Option<&'a [u8]>);

impl<'a> Iterator for Fields<'a> {
    type Item = (&'a [u8], Option<&'a [u8]>);

    fn next(&mut self) -> Option<Self::Item> {
        let rest = self.0?;
        let stop = rest.iter().position(|c| matches!(c, b'=' | b';'));
        let stop = stop.unwrap_or(rest.len());
        let (value, end) = if rest.get(stop) == Some(&b'=') {
            let value = &rest[stop + 1..];
            let n = find_byte(value, b';').unwrap_or(value.len());
            (Some(&value[..n]), stop + 1 + n)
        } else {
            (None, stop)
        };
        self.0 = rest.get(end + 1..);
        Some((&rest[..stop], value))
    }
}

/// Bytes of a line, 0 beyond its end.
fn at(line: &[u8], i: usize) -> u8 {
    line.get(i).copied().unwrap_or(0)
}

/// Line of the header for a name that it does not declare.
fn declare(header: &mut Header, prefix: &[u8], name: &[u8], suffix: &[u8]) -> bool {
    let line = [prefix, name, suffix].concat();
    header.append(&line).is_ok()
}

/// Declares an unknown field, with a message.
fn declare_tag(
    header: &mut Header,
    record: &mut Record,
    column: &str,
    name: &[u8],
) -> Result<i32, Refused> {
    let context = match column {
        "FILTER" => "vcf_parse_filter",
        "INFO" => "vcf_parse_info",
        _ => "vcf_parse_format_dict2",
    };
    let place = record.place(header);
    let is_filter = column == "FILTER";
    let guess = if is_filter {
        ""
    } else {
        ", assuming Type=String"
    };
    let tag = text(name);
    warning!(
        context,
        "{column} '{tag}' at {place} is not defined in the header{guess}"
    );
    if record.errors & (ERR_TAG_UNDEF | ERR_CTG_UNDEF) == 0 {
        warning!(
            context,
            "Missing headers may cause later processing to fail"
        );
    }
    let prefix = format!("##{column}=<ID=");
    let suffix: &[u8] = if is_filter {
        b",Description=\"Dummy\">"
    } else {
        b",Number=1,Type=String,Description=\"Dummy\">"
    };
    let done = declare(header, prefix.as_bytes(), name, suffix);
    record.errors |= ERR_TAG_UNDEF;
    match header.ids.find(name) {
        Some(entry) if done => Ok(entry.id as i32),
        _ => {
            error!(
                context,
                "Could not add dummy header for {column} '{tag}' at {place}"
            );
            record.errors |= ERR_TAG_INVALID;
            Err(Refused)
        }
    }
}

/// Reads a line. The names that it uses and the header lacks are declared.
/// `parts` limits what is read; 0 stands for everything. A line that is
/// refused gives the error mask of its record, which may be 0.
pub fn parse(
    line: &[u8],
    header: &mut Header,
    parts: u8,
    scratch: &mut Scratch,
) -> Result<Record, u32> {
    let counts = Counts {
        alleles: 0,
        info: 0,
        formats: 0,
    };
    let shared = Vec::with_capacity(line.len().min(4096));
    let mut record = Record::from_blocks(shared, Vec::new(), &counts);
    record.qual = f32::from_bits(FLOAT_MISSING);
    match parse_columns(line, header, parts, &mut record, scratch) {
        Ok(()) => Ok(record),
        Err(Refused) => Err(record.errors),
    }
}

fn parse_columns(
    line: &[u8],
    header: &mut Header,
    parts: u8,
    record: &mut Record,
    scratch: &mut Scratch,
) -> Result<(), Refused> {
    let context = "vcf_parse";
    let mut columns = Columns {
        line,
        end: find_byte(line, 0).unwrap_or(line.len()),
        at: Some(0),
    };
    let contig = columns.next()?;
    record.rid = match header.contigs.id(contig) {
        -1 => {
            warning!(
                context,
                "Contig '{}' is not defined in the header. (Quick workaround: index the file with tabix.)",
                text(contig)
            );
            warning!(
                context,
                "Missing headers may cause later processing to fail"
            );
            record.errors = ERR_CTG_UNDEF;
            declare(header, b"##contig=<ID=", contig, b">");
            header.contigs.id(contig)
        }
        id => id,
    };
    if record.rid < 0 {
        error!(
            context,
            "Could not add dummy header for contig '{}'",
            text(contig)
        );
        record.errors |= ERR_CTG_INVALID;
        return Err(Refused);
    }

    let pos = columns.next()?;
    let (value, used, overflow) = read_uint(pos, 62);
    if overflow {
        error!(context, "Position value '{}' is too large", text(pos));
        return Err(Refused);
    }
    if used < pos.len() {
        error!(context, "Could not parse the position '{}'", text(pos));
        return Err(Refused);
    }
    record.pos = value as i64 - 1;
    record.far = record.pos >= i64::from(i32::MAX);

    let id = columns.next()?;
    let reference = columns.next()?;
    let alts = columns.next()?;
    {
        let shared = record.shared_mut();
        typed::put_chars(shared, if id == b"." { b"" } else { id });
        typed::put_chars(shared, reference);
    }
    record.rlen = reference.len() as i64;
    let mut n_allele = 1;
    if alts != b"." {
        for alt in alts.split(|c| *c == b',') {
            if n_allele == MAX_COUNT {
                error!(context, "Too many ALT alleles at {}", record.place(header));
                record.errors |= ERR_LIMITS;
                return Err(Refused);
            }
            typed::put_chars(record.shared_mut(), alt);
            n_allele += 1;
        }
    }
    record.set_counts(n_allele, 0, 0);

    let qual = columns.next()?;
    if qual != b"." {
        record.qual = strtod(qual).0 as f32;
    }

    let wants = |part: u8| parts == 0 || parts >= part;
    if wants(STR + 1) {
        let filters = columns.next()?;
        if filters == b"." {
            typed::put_size(record.shared_mut(), 0, NULL);
        } else {
            parse_filters(filters, header, record, scratch)?;
        }
    }
    if wants(FLT + STR + 1) {
        let info = columns.next()?;
        let mut n_info = 0;
        if info != b"." {
            n_info = parse_info(info, header, record, scratch)?;
        }
        record.set_counts(n_allele, n_info, 0);
        if wants(INF + FLT + STR + 1) {
            if let Ok(format) = columns.next() {
                let samples = columns.at.map(|at| &line[at..]);
                let n_format = parse_formats(format, samples, header, record, scratch)?;
                record.set_counts(n_allele, n_info, n_format);
            }
        }
    }
    record.rlen = record.reference_length(header);
    Ok(())
}

fn parse_filters(
    filters: &[u8],
    header: &mut Header,
    record: &mut Record,
    scratch: &mut Scratch,
) -> Result<(), Refused> {
    let filters = filters.strip_suffix(b";").unwrap_or(filters);
    scratch.ints.clear();
    for name in filters.split(|c| *c == b';') {
        let id = match header.ids.id(name) {
            -1 => declare_tag(header, record, "FILTER", name)?,
            id => id,
        };
        scratch.ints.push(id);
    }
    typed::put_ints(record.shared_mut(), &scratch.ints, scratch.ints.len());
    Ok(())
}

fn parse_info(
    info: &[u8],
    header: &mut Header,
    record: &mut Record,
    scratch: &mut Scratch,
) -> Result<usize, Refused> {
    let context = "vcf_parse_info";
    let info = info.strip_suffix(b";").unwrap_or(info);
    let mut n_info = 0;
    scratch.info.restart();
    for (name, value) in Fields(Some(info)) {
        if n_info == MAX_COUNT {
            error!(context, "Too many INFO entries at {}", record.place(header));
            record.errors |= ERR_LIMITS;
            return Err(Refused);
        }
        if name.is_empty() {
            continue;
        }
        let mut known = |header: &Header| {
            let entry = scratch.info.find(&header.ids, name)?;
            let entry = Some(entry).filter(|e| e.has(INFO))?;
            Some((entry.id as i32, entry.value_type(INFO)))
        };
        let (id, kind) = match known(header) {
            Some(found) => found,
            None => {
                let id = declare_tag(header, record, "INFO", name)?;
                known(header).unwrap_or((id, HT_STR))
            }
        };
        n_info += 1;
        typed::put_int(record.shared_mut(), id);
        let Some(value) = value else {
            typed::put_size(record.shared_mut(), 0, NULL);
            continue;
        };
        match kind {
            // The value of a flag is kept, as a string.
            HT_FLAG | HT_STR => typed::put_chars(record.shared_mut(), value),
            HT_INT => {
                scratch.ints.clear();
                for item in value.split(|c| *c == b',') {
                    let (mut x, used, overflow) = read_int(item);
                    let extreme = !(i64::from(MIN_INT32)..=i64::from(i32::MAX)).contains(&x);
                    if used == 0 || overflow || extreme {
                        if used > 0 && first_time(&EXTREME_INFO) {
                            warning!(
                                context,
                                "Extreme INFO/{} value encountered and set to missing at {}",
                                text(name),
                                record.place(header)
                            );
                        }
                        x = i64::from(MISSING);
                    }
                    scratch.ints.push(x as i32);
                }
                typed::put_ints(record.shared_mut(), &scratch.ints, scratch.ints.len());
                if let [end] = scratch.ints[..] {
                    if name == b"END"
                        && end != MISSING
                        && i64::from(end) <= record.pos
                        && first_time(&NEGATIVE_LENGTH)
                    {
                        warning!(
                            context,
                            "INFO/END={end} is smaller than POS at {}",
                            record.place(header)
                        );
                    }
                }
            }
            HT_REAL => {
                scratch.bits.clear();
                for item in value.split(|c| *c == b',') {
                    scratch.bits.push(match read_float(item) {
                        (_, 0) => FLOAT_MISSING,
                        (x, _) => (x as f32).to_bits(),
                    });
                }
                typed::put_floats(record.shared_mut(), &scratch.bits);
            }
            _ => {}
        }
    }
    Ok(n_info)
}

/// Reads the FORMAT column and those of the samples, which are turned from
/// rows into columns of values.
fn parse_formats(
    format: &[u8],
    samples: Option<&[u8]>,
    header: &mut Header,
    record: &mut Record,
    scratch: &mut Scratch,
) -> Result<usize, Refused> {
    if header.samples().is_empty() {
        return Ok(0);
    }
    let Some(samples) = samples else {
        error!(
            "vcf_parse_format_empty1",
            "FORMAT column with no sample columns starting at {}",
            record.place(header)
        );
        record.errors |= ERR_NCOLS;
        return Ok(0);
    };
    if format == b"." {
        record.n_sample = header.samples().len();
        return Ok(0);
    }

    let mut n = 0;
    scratch.formats.restart();
    for name in format.split(|c| *c == b':') {
        let context = "vcf_parse_format_dict2";
        if n >= MAX_FORMATS {
            record.errors |= ERR_LIMITS;
            error!(
                context,
                "FORMAT column at {} lists more identifiers than htslib can handle",
                record.place(header)
            );
            return Err(Refused);
        }
        let mut known = |header: &Header| {
            let entry = scratch.formats.find(&header.ids, name)?;
            Some((entry.id as i32, entry.value_type(FORMAT))).filter(|_| entry.has(FORMAT))
        };
        let mut found = known(header);
        if found.is_none() {
            if name == b"." {
                error!(
                    context,
                    "Invalid FORMAT tag name '.' at {}",
                    record.place(header)
                );
                record.errors |= ERR_TAG_INVALID;
                return Err(Refused);
            }
            declare_tag(header, record, "FORMAT", name)?;
            found = known(header);
        }
        let (id, kind) = found.ok_or(Refused)?;
        if scratch.columns.len() == n {
            scratch.columns.push(Column::default());
        }
        let column = &mut scratch.columns[n];
        (column.id, column.kind) = (id, kind);
        column.is_genotype = name == b"GT";
        (column.values, column.alleles, column.chars) = (0, 0, 0);
        column.ignored = false;
        n += 1;
    }
    let columns = &mut scratch.columns[..n];
    measure(samples, header, record, columns)?;
    allocate(header, record, columns)?;
    fill(samples, header, record, columns)?;

    let n_sample = record.n_sample;
    let mut kept = 0;
    let block = record.samples_mut();
    for column in columns.iter().filter(|c| !c.ignored) {
        kept += 1;
        if n_sample == 0 {
            continue;
        }
        typed::put_int(block, column.id);
        match column.kind {
            HT_STR if !column.is_genotype => {
                typed::put_size(block, column.width, typed::CHAR);
                block.extend_from_slice(&column.bytes);
            }
            HT_REAL if !column.is_genotype => {
                typed::put_size(block, column.width, FLOAT);
                typed::put_raw_ints(block, &column.ints, typed::INT32);
            }
            _ => typed::put_ints(block, &column.ints, column.width),
        }
    }
    let wanted = header.samples().len();
    if n_sample != wanted {
        error!(
            "vcf_parse_format_check7",
            "Number of columns at {} does not match the number of samples ({n_sample} vs {wanted})",
            record.place(header)
        );
        record.errors |= ERR_NCOLS;
        return Err(Refused);
    }
    Ok(kept)
}

/// Finds the size that each field needs, and counts the samples.
fn measure(
    samples: &[u8],
    header: &Header,
    record: &mut Record,
    columns: &mut [Column],
) -> Result<(), Refused> {
    let mut r = 0;
    let mut n_file = 0;
    record.n_sample = 0;
    while r < samples.len() {
        if let Some(keep) = &header.keep {
            n_file += 1;
            if !keep.get(n_file - 1).copied().unwrap_or(false) {
                while r < samples.len() && samples[r] != b'\t' {
                    r += 1;
                }
                r += 1;
                continue;
            }
        }
        let mut j = 0;
        let (mut start, mut values, mut alleles) = (r, 1, 1);
        loop {
            let c = at(samples, r);
            match c {
                b'0'..=b'9' | b'.' => {}
                b',' => values += 1,
                b'|' | b'/' => alleles += 1,
                b':' | b'\t' | 0 => {
                    let column = &mut columns[j];
                    column.values = column.values.max(values);
                    column.chars = column.chars.max(r - start);
                    column.alleles = column.alleles.max(alleles);
                    if c != b':' {
                        break;
                    }
                    (values, alleles) = (1, 1);
                    j += 1;
                    // The separator counts in the length of the next field.
                    start = r;
                    if j >= columns.len() {
                        error!(
                            "vcf_parse_format_max3",
                            "Incorrect number of FORMAT fields at {}",
                            record.place(header)
                        );
                        record.errors |= ERR_NCOLS;
                        return Err(Refused);
                    }
                }
                _ => {}
            }
            r += 1;
        }
        record.n_sample += 1;
        if record.n_sample == header.samples().len() {
            break;
        }
        r += 1;
    }
    Ok(())
}

fn allocate(header: &Header, record: &mut Record, columns: &mut [Column]) -> Result<(), Refused> {
    let context = "vcf_parse_format_alloc4";
    let n_sample = record.n_sample;
    let mut total = 0u64;
    for i in 0..columns.len() {
        let (before, rest) = columns.split_at_mut(i);
        let column = &mut rest[0];
        let bytes = match column.kind {
            HT_STR if column.is_genotype => column.alleles * 4,
            HT_STR => column.chars,
            HT_REAL | HT_INT => column.values.max(1) * 4,
            kind => {
                error!(
                    context,
                    "The format type {kind} at {} is currently not supported",
                    record.place(header)
                );
                record.errors |= ERR_TAG_INVALID;
                return Err(Refused);
            }
        };
        total = total.next_multiple_of(8);
        let size = n_sample as u64 * bytes as u64;
        if total + size > i32::MAX as u64 {
            if first_time(&EXCESSIVE) {
                warning!(
                    context,
                    "Excessive memory required by FORMAT fields at {}",
                    record.place(header)
                );
            }
            record.errors |= ERR_LIMITS;
            column.ignored = true;
            continue;
        }
        total += size;
        if before.iter().any(|c| !c.ignored && c.id == column.id) {
            if first_time(&DUPLICATE) {
                let name = header.ids.get(column.id).map_or(&b""[..], |e| &e.name);
                warning!(
                    context,
                    "Duplicate FORMAT tag {} at {}",
                    text(name),
                    record.place(header)
                );
            }
            record.errors |= ERR_TAG_INVALID;
            column.ignored = true;
            continue;
        }
        // Vectors are filled with what stands for a field that is not written.
        column.ints.clear();
        column.bytes.clear();
        match column.kind {
            HT_STR if !column.is_genotype => {
                column.width = bytes;
                column.bytes.resize(size as usize, 0);
            }
            HT_REAL => {
                column.width = bytes / 4;
                column
                    .ints
                    .resize(size as usize / 4, FLOAT_VECTOR_END as i32);
            }
            _ => {
                column.width = bytes / 4;
                column.ints.resize(size as usize / 4, VECTOR_END);
            }
        }
    }
    Ok(())
}

fn fill(
    samples: &[u8],
    header: &Header,
    record: &mut Record,
    columns: &mut [Column],
) -> Result<(), Refused> {
    let context = "vcf_parse_format_fill5";
    let explicit = header.version() >= V4_4;
    let mut t = 0;
    let mut n_file = 0;
    let mut m = 0;
    while t < samples.len() {
        if let Some(keep) = &header.keep {
            n_file += 1;
            if !keep.get(n_file - 1).copied().unwrap_or(false) {
                while t < samples.len() && samples[t] != b'\t' {
                    t += 1;
                }
                t += 1;
                continue;
            }
        }
        if m == record.n_sample {
            break;
        }
        let mut j = 0;
        while t < samples.len() {
            let Some(column) = columns.get_mut(j) else {
                break;
            };
            j += 1;
            let start = column.width * m;
            let end = start + column.width;
            let extreme = |record: &Record, column: &Column, action: &str| {
                if first_time(&EXTREME_FORMAT) {
                    let name = header.ids.get(column.id).map_or(&b""[..], |e| &e.name);
                    warning!(
                        context,
                        "Extreme FORMAT/{} value encountered{action} at {}",
                        text(name),
                        record.place(header)
                    );
                }
            };
            if column.ignored {
                while !matches!(at(samples, t), b':' | b'\t' | 0) {
                    t += 1;
                }
            } else if column.is_genotype && column.kind == HT_STR {
                let out = &mut column.ints[start..end];
                if let Some(n) = parse_diploid(&samples[t..], out) {
                    t += n;
                } else {
                    t += parse_genotype(&samples[t..], out, explicit).map_err(|problem| {
                        error!(
                            context,
                            "Couldn't read GT data: {problem} at {}",
                            record.place(header)
                        );
                        Refused
                    })?;
                }
            } else if column.kind == HT_STR {
                let rest = &samples[t..];
                let n = rest.iter().position(|c| matches!(c, b':' | b'\t' | 0));
                let n = n.unwrap_or(rest.len());
                column.bytes[start..start + n].copy_from_slice(&rest[..n]);
                t += n;
            } else if column.kind == HT_INT {
                let mut l = start;
                loop {
                    if let Some((x, n)) = samples.get(t..).and_then(short_int) {
                        column.ints[l] = x;
                        t += n;
                    } else if at(samples, t) == b'.' {
                        column.ints[l] = MISSING;
                        t += 1;
                    } else {
                        let (mut x, used, overflow) = read_int(&samples[t.min(samples.len())..]);
                        let range = i64::from(MIN_INT32)..=i64::from(i32::MAX);
                        if used == 0 || overflow || !range.contains(&x) {
                            extreme(record, column, " and set to missing");
                            x = i64::from(MISSING);
                        }
                        column.ints[l] = x as i32;
                        t += used;
                    }
                    l += 1;
                    if at(samples, t) != b',' {
                        break;
                    }
                    t += 1;
                }
            } else {
                let mut l = start;
                loop {
                    if at(samples, t) == b'.' && !at(samples, t + 1).is_ascii_digit() {
                        column.ints[l] = FLOAT_MISSING as i32;
                        t += 1;
                    } else {
                        // A tab is not a space to skip: it ends the sample.
                        let rest = &samples[t.min(samples.len())..];
                        let stop = rest.iter().position(|c| matches!(c, b'\t' | b':' | b','));
                        let (x, used) = read_float(&rest[..stop.unwrap_or(rest.len())]);
                        if used == 0 {
                            extreme(record, column, "");
                        }
                        column.ints[l] = (x as f32).to_bits() as i32;
                        t += used;
                    }
                    l += 1;
                    if at(samples, t) != b',' {
                        break;
                    }
                    t += 1;
                }
            }
            match at(samples, t) {
                b'\t' | 0 => break,
                b':' => t += 1,
                c => {
                    let name = header.ids.get(columns[j - 1].id);
                    let name = name.map_or(&b""[..], |e| &e.name);
                    error!(
                        context,
                        "Invalid character {} in '{}' FORMAT field at {}",
                        super::quoted(&[c], '\''),
                        text(name),
                        record.place(header)
                    );
                    record.errors |= ERR_CHAR;
                    return Err(Refused);
                }
            }
        }
        // Fields left out at the end of the sample.
        for column in columns.iter_mut().skip(j).filter(|c| !c.ignored) {
            let start = column.width * m;
            if column.width == 0 {
                continue;
            }
            match column.kind {
                HT_STR if !column.is_genotype => column.bytes[start] = b'.',
                HT_REAL => column.ints[start] = FLOAT_MISSING as i32,
                _ => column.ints[start] = MISSING,
            }
        }
        m += 1;
        t += 1;
    }
    Ok(())
}

/// The usual numbers: up to nine digits, then a separator.
fn short_int(s: &[u8]) -> Option<(i32, usize)> {
    let mut n = 0;
    for (i, c) in s.iter().take(10).enumerate() {
        match c {
            b'0'..=b'9' if i < 9 => n = n * 10 + i32::from(c - b'0'),
            b',' | b':' | b'\t' if i > 0 => return Some((n, i)),
            _ => return None,
        }
    }
    None
}

/// The usual genotypes: two alleles of one character, then a separator.
fn parse_diploid(s: &[u8], out: &mut [i32]) -> Option<usize> {
    let (&[a, separator, b, b':' | b'\t'], [first, second, ..]) = (s.first_chunk()?, out) else {
        return None;
    };
    let value = |c: u8| match c {
        b'0'..=b'9' => Some(i32::from(c - b'0' + 1) << 1),
        b'.' => Some(0),
        _ => None,
    };
    let phase = match separator {
        b'|' => 1,
        b'/' => 0,
        _ => return None,
    };
    (*first, *second) = (value(a)? | phase, value(b)? | phase);
    Some(3)
}

/// Reads `[/|]a[/|b]..` and returns its length. Alleles are stored as
/// `(index + 1) << 1 | phase`, 0 being a missing one.
fn parse_genotype(s: &[u8], out: &mut [i32], explicit: bool) -> Result<usize, &'static str> {
    let mut t = 0;
    let (mut phase, mut prefixed) = (0, false);
    if explicit && matches!(at(s, 0), b'|' | b'/') {
        phase = u32::from(s[0] == b'|');
        prefixed = true;
        t = 1;
    }
    let (mut largest, mut unreadable, mut unphased) = (0, false, false);
    let mut l = 0;
    loop {
        let c = at(s, t);
        let value = if c == b'.' {
            t += 1;
            phase
        } else {
            let start = t;
            let mut n = 0u32;
            t += usize::from(c == b'+');
            while at(s, t).is_ascii_digit() {
                // Wraps, like the 32 bits it is kept in.
                n = n.wrapping_mul(10).wrapping_add(u32::from(at(s, t) - b'0'));
                t += 1;
            }
            unreadable |= t == start;
            largest = largest.max(n);
            n.wrapping_add(1) << 1 | phase
        };
        if let Some(slot) = out.get_mut(l) {
            *slot = value as i32;
        }
        l += 1;
        unphased |= l != 1 && phase == 0;
        let separator = at(s, t);
        phase = u32::from(separator == b'|');
        if !matches!(separator, b'|' | b'/') {
            break;
        }
        t += 1;
    }
    if !prefixed {
        // The first allele is phased if the others are; alone, if it is known.
        let phased = if l == 1 { out[0] != 0 } else { !unphased };
        out[0] |= i32::from(phased);
    }
    if largest > (i32::MAX as u32 >> 1) - 1 {
        return Err("value too large");
    }
    if unreadable {
        return Err("value not a number or '.'");
    }
    Ok(t)
}

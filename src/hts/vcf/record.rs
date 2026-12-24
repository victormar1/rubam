//! A record: BCF blocks, decoded on demand and encoded again once modified.

use super::{
    describe_errors,
    header::Header,
    number::{write_float, write_int},
    text,
    typed::{
        self, Cursor, CHAR, FLOAT, FLOAT_MISSING, INT16, INT32, INT8, MISSING, NULL, VECTOR_END,
    },
    ERR_TAG_INVALID, FILTER, FORMAT, INFO,
};
use crate::hts::{
    log::{error, warning},
    tbx::length_on_reference,
};
use std::sync::atomic::{AtomicBool, Ordering};

/// Parts of a record (`BCF_UN_*`).
pub const STR: u8 = 1;
pub const FLT: u8 = 2;
pub const INF: u8 = 4;
pub const FMT: u8 = 8;
pub const SHARED: u8 = STR | FLT | INF;
pub const ALL: u8 = SHARED | FMT;

const DIRTY_ID: u8 = 1;
const DIRTY_ALLELES: u8 = 2;
const DIRTY_FILTER: u8 = 4;
const DIRTY_INFO: u8 = 8;

/// Where the bytes of a field are: in the block of the record, or on their own
/// once they have outgrown it. They start with the number of the field.
#[derive(Clone, Debug, Default)]
struct Place {
    at: usize,
    /// Size of the number, length and type that precede the values.
    offset: usize,
    size: usize,
    own: Vec<u8>,
}

impl Place {
    fn whole<'a>(&'a self, block: &'a [u8]) -> &'a [u8] {
        let block = if self.own.is_empty() {
            block
        } else {
            &self.own
        };
        block
            .get(self.at..self.at + self.offset + self.size)
            .unwrap_or_default()
    }

    fn values<'a>(&'a self, block: &'a [u8]) -> &'a [u8] {
        self.whole(block).get(self.offset..).unwrap_or_default()
    }

    fn whole_mut<'a>(&'a mut self, block: &'a mut [u8]) -> &'a mut [u8] {
        let block = if self.own.is_empty() {
            block
        } else {
            &mut self.own
        };
        block
            .get_mut(self.at..self.at + self.offset + self.size)
            .unwrap_or_default()
    }
}

#[derive(Clone, Debug)]
pub struct Info {
    pub key: i32,
    pub kind: u8,
    pub len: usize,
    /// The value when it is alone, as it is stored.
    pub int: i64,
    pub bits: u32,
    /// False once removed, until the record is encoded.
    pub present: bool,
    place: Place,
}

impl Info {
    fn read(block: &[u8], at: usize) -> Option<(Self, usize)> {
        let mut c = Cursor::new(block, at);
        let key = c.int()?;
        let (len, kind) = c.size()?;
        let offset = c.at - at;
        let values = c.take(len.checked_shl(typed::shift(kind))?)?;
        let mut out = Self {
            key,
            kind,
            len,
            int: 0,
            bits: 0,
            present: true,
            place: Place {
                at,
                offset,
                size: values.len(),
                own: Vec::new(),
            },
        };
        out.read_scalar(values);
        Some((out, c.at))
    }

    fn read_scalar(&mut self, values: &[u8]) {
        (self.int, self.bits) = (0, 0);
        if self.len != 1 {
            return;
        }
        match self.kind {
            CHAR => self.int = values.first().map_or(0, |c| i64::from(*c as i8)),
            FLOAT => self.bits = typed::bits_at(values),
            kind => {
                let value = Cursor::new(values, 0).raw_int(kind);
                self.int = value.map_or(0, i64::from);
            }
        }
    }

    fn missing(&self) -> bool {
        match self.kind {
            INT8 => self.int == i64::from(i8::MIN),
            INT16 => self.int == i64::from(i16::MIN),
            INT32 => self.int == i64::from(i32::MIN),
            _ => false,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Format {
    pub id: i32,
    /// Values per sample, their type, and bytes per sample.
    pub n: usize,
    pub kind: u8,
    pub size: usize,
    pub present: bool,
    place: Place,
}

impl Format {
    fn read(block: &[u8], at: usize, samples: usize) -> Option<(Self, usize)> {
        let mut c = Cursor::new(block, at);
        let id = c.int()?;
        let (n, kind) = c.size()?;
        let offset = c.at - at;
        let size = n.checked_shl(typed::shift(kind))?;
        let values = c.take(size.checked_mul(samples)?)?;
        let out = Self {
            id,
            n,
            kind,
            size,
            present: true,
            place: Place {
                at,
                offset,
                size: values.len(),
                own: Vec::new(),
            },
        };
        Some((out, c.at))
    }
}

/// Values of a field.
#[derive(Clone, Copy, Debug)]
pub enum Values<'a> {
    None,
    Flag,
    Ints(&'a [i32]),
    /// Bits of the floats.
    Floats(&'a [u32]),
    Chars(&'a [u8]),
}

/// Kinds of alleles (`VCF_*`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Variant {
    Ref,
    Snp,
    Mnp,
    Indel,
    Other,
    Breakend,
    Overlap,
}

#[derive(Clone, Debug)]
pub struct Record {
    pub rid: i32,
    pub pos: i64,
    pub rlen: i64,
    pub qual: f32,
    pub n_sample: usize,
    n_info: usize,
    n_allele: usize,
    n_format: usize,
    shared: Vec<u8>,
    samples: Vec<u8>,
    id: Option<Vec<u8>>,
    alleles: Vec<u8>,
    allele_ends: Vec<u32>,
    filters: Vec<i32>,
    info: Vec<Info>,
    formats: Vec<Format>,
    unpacked: u8,
    /// Sizes of the ID, of the alleles and of the filters in `shared`.
    sizes: [usize; 3],
    dirty: u8,
    pub samples_dirty: bool,
    pub errors: u32,
    /// The position read from a text does not fit in a BCF file.
    pub(super) far: bool,
}

/// A record or a change that was refused, after a message.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Refused;

/// The fields of the fixed part of a BCF record.
pub(super) struct Counts {
    pub alleles: usize,
    pub info: usize,
    pub formats: usize,
}

impl Record {
    /// A record without anything, for `samples` samples.
    pub fn new(samples: usize) -> Self {
        let counts = Counts {
            alleles: 0,
            info: 0,
            formats: 0,
        };
        let mut out = Self::from_blocks(Vec::new(), Vec::new(), &counts);
        out.n_sample = samples;
        out
    }

    pub(super) fn from_blocks(shared: Vec<u8>, samples: Vec<u8>, counts: &Counts) -> Self {
        Self {
            rid: 0,
            pos: 0,
            rlen: 0,
            qual: 0.0,
            n_sample: 0,
            n_info: counts.info,
            n_allele: counts.alleles,
            n_format: counts.formats,
            shared,
            samples,
            id: None,
            alleles: Vec::new(),
            allele_ends: Vec::new(),
            filters: Vec::new(),
            info: Vec::new(),
            formats: Vec::new(),
            unpacked: 0,
            sizes: [0; 3],
            dirty: 0,
            samples_dirty: false,
            errors: 0,
            far: false,
        }
    }

    pub fn end(&self) -> i64 {
        self.pos + self.rlen
    }

    pub fn contig<'h>(&self, header: &'h Header) -> Option<&'h [u8]> {
        header.contigs.get(self.rid).map(|e| &*e.name)
    }

    /// Place of the record, for a message.
    pub(super) fn place(&self, header: &Header) -> String {
        let contig = self.contig(header).unwrap_or(b"(unknown)");
        format!("{}:{}", text(contig), self.pos + 1)
    }

    // Decoding

    /// Whether these parts can be read.
    pub fn is_unpacked(&self, which: u8) -> bool {
        self.shared.is_empty() || which & !self.unpacked == 0
    }

    /// Decodes some parts, once.
    pub fn unpack(&mut self, which: u8) {
        if self.is_unpacked(which) {
            return;
        }
        let which = match which {
            w if w & INF != 0 => w | SHARED,
            w if w & FLT != 0 => w | STR,
            w => w,
        };
        let missing = which & !self.unpacked;
        // Blocks were checked when they were read.
        if missing & STR != 0 {
            let _ = self.unpack_names();
        }
        if missing & FLT != 0 {
            let _ = self.unpack_filters();
        }
        if missing & INF != 0 {
            let _ = self.unpack_info();
        }
        if missing & FMT != 0 && self.n_sample > 0 {
            let _ = self.unpack_formats();
        }
    }

    fn unpack_names(&mut self) -> Option<()> {
        self.unpacked |= STR;
        let mut c = Cursor::new(&self.shared, 0);
        let (n, kind, data) = c.vector()?;
        let id = self.id.insert(Vec::with_capacity(n.max(1)));
        typed::format_many(id, n, kind, data);
        self.sizes[0] = c.at;
        self.alleles.clear();
        self.allele_ends.clear();
        self.allele_ends.reserve_exact(self.n_allele);
        for _ in 0..self.n_allele {
            let (n, kind, data) = c.vector()?;
            typed::format_many(&mut self.alleles, n, kind, data);
            self.allele_ends.push(self.alleles.len() as u32);
        }
        self.sizes[1] = c.at - self.sizes[0];
        Some(())
    }

    fn unpack_filters(&mut self) -> Option<()> {
        self.unpacked |= FLT;
        self.filters.clear();
        let start = self.sizes[0] + self.sizes[1];
        let mut c = Cursor::new(&self.shared, start);
        let (n, kind) = c.size()?;
        for _ in 0..n {
            self.filters.push(c.raw_int(kind)?);
        }
        self.sizes[2] = c.at - start;
        Some(())
    }

    fn unpack_info(&mut self) -> Option<()> {
        self.unpacked |= INF;
        self.info.clear();
        self.info.reserve_exact(self.n_info);
        let mut at = self.sizes.iter().sum();
        for _ in 0..self.n_info {
            let (info, end) = Info::read(&self.shared, at)?;
            self.info.push(info);
            at = end;
        }
        Some(())
    }

    fn unpack_formats(&mut self) -> Option<()> {
        self.unpacked |= FMT;
        self.formats.clear();
        self.formats.reserve_exact(self.n_format);
        let mut at = 0;
        for _ in 0..self.n_format {
            let (format, end) = Format::read(&self.samples, at, self.n_sample)?;
            self.formats.push(format);
            at = end;
        }
        Some(())
    }

    // Reading. Each part must be decoded first.

    /// The ID, or `.`.
    pub fn id(&self) -> &[u8] {
        self.id.as_deref().unwrap_or(b".")
    }

    pub fn n_allele(&self) -> usize {
        self.n_allele
    }

    pub fn allele(&self, i: usize) -> &[u8] {
        let end = |i: usize| self.allele_ends.get(i).map(|e| *e as usize);
        let start = i.checked_sub(1).and_then(end).unwrap_or(0);
        end(i).map_or(b"", |end| &self.alleles[start..end])
    }

    pub fn alleles(&self) -> impl ExactSizeIterator<Item = &[u8]> {
        (0..self.allele_ends.len()).map(|i| self.allele(i))
    }

    pub fn filters(&self) -> &[i32] {
        &self.filters
    }

    /// Every INFO field, the removed ones included.
    pub fn info(&self) -> &[Info] {
        &self.info
    }

    pub fn info_values<'a>(&'a self, info: &'a Info) -> &'a [u8] {
        info.place.values(&self.shared)
    }

    pub fn formats(&self) -> &[Format] {
        &self.formats
    }

    pub fn format_values<'a>(&'a self, format: &'a Format, sample: usize) -> &'a [u8] {
        let values = format.place.values(&self.samples);
        let start = sample * format.size;
        values.get(start..start + format.size).unwrap_or_default()
    }

    pub fn find_info(&self, key: i32) -> Option<usize> {
        self.info.iter().position(|i| i.key == key)
    }

    pub fn find_format(&self, id: i32) -> Option<usize> {
        self.formats.iter().position(|f| f.id == id)
    }

    /// Bytes of the values of a sample, to change them in place.
    pub fn format_values_mut(&mut self, i: usize, sample: usize) -> &mut [u8] {
        let Some(format) = self.formats.get_mut(i) else {
            return &mut [];
        };
        let start = format.place.offset + sample * format.size;
        let end = start + format.size;
        let whole = format.place.whole_mut(&mut self.samples);
        whole.get_mut(start..end).unwrap_or_default()
    }

    /// `bcf_get_variant_type` of each allele. The names must be decoded.
    pub fn variants(&self) -> impl Iterator<Item = Variant> + '_ {
        let reference = self.allele(0);
        // htslib reads the second character of an empty allele, which is the
        // first one of the next allele.
        let single = move |i: usize| match self.allele(i) {
            [] => i + 1 >= self.n_allele() || self.allele(i + 1).is_empty(),
            allele => allele.len() == 1,
        };
        self.alleles().enumerate().map(move |(i, allele)| match i {
            0 => Variant::Ref,
            _ => variant(reference, allele, single(0) && single(i)),
        })
    }

    // Changes

    pub fn set_id(&mut self, id: Option<&[u8]>) {
        self.unpack(STR);
        self.id = Some(id.unwrap_or(b".").to_vec());
        self.dirty |= DIRTY_ID;
    }

    pub fn set_alleles(&mut self, header: &Header, alleles: &[&[u8]]) {
        self.unpack(STR);
        self.alleles.clear();
        self.allele_ends.clear();
        for allele in alleles {
            let end = allele.iter().position(|c| *c == 0);
            self.alleles
                .extend_from_slice(&allele[..end.unwrap_or(allele.len())]);
            self.allele_ends.push(self.alleles.len() as u32);
        }
        self.n_allele = alleles.len();
        self.dirty |= DIRTY_ALLELES;
        self.rlen = self.reference_length(header);
    }

    pub fn set_filters(&mut self, ids: &[i32]) {
        self.unpack(FLT);
        self.dirty |= DIRTY_FILTER;
        self.filters = ids.to_vec();
    }

    pub fn add_filter(&mut self, id: i32) {
        self.unpack(FLT);
        if self.filters.contains(&id) {
            return;
        }
        self.dirty |= DIRTY_FILTER;
        if id == 0 || self.filters == [0] {
            // PASS stands alone.
            self.filters.clear();
        }
        self.filters.push(id);
    }

    pub fn remove_filter(&mut self, id: i32) {
        self.unpack(FLT);
        if let Some(i) = self.filters.iter().position(|f| *f == id) {
            self.dirty |= DIRTY_FILTER;
            self.filters.remove(i);
        }
    }

    /// `bcf_update_info`: sets, or removes, a field declared in the header.
    pub fn set_info(
        &mut self,
        header: &Header,
        key: &[u8],
        values: Values<'_>,
    ) -> Result<(), Refused> {
        let entry = header.ids.find(key).filter(|e| e.has(INFO));
        let id = entry.ok_or(Refused)?.id as i32;
        self.unpack(INF);
        let found = self.find_info(id);
        let measures = key == b"END" || key == b"SVLEN";

        let mut block = Vec::new();
        typed::put_int(&mut block, id);
        match values {
            Values::None | Values::Ints([]) | Values::Floats([]) => {
                if let Some(i) = found {
                    let info = &mut self.info[i];
                    info.present = false;
                    info.place = Place::default();
                    self.dirty |= DIRTY_INFO;
                }
                if measures {
                    self.rlen = self.reference_length(header);
                }
                return Ok(());
            }
            Values::Ints(values) if key == b"END" && values.len() != 1 => {
                self.refuse(header, "END info tag should only have one value");
                return Err(Refused);
            }
            Values::Ints(values) => typed::put_ints(&mut block, values, values.len()),
            _ if key == b"END" => {
                self.refuse(header, "Wrong type for END info tag");
                return Err(Refused);
            }
            Values::Floats(bits) => typed::put_floats(&mut block, bits),
            Values::Chars(chars) => typed::put_chars(&mut block, chars),
            Values::Flag => typed::put_size(&mut block, 0, NULL),
        }

        let Some((mut info, _)) = Info::read(&block, 0) else {
            return Err(Refused);
        };
        match found {
            Some(i) if self.info[i].present => {
                let old = &mut self.info[i].place;
                let whole = old.whole_mut(&mut self.shared);
                if block.len() <= whole.len() {
                    if block.len() < whole.len() {
                        self.dirty |= DIRTY_INFO;
                    }
                    whole[..block.len()].copy_from_slice(&block);
                    info.place.at = old.at;
                    info.place.own = std::mem::take(&mut old.own);
                } else {
                    info.place.own = block;
                    self.dirty |= DIRTY_INFO;
                }
                self.info[i] = info;
            }
            found => {
                info.place.own = block;
                self.dirty |= DIRTY_INFO;
                match found {
                    Some(i) => self.info[i] = info,
                    None => self.info.push(info),
                }
            }
        }
        self.n_info = self.info.len();
        self.unpacked |= INF;
        if key == b"END" {
            if let Values::Ints(&[end]) = values {
                self.check_end(header, end);
            }
        }
        if measures {
            self.rlen = self.reference_length(header);
        }
        Ok(())
    }

    fn refuse(&mut self, header: &Header, message: &str) {
        error!("bcf_update_info", "{message} at {}", self.place(header));
        self.errors |= ERR_TAG_INVALID;
    }

    fn check_end(&self, header: &Header, end: i32) {
        static WARNED: AtomicBool = AtomicBool::new(false);
        if end != typed::MISSING
            && i64::from(end) <= self.pos
            && !WARNED.swap(true, Ordering::Relaxed)
        {
            warning!(
                "bcf_update_info",
                "INFO/END={end} is smaller than POS at {}",
                self.place(header)
            );
        }
    }

    /// `bcf_update_format`: sets a field of every sample. `width` is the count
    /// of values of each one.
    pub fn set_format(
        &mut self,
        header: &Header,
        key: &[u8],
        values: Values<'_>,
        width: usize,
    ) -> Result<(), Refused> {
        let entry = header.ids.find(key).filter(|e| e.has(FORMAT));
        let id = entry.ok_or(Refused)?.id as i32;
        self.unpack(FMT);
        let found = self.find_format(id);

        let samples = header.samples().len();
        let mut block = Vec::new();
        typed::put_int(&mut block, id);
        let count = match values {
            Values::Ints(values) => {
                typed::put_ints(&mut block, values, width);
                values.len()
            }
            Values::Floats(bits) => {
                typed::put_size(&mut block, width, FLOAT);
                block.extend(bits.iter().flat_map(|x| x.to_le_bytes()));
                bits.len()
            }
            Values::Chars(chars) => {
                typed::put_size(&mut block, width, CHAR);
                block.extend_from_slice(chars);
                chars.len()
            }
            Values::None | Values::Flag => return Err(Refused),
        };
        if samples == 0 || count != width * samples || self.formats.len() >= 255 {
            return Err(Refused);
        }
        self.n_sample = samples;
        let (mut format, _) = Format::read(&block, 0, samples).ok_or(Refused)?;
        match found {
            Some(i) => {
                let old = &mut self.formats[i];
                let whole = old.place.whole_mut(&mut self.samples);
                if old.present && block.len() <= whole.len() {
                    if block.len() < whole.len() {
                        self.samples_dirty = true;
                    }
                    whole[..block.len()].copy_from_slice(&block);
                    format.place.at = old.place.at;
                    format.place.own = std::mem::take(&mut old.place.own);
                } else {
                    format.place.own = block;
                    self.samples_dirty = true;
                }
                self.formats[i] = format;
            }
            None => {
                format.place.own = block;
                self.samples_dirty = true;
                // The specification wants GT first.
                let i = if key == b"GT" { 0 } else { self.formats.len() };
                self.formats.insert(i, format);
            }
        }
        self.n_format = self.formats.len();
        self.unpacked |= FMT;
        if key == b"LEN" {
            self.rlen = self.reference_length(header);
        }
        Ok(())
    }

    /// Removes a field of every sample.
    pub fn remove_format(&mut self, header: &Header, id: i32) {
        self.unpack(FMT);
        let Some(i) = self.find_format(id) else {
            return;
        };
        self.formats[i].present = false;
        self.formats[i].place = Place::default();
        self.samples_dirty = true;
        if header.ids.id(b"LEN") == id {
            self.rlen = self.reference_length(header);
        }
    }

    /// Gives the record the numbers of another header.
    pub fn translate(&mut self, from: &Header, to: &Header) -> Result<(), Refused> {
        if self.errors != 0 {
            error!(
                "bcf_translate",
                "Unchecked error ({} {}) at {}",
                self.errors,
                describe_errors(self.errors),
                self.place(from)
            );
            return Err(Refused);
        }
        from.translate(to, |maps| {
            let find = |map: &[i32], id: i32| {
                let id = usize::try_from(id).ok()?;
                map.get(id).copied().filter(|id| *id >= 0)
            };
            self.unpack(ALL);
            self.rid = find(&maps[1], self.rid).unwrap_or(self.rid);
            for id in &mut self.filters {
                *id = find(&maps[0], *id).unwrap_or(*id);
                self.dirty |= DIRTY_FILTER;
            }
            for info in &mut self.info {
                if let Some(id) = find(&maps[0], info.key).filter(|id| *id != info.key) {
                    info.key = id;
                    if info.present {
                        renumber(&mut info.place, &self.shared, id);
                        self.dirty |= DIRTY_INFO;
                    }
                }
            }
            for format in &mut self.formats {
                if let Some(id) = find(&maps[0], format.id).filter(|id| *id != format.id) {
                    format.id = id;
                    if format.present {
                        renumber(&mut format.place, &self.samples, id);
                        self.samples_dirty = true;
                    }
                }
            }
        });
        Ok(())
    }

    // Encoding

    /// `bcf1_sync`: brings the blocks up to date.
    pub fn sync(&mut self) {
        let created = self.shared.is_empty();
        if created || self.dirty != 0 {
            self.unpack(STR);
            let old = std::mem::take(&mut self.shared);
            let mut out = Vec::with_capacity(old.len() + 32);
            let sizes = self.sizes;
            let mut at = 0;
            let mut part = |i: usize| {
                let start = at;
                at += sizes[i];
                old.get(start..at).unwrap_or_default()
            };

            let id = part(0);
            if created || self.dirty & DIRTY_ID != 0 {
                let id = self.id.as_deref().filter(|id| *id != b".");
                typed::put_chars(&mut out, id.unwrap_or_default());
            } else {
                out.extend_from_slice(id);
            }
            self.sizes[0] = out.len();

            let alleles = part(1);
            if created || self.dirty & DIRTY_ALLELES != 0 {
                for i in 0..self.n_allele {
                    typed::put_chars(&mut out, self.allele(i));
                }
            } else {
                out.extend_from_slice(alleles);
            }
            if self.rlen == 0 && self.n_allele > 0 {
                self.rlen = self.allele(0).len() as i64;
            }
            self.sizes[1] = out.len() - self.sizes[0];

            if created || self.unpacked & FLT != 0 {
                let filters = part(2);
                if created || self.dirty & DIRTY_FILTER != 0 || self.filters.is_empty() {
                    typed::put_ints(&mut out, &self.filters, self.filters.len());
                } else {
                    out.extend_from_slice(filters);
                }
                self.sizes[2] = out.len() - self.sizes[0] - self.sizes[1];
            }
            if created || self.unpacked & INF != 0 {
                self.info.retain(|info| info.present);
                for info in &mut self.info {
                    let start = out.len();
                    out.extend_from_slice(info.place.whole(&old));
                    info.place.at = start;
                    info.place.own = Vec::new();
                }
                self.n_info = self.info.len();
            } else {
                out.extend_from_slice(old.get(at..).unwrap_or_default());
            }
            self.shared = out;
        }

        if self.n_sample == 0 {
            self.n_format = 0;
            self.formats.clear();
        } else if self.n_format > 0 && (self.samples.is_empty() || self.samples_dirty) {
            let old = std::mem::take(&mut self.samples);
            let mut out = Vec::with_capacity(old.len());
            self.formats.retain(|format| format.present);
            for format in &mut self.formats {
                let start = out.len();
                out.extend_from_slice(format.place.whole(&old));
                format.place.at = start;
                format.place.own = Vec::new();
            }
            self.n_format = self.formats.len();
            self.samples = out;
        }
        self.dirty = 0;
        self.samples_dirty = false;
    }

    /// `bcf_dup`: a copy that shares nothing. The errors are not copied.
    pub fn duplicate(&mut self) -> Self {
        self.sync();
        let counts = Counts {
            alleles: self.n_allele,
            info: self.n_info,
            formats: self.n_format,
        };
        let mut out = Self::from_blocks(self.shared.clone(), self.samples.clone(), &counts);
        out.rid = self.rid;
        out.pos = self.pos;
        out.rlen = self.rlen;
        out.qual = self.qual;
        out.n_sample = self.n_sample;
        out
    }

    /// The record as a BCF file holds it.
    pub fn write_bcf(&mut self, header: &Header, out: &mut Vec<u8>) -> Result<(), Refused> {
        let context = "bcf_write";
        let samples = header.samples().len();
        if samples != self.n_sample {
            self.refuse_count(header, samples);
            return Err(Refused);
        }
        if self.errors & !super::ERR_LIMITS != 0 {
            error!(
                context,
                "Unchecked error ({} {}) at {}",
                self.errors,
                describe_errors(self.errors),
                self.place(header)
            );
            return Err(Refused);
        }
        self.sync();
        if self.far {
            error!(
                context,
                "Data at {} contains 64-bit values not representable in BCF. Please use VCF instead",
                self.place(header)
            );
            return Err(Refused);
        }
        out.reserve(32 + self.shared.len() + self.samples.len());
        for x in [
            self.shared.len() as u32 + 24,
            self.samples.len() as u32,
            self.rid as u32,
            self.pos as u32,
            self.rlen as u32,
            self.qual.to_bits(),
            self.n_info as u32 | (self.n_allele as u32) << 16,
            (self.n_format as u32) << 24 | (self.n_sample as u32 & 0xff_ffff),
        ] {
            out.extend_from_slice(&x.to_le_bytes());
        }
        out.extend_from_slice(&self.shared);
        out.extend_from_slice(&self.samples);
        Ok(())
    }

    fn refuse_count(&self, header: &Header, samples: usize) {
        error!(
            "bcf_write",
            "Broken VCF record, the number of columns at {} does not match the number of samples ({} vs {samples})",
            self.place(header),
            self.n_sample
        );
    }

    /// The record as a line of a file, whose samples must be those of the header.
    pub fn write_vcf(&mut self, header: &Header, out: &mut Vec<u8>) -> Result<(), Refused> {
        let samples = header.samples().len();
        if samples != self.n_sample {
            self.refuse_count(header, samples);
            return Err(Refused);
        }
        self.write_line(header, out)
    }

    /// `vcf_format`: the line, with its end.
    pub fn write_line(&mut self, header: &Header, out: &mut Vec<u8>) -> Result<(), Refused> {
        let context = "vcf_format";
        let Some(contig) = self.contig(header) else {
            error!(
                context,
                "Invalid BCF, CONTIG id={} not present in the header", self.rid
            );
            return Err(Refused);
        };
        self.unpack(STR | FLT);
        out.extend_from_slice(contig);
        out.push(b'\t');
        write_int(out, self.pos + 1);
        out.push(b'\t');
        out.extend_from_slice(self.id());
        out.push(b'\t');
        if self.n_allele > 0 {
            out.extend_from_slice(self.allele(0));
        } else {
            out.push(b'.');
        }
        out.push(b'\t');
        for i in 1..self.n_allele {
            if i > 1 {
                out.push(b',');
            }
            out.extend_from_slice(self.allele(i));
        }
        if self.n_allele < 2 {
            out.push(b'.');
        }
        out.push(b'\t');
        if self.qual.to_bits() == FLOAT_MISSING {
            out.push(b'.');
        } else {
            write_float(out, self.qual);
        }
        out.push(b'\t');
        for (i, id) in self.filters.iter().enumerate() {
            let Some(entry) = header.ids.get(*id) else {
                error!(
                    context,
                    "Invalid BCF, the FILTER tag id={id} at {} not present in the header",
                    self.place(header)
                );
                return Err(Refused);
            };
            if i > 0 {
                out.push(b';');
            }
            out.extend_from_slice(&entry.name);
        }
        if self.filters.is_empty() {
            out.push(b'.');
        }
        out.push(b'\t');
        self.write_info_column(header, out)?;
        if self.n_sample > 0 {
            self.write_samples(header, out)?;
        }
        out.push(b'\n');
        Ok(())
    }

    fn write_info_column(&self, header: &Header, out: &mut Vec<u8>) -> Result<(), Refused> {
        let name = |key: i32| {
            header.ids.get(key).map(|e| &*e.name).ok_or_else(|| {
                let problem = match key {
                    ..0 => "negative",
                    k if k as usize >= header.ids.len() => "too large",
                    _ => "not present in the header",
                };
                error!(
                    "vcf_format",
                    "Invalid BCF, the INFO tag id={key} is {problem} at {}",
                    self.place(header)
                );
                Refused
            })
        };
        let start = out.len();
        if self.unpacked & INF == 0 && !self.shared.is_empty() {
            let mut c = Cursor::new(&self.shared, self.sizes.iter().sum());
            for i in 0..self.n_info {
                let key = c.int().ok_or(Refused)?;
                let (n, kind, data) = c.vector().ok_or(Refused)?;
                if i > 0 {
                    out.push(b';');
                }
                out.extend_from_slice(name(key)?);
                if n > 0 {
                    out.push(b'=');
                    typed::format_many(out, n, kind, data);
                }
            }
        } else {
            for info in self.info.iter().filter(|info| info.present) {
                if out.len() > start {
                    out.push(b';');
                }
                out.extend_from_slice(name(info.key)?);
                if info.len == 0 {
                    continue;
                }
                out.push(b'=');
                match info.kind {
                    _ if info.len != 1 => {
                        typed::format_many(out, info.len, info.kind, self.info_values(info));
                    }
                    FLOAT if info.bits == FLOAT_MISSING => out.push(b'.'),
                    FLOAT => write_float(out, f32::from_bits(info.bits)),
                    CHAR => out.push(info.int as u8),
                    _ if info.missing() => out.push(b'.'),
                    _ => write_int(out, info.int),
                }
            }
        }
        if out.len() == start {
            out.push(b'.');
        }
        Ok(())
    }

    fn write_samples(&mut self, header: &Header, out: &mut Vec<u8>) -> Result<(), Refused> {
        if self.n_format == 0 {
            for _ in 0..=self.n_sample {
                out.extend_from_slice(b"\t.");
            }
            return Ok(());
        }
        self.unpack(FMT);
        // The bytes of every sample, column by column.
        let mut columns: Vec<(&Format, &[u8], bool)> = Vec::with_capacity(self.formats.len());
        for format in self.formats.iter().filter(|f| f.present) {
            let Some(entry) = header.ids.get(format.id) else {
                error!(
                    "vcf_format",
                    "Invalid BCF, the FORMAT tag id={} at {} not present in the header",
                    format.id,
                    self.place(header)
                );
                return Err(Refused);
            };
            out.push(if columns.is_empty() { b'\t' } else { b':' });
            out.extend_from_slice(&entry.name);
            let values = format.place.values(&self.samples);
            columns.push((format, values, *entry.name == *b"GT"));
        }
        if columns.is_empty() {
            out.extend_from_slice(b"\t.");
        }
        let explicit = header.explicit_phase();
        for sample in 0..self.n_sample {
            out.push(b'\t');
            for (i, (format, values, is_genotype)) in columns.iter().enumerate() {
                if i > 0 {
                    out.push(b':');
                }
                let start = sample * format.size;
                let data = values.get(start..start + format.size).unwrap_or_default();
                if *is_genotype {
                    if let Err(refused) = write_genotype(out, format, data, explicit) {
                        error!(
                            "vcf_format",
                            "Failed to format GT value for sample {i}, returned -2"
                        );
                        return Err(refused);
                    }
                } else if format.n == 1 {
                    typed::format_one(out, format.kind, data);
                } else {
                    typed::format_many(out, format.n, format.kind, data);
                }
            }
            if columns.is_empty() {
                out.push(b'.');
            }
        }
        Ok(())
    }

    /// `get_rlen`: length on the reference, from `END`, `SVLEN`, `LEN` and `REF`.
    pub fn reference_length(&self, header: &Header) -> i64 {
        // Alleles that SVLEN measures, with htslib's layout of their flags.
        let mut measured = Vec::new();
        let (mut any_measured, mut has_blocks, mut reference) = (false, false, 0);
        let mut see = |i: usize, allele: &[u8]| {
            if i == 0 {
                reference = allele.len() as i64;
            } else if length_on_reference(allele) {
                if measured.len() <= i >> 3 {
                    measured.resize((i >> 3) + 1, 0u8);
                }
                measured[i >> 3] |= 1 << (i & 7);
                any_measured = true;
            } else if allele == b"<*>" || allele == b"<NON_REF>" {
                has_blocks = true;
            }
        };
        let mut c = Cursor::new(&self.shared, 0);
        if self.unpacked & STR != 0 || self.dirty & DIRTY_ALLELES != 0 {
            self.alleles().enumerate().for_each(|(i, a)| see(i, a));
            c.at = self.sizes[0] + self.sizes[1];
        } else if !self.shared.is_empty() {
            c.vector();
            for i in 0..self.n_allele {
                if let Some((_, _, allele)) = c.vector() {
                    see(i, allele);
                }
            }
        }

        let end_id = header.ids.id(b"END");
        let svlen_id = if any_measured {
            header.ids.id(b"SVLEN")
        } else {
            -1
        };
        let (mut end_info, mut svlen_info) = (None, None);
        if end_id >= 0 || svlen_id >= 0 {
            if self.unpacked & INF != 0 || self.dirty & DIRTY_INFO != 0 {
                let find = |name: &[u8]| {
                    let i = self.find_info(header.ids.id(name))?;
                    Some(&self.info[i]).filter(|info| info.present)
                };
                end_info = find(b"END").cloned();
                svlen_info = find(b"SVLEN").cloned();
            } else {
                if self.unpacked & FLT != 0 {
                    c.at += self.sizes[2];
                } else {
                    c.vector();
                }
                for _ in 0..self.n_info {
                    let at = c.at;
                    let Some(key) = c.int() else { break };
                    if key == end_id || key == svlen_id {
                        let Some((info, next)) = Info::read(&self.shared, at) else {
                            break;
                        };
                        c.at = next;
                        if key == end_id {
                            end_info = Some(info);
                        } else {
                            svlen_info = Some(info);
                        }
                        if (end_info.is_some() || end_id < 0)
                            && (svlen_info.is_some() || svlen_id < 0)
                        {
                            break;
                        }
                    } else if c.vector().is_none() {
                        break;
                    }
                }
            }
        }

        let end = match &end_info {
            Some(info) if typed::is_integer(info.kind) && !info.missing() => info.int,
            _ => 0,
        };
        let mut length = 0;
        if let Some(info) = &svlen_info {
            let values = info.place.values(&self.shared);
            let size = 1 << typed::shift(info.kind);
            for (i, value) in values.chunks_exact(size).enumerate().take(info.len) {
                if i + 1 >= self.n_allele {
                    break;
                }
                if measured.get(i >> 3).copied().unwrap_or(0) & 1 << ((i + 1) & 7) == 0 {
                    continue;
                }
                if !typed::is_integer(info.kind) {
                    length = 0;
                    break;
                }
                length = length.max(measure(value, info.kind).abs());
            }
        }
        if length == 0 && end != 0 {
            length = (end - self.pos - 1).max(0);
        }
        let end_svlen = self.pos + length + 1;

        length = 0;
        if has_blocks {
            let id = header.ids.id(b"LEN");
            let format = if id < 0 {
                None
            } else if self.unpacked & FMT != 0 || self.samples_dirty {
                let i = self.find_format(id);
                i.map(|i| self.formats[i].clone()).filter(|f| f.present)
            } else {
                self.scan_format(id)
            };
            if let Some(format) = format.filter(|f| typed::is_integer(f.kind)) {
                let values = format.place.values(&self.samples);
                let values = values.chunks_exact(1 << typed::shift(format.kind));
                length = values.fold(0, |n, value| n.max(measure(value, format.kind)));
            }
        }
        if length == 0 && end != 0 {
            length = (end - self.pos).max(0);
        }
        let last = end.max(end_svlen).max(self.pos + length);
        (last - self.pos).max(reference)
    }

    fn scan_format(&self, id: i32) -> Option<Format> {
        let mut at = 0;
        for _ in 0..self.n_format {
            let (format, end) = Format::read(&self.samples, at, self.n_sample)?;
            if format.id == id {
                return Some(format);
            }
            at = end;
        }
        None
    }

    /// Keeps the samples chosen in the header (`bcf_subset_format`).
    pub fn select_samples(&mut self, header: &Header) {
        let Some(keep) = &header.keep else { return };
        if header.samples().is_empty() {
            self.samples.clear();
            self.n_sample = 0;
            return;
        }
        let genotype = header.ids.id(b"GT");
        let mut out = Vec::with_capacity(self.samples.len());
        let mut at = 0;
        for _ in 0..self.n_format {
            let Some((format, end)) = Format::read(&self.samples, at, self.n_sample) else {
                break;
            };
            out.extend_from_slice(&self.samples[at..at + format.place.offset]);
            for (sample, _) in keep.iter().enumerate().filter(|(_, keep)| **keep) {
                if sample < self.n_sample {
                    out.extend_from_slice(self.format_values(&format, sample));
                } else {
                    // The record has fewer samples than the header.
                    let none = match format.kind {
                        CHAR => &b"."[..],
                        FLOAT => &FLOAT_MISSING.to_le_bytes(),
                        _ if format.id == genotype => &[0; 4][..1 << typed::shift(format.kind)],
                        INT8 => &[0x80],
                        INT16 => &[0, 0x80],
                        _ => &MISSING.to_le_bytes(),
                    };
                    out.extend(none.iter().cycle().take(format.size));
                }
            }
            at = end;
        }
        self.samples = out;
        self.n_sample = header.samples().len();
        self.unpacked &= !FMT;
    }

    pub(super) fn n_info(&self) -> usize {
        self.n_info
    }

    pub(super) fn n_format(&self) -> usize {
        self.n_format
    }

    pub(super) fn shared(&self) -> &[u8] {
        &self.shared
    }

    pub(super) fn shared_mut(&mut self) -> &mut Vec<u8> {
        &mut self.shared
    }

    pub(super) fn samples_mut(&mut self) -> &mut Vec<u8> {
        &mut self.samples
    }

    pub(super) fn set_counts(&mut self, alleles: usize, info: usize, formats: usize) {
        self.n_allele = alleles;
        self.n_info = info;
        self.n_format = formats;
    }
}

/// A length, 0 if it is missing. The end of a vector is not special here.
fn measure(value: &[u8], kind: u8) -> i64 {
    match (kind, value) {
        (INT8, [a]) if *a as i8 == i8::MIN => 0,
        (INT16, [a, b]) if i16::from_le_bytes([*a, *b]) == i16::MIN => 0,
        (INT32, _) if typed::int_at(value, INT32) == i32::MIN => 0,
        _ => Cursor::new(value, 0).raw_int(kind).map_or(0, i64::from),
    }
}

/// Writes another number at the start of a field.
fn renumber(place: &mut Place, block: &[u8], id: i32) {
    let whole = place.whole(block);
    let mut c = Cursor::new(whole, 0);
    if c.int().is_none() {
        return;
    }
    let mut own = Vec::with_capacity(whole.len() + 4);
    typed::put_int(&mut own, id);
    let offset = own.len() + place.offset - c.at;
    own.extend_from_slice(&whole[c.at..]);
    *place = Place {
        at: 0,
        offset,
        size: place.size,
        own,
    };
}

/// `bcf_format_gt_v2`: a genotype, with the phase of its first allele when
/// `explicit` asks for it and the others do not tell it.
fn write_genotype(
    out: &mut Vec<u8>,
    format: &Format,
    data: &[u8],
    explicit: bool,
) -> Result<(), Refused> {
    let start = out.len();
    if let (INT8, [a @ 0..=127, b @ 0..=127], false) = (format.kind, data, explicit) {
        let mut allele = |value: u8, separator: Option<u8>| {
            out.extend(separator);
            match value >> 1 {
                0 => out.push(b'.'),
                n => write_int(out, i64::from(n - 1)),
            }
        };
        allele(*a, None);
        allele(*b, Some(if b & 1 == 1 { b'|' } else { b'/' }));
        return Ok(());
    }
    if format.kind == NULL {
        out.push(b'.');
        return Ok(());
    }
    if !typed::is_integer(format.kind) {
        error!("bcf_format_gt_v2", "Unexpected type {}", format.kind);
        return Err(Refused);
    }
    let (mut first, mut ploidy, mut unphased) = (0, 0, false);
    for value in data.chunks_exact(1 << typed::shift(format.kind)) {
        if typed::int_at(value, format.kind) == VECTOR_END {
            break;
        }
        let value = Cursor::new(value, 0).raw_int(format.kind).unwrap_or(0);
        if ploidy == 0 {
            first = value;
        } else {
            out.push(if value & 1 == 1 { b'|' } else { b'/' });
            unphased |= value & 1 == 0;
        }
        if value >> 1 == 0 {
            out.push(b'.');
        } else {
            write_int(out, i64::from((value >> 1) - 1));
        }
        ploidy += 1;
    }
    if ploidy == 0 {
        out.push(b'.');
    }
    if explicit {
        let prefix = if first & 1 == 1 {
            (if ploidy > 1 {
                unphased
            } else {
                first >> 1 == 0
            })
            .then_some(b'|')
        } else {
            (if ploidy > 1 { !unphased } else { first != 0 }).then_some(b'/')
        };
        if let Some(prefix) = prefix {
            out.insert(start, prefix);
        }
    }
    Ok(())
}

/// `bcf_set_variant_type`
fn variant(reference: &[u8], alt: &[u8], single: bool) -> Variant {
    let at = |s: &[u8], i: usize| s.get(i).copied().unwrap_or(0);
    if alt == b"*" {
        return Variant::Overlap;
    }
    if single {
        let (r, a) = (at(reference, 0), at(alt, 0));
        return if a == b'.' || r == a || a == b'X' {
            Variant::Ref
        } else {
            Variant::Snp
        };
    }
    match at(alt, 0) {
        b'<' if alt[1..].starts_with(b"X>")
            || alt[1..].starts_with(b"*>")
            || alt == b"<NON_REF>" =>
        {
            return Variant::Ref
        }
        b'<' => return Variant::Other,
        b'[' | b']' => return Variant::Breakend,
        _ => {}
    }
    let pairs = reference.iter().zip(alt);
    let same = pairs.take_while(|(r, a)| r.eq_ignore_ascii_case(a)).count();
    let (r, a) = (&reference[same..], &alt[same..]);
    let joined = matches!(alt.last(), Some(b'[' | b']'));
    match (r, a) {
        ([], []) => return Variant::Ref,
        ([], _) if joined => return Variant::Breakend,
        ([], _) | (_, []) => return Variant::Indel,
        _ if joined => return Variant::Breakend,
        _ => {}
    }
    // Last characters that differ, at least one being left on each side.
    let (mut i, mut j) = (r.len() - 1, a.len() - 1);
    while i > 0 && j > 0 && r[i].eq_ignore_ascii_case(&a[j]) {
        i -= 1;
        j -= 1;
    }
    let equal = r[i].eq_ignore_ascii_case(&a[j]);
    match (i, j) {
        (0, 0) => Variant::Snp,
        (_, 0) | (0, _) if equal => Variant::Indel,
        (_, 0) | (0, _) => Variant::Other,
        _ if i == j => Variant::Mnp,
        _ => Variant::Other,
    }
}

/// Checks that a filter was declared.
pub fn filter_id(header: &Header, name: &[u8]) -> Option<i32> {
    let entry = header.ids.find(name).filter(|e| e.has(FILTER))?;
    Some(entry.id as i32)
}

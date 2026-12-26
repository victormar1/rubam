//! Shared VCF and BCF input and output.
use noodles::{bcf, bgzf, core::Position, vcf};
use std::{
    borrow::Cow,
    fs::File,
    io::{self, BufRead, BufWriter, Read, Write},
    path::Path,
};
use vcf::variant::{io::Write as _, record, Record, RecordBuf};

/// Output format selector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Vcf,
    VcfGz,
    Bcf,
}

impl OutputFormat {
    #[allow(clippy::should_implement_trait)]
    pub fn from_str(s: &str) -> Option<Self> {
        match s {
            "v" | "vcf" => Some(Self::Vcf),
            "z" | "vcf.gz" => Some(Self::VcfGz),
            "b" | "bcf" => Some(Self::Bcf),
            _ => None,
        }
    }

    /// Format implied by a file name. Anything unknown is plain VCF.
    pub fn from_path(path: &Path) -> Self {
        let name = path.to_string_lossy().to_ascii_lowercase();
        if name.ends_with(".bcf") {
            Self::Bcf
        } else if name.ends_with(".gz") || name.ends_with(".bgz") {
            Self::VcfGz
        } else {
            Self::Vcf
        }
    }
}

/// An explicit output type, or the one implied by the destination.
#[cfg(feature = "python")]
pub(crate) fn output_format(kind: Option<&str>, path: &str) -> pyo3::PyResult<OutputFormat> {
    match kind {
        None => Ok(OutputFormat::from_path(Path::new(path))),
        Some(s) => OutputFormat::from_str(s).ok_or_else(|| {
            pyo3::exceptions::PyValueError::new_err(format!("unknown output_type {s:?}"))
        }),
    }
}

// ---------------------------------------------------------------------------
// Percent encoding
// ---------------------------------------------------------------------------
// noodles decodes `%XX` while parsing and encodes `=`, `%`, `,` and non-ASCII
// text while writing. bcftools and pysam move the text as it is, so values are
// kept raw in records: escapes are hidden from the parser and the encoding is
// undone on output, except for the characters that would break the columns.

fn hex(pair: &[u8]) -> Option<u8> {
    let digit = |b: u8| (b as char).to_digit(16);
    match pair {
        [a, b, ..] => Some((digit(*a)? * 16 + digit(*b)?) as u8),
        _ => None,
    }
}

/// Rewrite the escapes of a VCF line, only where noodles applies them. `each`
/// gets the column, the escape and its byte, and returns whether it wrote it.
fn map_escapes(
    line: &[u8],
    out: &mut Vec<u8>,
    each: impl Fn(usize, &[u8], u8, &mut Vec<u8>) -> bool,
) {
    let (mut column, mut value, mut i) = (0, false, 0);
    while let Some(&b) = line.get(i) {
        match b {
            b'\t' => (column, value) = (column + 1, false),
            b'=' if column == 7 => value = true,
            b';' if column == 7 => value = false,
            b'%' if value || column > 8 => {
                if hex(&line[i + 1..]).is_some_and(|byte| each(column, &line[i..i + 3], byte, out))
                {
                    i += 3;
                    continue;
                }
            }
            _ => {}
        }
        out.push(b);
        i += 1;
    }
}

/// Protect the escapes of an input line from the parser.
fn hide_escapes(line: &[u8], out: &mut Vec<u8>) {
    map_escapes(line, out, |_, raw, _, out| {
        out.extend_from_slice(b"%25");
        out.extend_from_slice(&raw[1..]);
        true
    });
}

/// Undo the encoding of an output line, unless a separator would appear.
fn restore_text(line: &[u8], out: &mut Vec<u8>) {
    map_escapes(line, out, |column, _, byte, out| {
        let separator = if column == 7 { b';' } else { b':' };
        let plain = byte != separator && !matches!(byte, b'\t' | b'\n' | b'\r');
        if plain {
            out.push(byte);
        }
        plain
    });
}

/// Decoded form of a value, as the VCF specification reads it.
#[cfg(feature = "python")]
pub(crate) fn decode_value(text: &str) -> Cow<'_, str> {
    if !text.contains('%') {
        return text.into();
    }
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while let Some(&b) = bytes.get(i) {
        let escaped = if b == b'%' {
            hex(&bytes[i + 1..])
        } else {
            None
        };
        out.push(escaped.unwrap_or(b));
        i += if escaped.is_some() { 3 } else { 1 };
    }
    String::from_utf8(out).map_or(text.into(), Cow::Owned)
}

/// Inverse of [`decode_value`], for the characters a value cannot hold.
#[cfg(feature = "python")]
pub(crate) fn encode_value(text: &str, in_list: bool) -> String {
    let mut out = String::with_capacity(text.len());
    for (i, c) in text.char_indices() {
        let reserved = match c {
            ';' | '\t' | '\n' | '\r' => true,
            ',' => in_list,
            '%' => hex(&text.as_bytes()[i + 1..]).is_some(),
            _ => false,
        };
        if reserved {
            out.push_str(&format!("%{:02X}", c as u32));
        } else {
            out.push(c);
        }
    }
    out
}

/// Text input whose percent escapes reach the parser as literal text. Lines are
/// read one at a time, so `inner` stays at a line start between records. `len`
/// counts the original bytes since the last [`Self::take_len`].
pub(crate) struct Percent<R> {
    inner: R,
    line: Vec<u8>,
    spare: Vec<u8>,
    pos: usize,
    len: usize,
}

impl<R: BufRead> Percent<R> {
    /// `inner` must be past the header.
    pub(crate) fn new(inner: R) -> Self {
        Self {
            inner,
            line: Vec::new(),
            spare: Vec::new(),
            pos: 0,
            len: 0,
        }
    }

    /// Bytes of the original input read since the last call.
    #[cfg(feature = "python")]
    pub(crate) fn take_len(&mut self) -> usize {
        std::mem::take(&mut self.len)
    }

    #[cfg(feature = "python")]
    pub(crate) fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Direct access, forgetting an unfinished line.
    #[cfg(feature = "python")]
    pub(crate) fn get_mut(&mut self) -> &mut R {
        self.line.clear();
        (self.pos, self.len) = (0, 0);
        &mut self.inner
    }
}

impl<R: BufRead> BufRead for Percent<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.pos == self.line.len() {
            self.line.clear();
            self.pos = 0;
            if let Err(e) = self.inner.read_until(b'\n', &mut self.line) {
                self.line.clear();
                return Err(e);
            }
            self.len += self.line.len();
            if self.line.contains(&b'%') {
                self.spare.clear();
                hide_escapes(&self.line, &mut self.spare);
                std::mem::swap(&mut self.line, &mut self.spare);
            }
        }
        Ok(&self.line[self.pos..])
    }

    fn consume(&mut self, n: usize) {
        self.pos = (self.pos + n).min(self.line.len());
    }
}

impl<R: BufRead> Read for Percent<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut data = self.fill_buf()?;
        let n = data.read(buf)?;
        self.consume(n);
        Ok(n)
    }
}

// ---------------------------------------------------------------------------
// Reading
// ---------------------------------------------------------------------------

enum Reader {
    Text(vcf::io::Reader<Percent<Box<dyn BufRead>>>),
    Bcf(bcf::io::Reader<bgzf::io::Reader<File>>),
}

/// Drop unusually large text buffers after processing an outlier.
fn release_large(buf: &mut Vec<u8>) {
    if buf.capacity() > 2 << 20 {
        *buf = Vec::new();
    }
}

/// A VCF (plain, gzip or BGZF) or BCF input.
pub(super) struct Input {
    /// Header as declared, for the output.
    pub(super) header: vcf::Header,
    source: vcf::Header,
    reader: Reader,
}

impl Input {
    pub(super) fn open(path: &str) -> io::Result<Self> {
        if path.to_ascii_lowercase().ends_with(".bcf") {
            let mut reader = bcf::io::Reader::new(super::repair::open_bcf(path)?);
            let header = reader.read_header()?;
            return Ok(Self {
                source: super::read_types(header.clone()),
                header,
                reader: Reader::Bcf(reader),
            });
        }
        let mut reader = vcf::io::Reader::new(super::repair::open(Path::new(path))?);
        let header = super::repair::read_header(reader.header_reader())?;
        Ok(Self {
            source: super::vcf_read_header(header.clone()),
            header,
            reader: Reader::Text(vcf::io::Reader::new(Percent::new(reader.into_inner()))),
        })
    }

    /// Rebuild the record parser after a very wide row so its internal
    /// String or Vec is dropped. Keep the underlying decoder and cursor.
    pub(super) fn release_large_buffers(mut self) -> Self {
        self.reader = match self.reader {
            Reader::Text(reader) => {
                let mut percent = reader.into_inner();
                if percent.pos == percent.line.len() {
                    percent = Percent::new(percent.inner);
                }
                Reader::Text(vcf::io::Reader::new(percent))
            }
            Reader::Bcf(reader) => Reader::Bcf(bcf::io::Reader::from(reader.into_inner())),
        };
        self
    }

    /// Read the next record. Returns false at the end of the input.
    pub(super) fn read(&mut self, record: &mut RecordBuf) -> io::Result<bool> {
        let n = match &mut self.reader {
            Reader::Text(r) => r.read_record_buf(&self.source, record)?,
            Reader::Bcf(r) => r.read_record_buf(&self.source, record)?,
        };
        Ok(n != 0)
    }
}

// ---------------------------------------------------------------------------
// Reference span
// ---------------------------------------------------------------------------

/// Last position covered by a record. Like htslib, ignore an INFO/END before
/// POS: some translocation callers store the position of the mate there.
pub(crate) fn variant_end(
    header: &vcf::Header,
    record: &(impl Record + ?Sized),
) -> io::Result<Option<Position>> {
    let Some(start) = record.variant_start().transpose()? else {
        return Ok(None);
    };
    let declared = match record.variant_end(header) {
        // VCF 4.5 derives the end from lengths, but callers still write END
        Ok(end) if header.file_format() >= vcf::header::FileFormat::new(4, 5) => {
            Some(end.max(info_end(header, record).unwrap_or(end)))
        }
        end => end.ok(),
    };
    if let Some(end) = declared.filter(|end| *end >= start) {
        return Ok(Some(end));
    }
    let len = record.reference_bases().len().max(1);
    start
        .checked_add(len - 1)
        .map(Some)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "position overflow"))
}

fn info_end(header: &vcf::Header, record: &(impl Record + ?Sized)) -> Option<Position> {
    match record.info().get(header, "END")?.ok()?? {
        record::info::field::Value::Integer(n) => Position::new(n.try_into().ok()?),
        _ => None,
    }
}

/// Same as [`variant_end`], where a record at position 0, the telomere, covers
/// the first base.
pub(crate) fn indexed_end(
    header: &vcf::Header,
    record: &(impl Record + ?Sized),
) -> io::Result<Position> {
    Ok(match variant_end(header, record)? {
        Some(end) => end,
        None => info_end(header, record).unwrap_or(Position::MIN),
    })
}

/// A record whose span is safe to store in BCF.
struct Spanned<'a>(&'a RecordBuf);

impl Record for Spanned<'_> {
    fn reference_sequence_name<'a, 'h: 'a>(
        &'a self,
        header: &'h vcf::Header,
    ) -> io::Result<&'a str> {
        Record::reference_sequence_name(self.0, header)
    }
    fn variant_start(&self) -> Option<io::Result<Position>> {
        Record::variant_start(self.0)
    }
    fn ids(&self) -> Box<dyn record::Ids + '_> {
        Record::ids(self.0)
    }
    fn reference_bases(&self) -> Box<dyn record::ReferenceBases + '_> {
        Record::reference_bases(self.0)
    }
    fn alternate_bases(&self) -> Box<dyn record::AlternateBases + '_> {
        Record::alternate_bases(self.0)
    }
    fn quality_score(&self) -> Option<io::Result<f32>> {
        Record::quality_score(self.0)
    }
    fn filters(&self) -> Box<dyn record::Filters + '_> {
        Record::filters(self.0)
    }
    fn info(&self) -> Box<dyn record::Info + '_> {
        Record::info(self.0)
    }
    fn samples(&self) -> io::Result<Box<dyn record::Samples + '_>> {
        Record::samples(self.0)
    }
    fn variant_end(&self, header: &vcf::Header) -> io::Result<Position> {
        Ok(match variant_end(header, self.0)? {
            Some(end) => end,
            // The length is counted from position 1, one after the telomere
            None => match info_end(header, self.0) {
                Some(end) => end.checked_add(1).unwrap_or(end),
                None => Record::variant_end(self.0, header).unwrap_or(Position::MIN),
            },
        })
    }
}

// ---------------------------------------------------------------------------
// Writing
// ---------------------------------------------------------------------------

/// noodles stores a missing INFO value (`AC=.`) like a flag, which bcftools
/// prints as `AC`. Store one missing element instead, as htslib does.
fn mark_missing<'a>(header: &vcf::Header, record: &'a RecordBuf) -> Cow<'a, RecordBuf> {
    use vcf::header::record::value::map::info::Type;
    use vcf::variant::record_buf::info::field::{value::Array, Value};
    if record.info().as_ref().values().all(Option::is_some) {
        return Cow::Borrowed(record);
    }
    let mut record = record.clone();
    for (key, value) in record.info_mut().as_mut() {
        if value.is_none() {
            *value = match header.infos().get(key).map(|d| d.ty()) {
                Some(Type::Integer) => Some(Value::Array(Array::Integer(vec![None]))),
                Some(Type::Float) => Some(Value::Array(Array::Float(vec![None]))),
                Some(Type::String | Type::Character) => Some(Value::String(".".into())),
                Some(Type::Flag) | None => None,
            };
        }
    }
    Cow::Owned(record)
}

pub(crate) struct Text<W> {
    inner: W,
    row: vcf::io::Writer<Vec<u8>>,
    line: Vec<u8>,
}

impl<W: Write> Text<W> {
    fn new(inner: W) -> Self {
        Self {
            inner,
            row: vcf::io::Writer::new(Vec::new()),
            line: Vec::new(),
        }
    }

    fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        self.row.get_mut().clear();
        self.row.write_header(header)?;
        self.inner.write_all(self.row.get_ref())
    }

    /// Whole lines only: a record that cannot be encoded leaves no trace.
    fn write_record(&mut self, header: &vcf::Header, record: &RecordBuf) -> io::Result<()> {
        self.row.get_mut().clear();
        self.row.write_variant_record(header, record)?;
        let row = self.row.get_ref();
        if !row.contains(&b'%') {
            return self.inner.write_all(row);
        }
        self.line.clear();
        restore_text(row, &mut self.line);
        self.inner.write_all(&self.line)
    }
}

/// Drop the dictionary numbers read from a BCF. They follow the line order of
/// that file, while the header written here has its own.
fn forget_numbers(header: &mut vcf::Header) {
    let infos = header.infos_mut().values_mut().map(|m| m.idx_mut());
    infos.for_each(|i| *i = None);
    let filters = header.filters_mut().values_mut().map(|m| m.idx_mut());
    filters.for_each(|i| *i = None);
    let formats = header.formats_mut().values_mut().map(|m| m.idx_mut());
    formats.for_each(|i| *i = None);
    let contigs = header.contigs_mut().values_mut().map(|m| m.idx_mut());
    contigs.for_each(|i| *i = None);
}

/// Encode once, without transport compression. The sorter can retain the
/// exact bytes for a record, including the output dictionary's BCF IDs.
#[allow(clippy::large_enum_variant)]
pub(crate) enum Encoder<W> {
    Text(Text<W>),
    Bcf(bcf::io::Writer<W>, vcf::Header),
}

impl<W: Write> Encoder<W> {
    pub(super) fn new(inner: W, format: OutputFormat) -> Self {
        match format {
            OutputFormat::Vcf | OutputFormat::VcfGz => Self::Text(Text::new(inner)),
            OutputFormat::Bcf => Self::Bcf(bcf::io::Writer::from(inner), vcf::Header::default()),
        }
    }

    pub(super) fn get_mut(&mut self) -> &mut W {
        match self {
            Self::Text(w) => &mut w.inner,
            Self::Bcf(w, _) => w.get_mut(),
        }
    }

    fn into_inner(self) -> W {
        match self {
            Self::Text(w) => w.inner,
            Self::Bcf(w, _) => w.into_inner(),
        }
    }

    pub(super) fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        match self {
            Self::Text(w) => w.write_header(header),
            Self::Bcf(w, types) => {
                *types = super::read_types(header.clone());
                forget_numbers(types);
                let mut header = header.clone();
                forget_numbers(&mut header);
                w.write_header(&header)
            }
        }
    }

    pub(super) fn write_record(
        &mut self,
        header: &vcf::Header,
        record: &RecordBuf,
    ) -> io::Result<()> {
        match self {
            Self::Text(w) => w.write_record(header, record),
            Self::Bcf(w, types) => {
                let marked = mark_missing(types, record);
                w.write_variant_record(types, &Spanned(&marked))
            }
        }
    }
}

impl Encoder<Vec<u8>> {
    pub(super) fn release_large_buffers(&mut self) {
        release_large(self.get_mut());
        if let Self::Text(text) = self {
            release_large(text.row.get_mut());
            release_large(&mut text.line);
        }
    }
}

pub(crate) enum Writer<W: Write> {
    Plain(Encoder<W>),
    Bgzf(Encoder<bgzf::io::Writer<W>>),
}

impl<W: Write> Writer<W> {
    pub(crate) fn new(inner: W, format: OutputFormat) -> Self {
        match format {
            OutputFormat::Vcf => Self::Plain(Encoder::new(inner, format)),
            _ => Self::Bgzf(Encoder::new(bgzf::io::Writer::new(inner), format)),
        }
    }

    pub(crate) fn write_header(&mut self, header: &vcf::Header) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_header(header),
            Self::Bgzf(w) => w.write_header(header),
        }
    }

    pub(crate) fn write_record(
        &mut self,
        header: &vcf::Header,
        record: &RecordBuf,
    ) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_record(header, record),
            Self::Bgzf(w) => w.write_record(header, record),
        }
    }

    #[cfg(feature = "python")]
    pub(crate) fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.get_mut().flush(),
            Self::Bgzf(w) => w.get_mut().flush(),
        }
    }

    pub(crate) fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.into_inner().flush(),
            Self::Bgzf(w) => w.into_inner().finish()?.flush(),
        }
    }
}

/// Never overwrite a destination or leave a stale index next to new data.
pub(crate) fn check_new_output(output: &Path) -> io::Result<()> {
    for suffix in ["", ".tbi", ".csi"] {
        let mut path = output.as_os_str().to_owned();
        path.push(suffix);
        match std::fs::symlink_metadata(path) {
            Err(e) if e.kind() == io::ErrorKind::NotFound => (),
            Err(e) => return Err(e),
            Ok(_) => {
                return Err(io::Error::new(
                    io::ErrorKind::AlreadyExists,
                    "destination or index exists",
                ))
            }
        }
    }
    Ok(())
}

/// Write records, after a header if any, to a file exposed only once complete.
pub(super) fn write_file<T>(
    inputs: &[&str],
    output: &Path,
    format: OutputFormat,
    header: Option<&vcf::Header>,
    records: impl FnOnce(&mut Writer<BufWriter<&mut File>>) -> io::Result<T>,
) -> io::Result<T> {
    for input in inputs {
        crate::common::check_alias(input, output)?;
    }
    crate::common::publish(output, |file| {
        let mut writer = Writer::new(BufWriter::new(file), format);
        if let Some(header) = header {
            writer.write_header(header)?;
        }
        let value = records(&mut writer)?;
        writer.finish()?;
        Ok(value)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n\
        ##INFO=<ID=X,Number=1,Type=String,Description=\"x\">\n\
        ##INFO=<ID=L,Number=.,Type=String,Description=\"l\">\n\
        ##INFO=<ID=C,Number=1,Type=Character,Description=\"c\">\n\
        ##FORMAT=<ID=S,Number=1,Type=String,Description=\"s\">\n\
        ##FORMAT=<ID=K,Number=1,Type=Character,Description=\"k\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\n";

    const ROWS: [&str; 5] = [
        "chr1\t1\ta%3Bb\tA\tC\t.\t.\tX=p.Gly12=\tS:K\t50%:%3b\n",
        "chr1\t2\t.\tA\tC\t.\t.\tX=a%3Bb%2C%zz%;L=a%2Cb,é,100%25;C=%3B\tS:K\ta%3Ab:x\n",
        "chr1\t3\t.\tA\tC\t.\t.\tX=%C3%A9%FF\tS\t%%41,%4%41\n",
        "chr1\t4\t.\tA\tC\t.\t.\t.\tS\t.\n",
        "chr1\t5\t.\tA\t<DEL>\t.\t.\tX=%2E;END=9\tS\tb=c\n",
    ];

    fn copy(path: &Path, output: &Path, format: OutputFormat) -> io::Result<()> {
        let mut input = Input::open(&path.to_string_lossy())?;
        let header = input.header.clone();
        write_file(&[], output, format, Some(&header), |writer| {
            let mut record = RecordBuf::default();
            while input.read(&mut record)? {
                writer.write_record(&header, &record)?;
            }
            Ok(())
        })
    }

    #[test]
    fn values_keep_their_text() -> io::Result<()> {
        let dir = tempfile::tempdir()?;
        let source = dir.path().join("in.vcf");
        // END needs a definition to be stored in BCF.
        let header = HEADER.replace(
            "#CHROM",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n#CHROM",
        );
        std::fs::write(&source, header + &ROWS.concat())?;
        for (name, format) in [
            ("out.vcf", OutputFormat::Vcf),
            ("out.vcf.gz", OutputFormat::VcfGz),
            ("out.bcf", OutputFormat::Bcf),
        ] {
            let middle = dir.path().join(name);
            let back = dir.path().join("back.vcf");
            copy(&source, &middle, format)?;
            copy(&middle, &back, OutputFormat::Vcf)?;
            let text = std::fs::read_to_string(&back)?;
            let rows: Vec<_> = text
                .split_inclusive('\n')
                .filter(|l| !l.starts_with('#'))
                .collect();
            assert_eq!(rows, ROWS, "{name}");
        }
        Ok(())
    }

    #[test]
    fn end_before_pos_uses_the_reference_length() -> io::Result<()> {
        let dir = tempfile::tempdir()?;
        let source = dir.path().join("in.vcf");
        let header = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n\
            ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        std::fs::write(
            &source,
            format!("{header}chr1\t50\t.\tACG\t<TRA>\t.\t.\tEND=7\n"),
        )?;
        let bcf = dir.path().join("out.bcf");
        copy(&source, &bcf, OutputFormat::Bcf)?;
        for path in [&source, &bcf] {
            let mut input = Input::open(&path.to_string_lossy())?;
            let mut record = RecordBuf::default();
            assert!(input.read(&mut record)?);
            let end = variant_end(&input.header, &record)?;
            assert_eq!(end.map(usize::from), Some(52));
        }
        Ok(())
    }
}

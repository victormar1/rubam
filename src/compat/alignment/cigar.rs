//! `AlignedSegment`: what is computed from the CIGAR and the `MD` tag.

use super::segment::AlignedSegment;
use crate::{
    compat::convert::{c_int, Truth},
    hts::{
        bam::{consumes, find_aux, Record, FUNMAP},
        sam::{self, int_value, BASES},
    },
};
use pyo3::{
    exceptions::{PyAssertionError, PyIndexError, PyOverflowError, PyTypeError, PyValueError},
    intern,
    prelude::*,
    sync::PyOnceLock,
    types::{PyBytes, PyInt, PyList, PyString, PyTuple},
};

const INS: u32 = 1;
const DEL: u32 = 2;
const REF_SKIP: u32 = 3;
const SOFT_CLIP: u32 = 4;
const HARD_CLIP: u32 = 5;
const PAD: u32 = 6;

fn is_match(op: u32) -> bool {
    matches!(op, 0 | 7 | 8)
}

/// Operation and length of each element.
fn operations(record: &Record) -> impl Iterator<Item = (u32, u32)> + '_ {
    record.cigar().map(|op| (op & 0xf, op >> 4))
}

/// Bases of the sequence and of the deletions in the order of the alignment, with
/// the reference of the `MD` tag: insertions and mismatches in lower case.
fn alignment_sequence(segment: &AlignedSegment) -> PyResult<Vec<u8>> {
    let record = &segment.record;
    let error = |text: &str| Err(PyValueError::new_err(text.to_owned()));
    let Some((start, end)) = find_aux(record.aux(), *b"MD") else {
        return error("MD tag not present");
    };
    let md = &record.aux()[start + 2..end];
    if record.l_seq == 0 {
        return error("SEQ field not present");
    }
    if record.n_cigar == 0 {
        return error("CIGAR field not present");
    }
    let mut query = segment.query_start()? as usize;
    let length: usize = operations(record)
        .filter(|(op, _)| !matches!(*op, SOFT_CLIP | HARD_CLIP))
        .map(|(_, n)| n as usize)
        .sum();
    if length == 0 {
        return error("could not determine alignment length");
    }

    // Paddings count as bases here: the CIGAR may go past the sequence.
    let packed = record.seq_onwards();
    let base = |i: usize| {
        let pair = packed.get(i / 2).copied().unwrap_or(0);
        BASES[usize::from(if i.is_multiple_of(2) {
            pair >> 4
        } else {
            pair & 0xf
        })]
    };
    let mut out = Vec::new();
    for (op, n) in operations(record) {
        let n = n as usize;
        if is_match(op) {
            out.extend((query..query + n).map(base));
            query += n;
        } else if op == DEL {
            out.extend(std::iter::repeat_n(b'-', n));
        } else if matches!(op, INS | PAD) {
            out.extend((query..query + n).map(|i| base(i) + 32));
            query += n;
        }
    }

    let md = match md[0] {
        b'Z' => &md[1..md.len() - 1],
        // Some programs write a tag of one character as `MD:A:v`.
        b'A' => &md[1..2],
        kind => {
            return Err(PyTypeError::new_err(format!(
                "Tagged field MD:{}:<value> does not have expected type MD:Z",
                char::from(kind)
            )));
        }
    };
    let insertions = out.iter().filter(|c| c.is_ascii_lowercase()).count();
    let described = md_length(md);
    if described + insertions > length {
        return Err(PyAssertionError::new_err(format!(
            "Invalid MD tag: MD length {described} mismatch with CIGAR length {length} and {insertions} insertions"
        )));
    }

    let mut at = 0;
    let skip_insertions = |out: &[u8], at: &mut usize| {
        while out.get(*at).is_some_and(|&c| c >= b'a') {
            *at += 1;
        }
    };
    let mut i = 0;
    let mut matches = 0usize;
    while i <= md.len() {
        let letter = md.get(i).copied();
        i += 1;
        if let Some(digit @ b'0'..=b'9') = letter {
            matches = matches * 10 + usize::from(digit - b'0');
            continue;
        }
        for _ in 0..std::mem::take(&mut matches) {
            skip_insertions(&out, &mut at);
            at += 1;
        }
        skip_insertions(&out, &mut at);
        match letter {
            Some(b'^') => {
                while let Some(deleted @ b'A'..=b'Z') = md.get(i) {
                    if let Some(c) = out.get_mut(at) {
                        *c = *deleted;
                    }
                    at += 1;
                    i += 1;
                }
            }
            Some(letter) => {
                if let Some(c) = out.get_mut(at) {
                    *c = if letter <= b'Z' { letter + 32 } else { letter };
                }
                at += 1;
            }
            None => {}
        }
    }
    out.truncate(at);
    Ok(out)
}

/// Bases of the reference a `MD` tag describes.
fn md_length(md: &[u8]) -> usize {
    let mut length = 0usize;
    let mut matches = 0usize;
    let mut i = 0;
    while let Some(&letter) = md.get(i) {
        i += 1;
        match letter {
            b'0'..=b'9' => {
                matches = matches
                    .saturating_mul(10)
                    .saturating_add(usize::from(letter - b'0'));
                continue;
            }
            b'^' => {
                let deleted = md[i..].iter().take_while(|c| c.is_ascii_uppercase());
                let deleted = deleted.count();
                i += deleted;
                length += deleted;
            }
            _ => length += 1,
        }
        length = length.saturating_add(std::mem::take(&mut matches));
    }
    length.saturating_add(matches)
}

/// Reference covered by the alignment, mismatches in lower case.
fn reference_sequence(segment: &AlignedSegment) -> PyResult<Vec<u8>> {
    let aligned = alignment_sequence(segment)?;
    let mut out = Vec::with_capacity(aligned.len());
    let mut at = 0;
    for (op, n) in operations(&segment.record) {
        let n = n as usize;
        if is_match(op) || op == DEL {
            // The tag may describe less than the CIGAR.
            let end = at + n;
            out.extend_from_slice(&aligned[at.min(aligned.len())..end.min(aligned.len())]);
            out.extend(std::iter::repeat_n(
                0,
                end.saturating_sub(aligned.len().max(at)),
            ));
            at = end;
        } else if matches!(op, INS | PAD) {
            at += n;
        }
    }
    Ok(out)
}

/// The members of `CIGAR_OPS`, by code.
fn operators(py: Python<'_>) -> PyResult<&Vec<Py<PyAny>>> {
    static OPERATORS: PyOnceLock<Vec<Py<PyAny>>> = PyOnceLock::new();
    OPERATORS.get_or_try_init(py, || {
        let module = py.import("rubam.compat.pysam.libcalignedsegment")?;
        let members = module.getattr("CIGAR_OPS")?;
        (0..16)
            .map(|op| Ok(members.call1((op,))?.unbind()))
            .collect()
    })
}

/// `length << 4 | operation`, with the conversions of Python integers.
fn element(pair: &Bound<'_, PyAny>) -> PyResult<u32> {
    let unpacked = |n: usize| {
        PyValueError::new_err(match n {
            0 => "need more than 0 values to unpack",
            1 => "need more than 1 value to unpack",
            _ => "too many values to unpack (expected 2)",
        })
    };
    let (op, length) = match pair.extract::<(Bound<'_, PyAny>, Bound<'_, PyAny>)>() {
        Ok(pair) => pair,
        Err(_) => {
            let items: Vec<_> = pair.try_iter()?.take(3).collect::<PyResult<_>>()?;
            match <[_; 2]>::try_from(items) {
                Ok([op, length]) => (op, length),
                Err(items) => return Err(unpacked(items.len())),
            }
        }
    };
    if op.is_instance_of::<PyInt>() && length.is_instance_of::<PyInt>() {
        if let (Ok(op), Ok(length @ 0..=0xfff_ffff)) =
            (op.extract::<u32>(), length.extract::<u32>())
        {
            return Ok(length << 4 | op);
        }
    }
    c_int(&length.lshift(4)?.bitor(op)?, "uint32_t")
}

impl AlignedSegment {
    /// Whether the positions on the reference have a meaning.
    fn is_placed(&self) -> bool {
        self.record.flag & FUNMAP == 0 && self.record.n_cigar > 0
    }

    fn replace_cigar(&mut self, cigar: &[u32]) -> PyResult<()> {
        let record = self.edit();
        record.set_cigar(cigar)?;
        record.update_bin();
        Ok(())
    }

    /// Calls `f` with the position in the read, on the reference and in the
    /// reference of the `MD` tag, and the operation, for each base in turn.
    fn each_pair(
        &self,
        matches_only: bool,
        mut f: impl FnMut(Option<u32>, Option<u32>, Option<u32>, u32) -> PyResult<()>,
    ) -> PyResult<()> {
        let mut pos = self.record.pos as u32;
        let mut query = 0u32;
        let mut index = 0u32;
        for (op, n) in operations(&self.record) {
            let positions = pos..pos.wrapping_add(n);
            if is_match(op) {
                for i in positions.clone() {
                    f(Some(query), Some(i), Some(index), op)?;
                    index += 1;
                    query += 1;
                }
                pos = positions.end;
            } else if matches!(op, INS | SOFT_CLIP | PAD) {
                if !matches_only {
                    for _ in positions {
                        f(Some(query), None, None, op)?;
                        query += 1;
                    }
                } else {
                    query = query.wrapping_add(n);
                }
            } else if op == DEL {
                if !matches_only {
                    for i in positions.clone() {
                        f(None, Some(i), Some(index), op)?;
                        index += 1;
                    }
                } else {
                    index = index.wrapping_add(n);
                }
                pos = positions.end;
            } else if op == REF_SKIP {
                if !matches_only {
                    for i in positions.clone() {
                        f(None, Some(i), None, op)?;
                    }
                }
                pos = positions.end;
            }
        }
        Ok(())
    }
}

#[pymethods]
impl AlignedSegment {
    /// the :term:`cigar` alignment as a string.
    ///
    /// The cigar string is a string of alternating integers
    /// and characters denoting the length and the type of
    /// an operation.
    ///
    /// .. note::
    ///     The order length,operation is specified in the
    ///     SAM format. It is different from the order of
    ///     the :attr:`cigar` property.
    ///
    /// Returns None if not present.
    ///
    /// To unset the cigarstring, assign None or the
    /// empty string.
    #[getter]
    pub(super) fn cigarstring<'py>(
        &self,
        py: Python<'py>,
    ) -> PyResult<Option<Bound<'py, PyString>>> {
        if self.record.n_cigar == 0 {
            return Ok(None);
        }
        let mut text = Vec::with_capacity(4 * self.record.n_cigar as usize);
        sam::push_cigar(&mut text, &self.record);
        PyString::from_bytes(py, &text).map(Some)
    }

    #[setter]
    fn set_cigarstring(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        if value.is_none() || value.len()? == 0 || value.eq(intern!(value.py(), "*"))? {
            return self.replace_cigar(&[]);
        }
        let text = value.cast::<PyString>().map_err(|_| {
            PyTypeError::new_err(if value.is_instance_of::<PyBytes>() {
                "cannot use a string pattern on a bytes-like object"
            } else {
                "expected string or bytes-like object"
            })
        })?;
        let text = text.to_cow()?;
        let mut cigar = Vec::new();
        // What is not a number followed by an operation is ignored.
        let mut length: Option<u64> = None;
        for letter in text.bytes() {
            if letter.is_ascii_digit() {
                let digit = u64::from(letter - b'0');
                let number = length.unwrap_or(0).saturating_mul(10);
                length = Some(number.saturating_add(digit));
            } else if let (Some(length), Some(op)) = (length.take(), sam::cigar_code(letter)) {
                if length >> 28 != 0 {
                    return Err(PyOverflowError::new_err(
                        "value too large to convert to uint32_t",
                    ));
                }
                cigar.push((length as u32) << 4 | op);
            }
        }
        self.replace_cigar(&cigar)
    }

    /// the :term:`cigar` alignment. The alignment
    /// is returned as a list of tuples of (operation, length).
    ///
    /// If the alignment is not present, None is returned.
    ///
    /// The operations are:
    ///
    /// +-----+--------------------------+-----+
    /// |M    |pysam.CIGAR_OPS.CMATCH    |0    |
    /// +-----+--------------------------+-----+
    /// |I    |pysam.CIGAR_OPS.CINS      |1    |
    /// +-----+--------------------------+-----+
    /// |D    |pysam.CIGAR_OPS.CDEL      |2    |
    /// +-----+--------------------------+-----+
    /// |N    |pysam.CIGAR_OPS.CREF_SKIP |3    |
    /// +-----+--------------------------+-----+
    /// |S    |pysam.CIGAR_OPS.CSOFT_CLIP|4    |
    /// +-----+--------------------------+-----+
    /// |H    |pysam.CIGAR_OPS.CHARD_CLIP|5    |
    /// +-----+--------------------------+-----+
    /// |P    |pysam.CIGAR_OPS.CPAD      |6    |
    /// +-----+--------------------------+-----+
    /// |=    |pysam.CIGAR_OPS.CEQUAL    |7    |
    /// +-----+--------------------------+-----+
    /// |X    |pysam.CIGAR_OPS.CDIFF     |8    |
    /// +-----+--------------------------+-----+
    /// |B    |pysam.CIGAR_OPS.CBACK     |9    |
    /// +-----+--------------------------+-----+
    ///
    /// .. note::
    ///     The output is a list of (operation, length) tuples, such as
    ///     ``[(0, 30)]``.
    ///     This is different from the SAM specification and
    ///     the :attr:`cigarstring` property, which uses a
    ///     (length, operation) order, for example: ``30M``.
    ///
    /// To unset the cigar property, assign an empty list
    /// or None.
    #[getter]
    pub(super) fn cigartuples<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyList>>> {
        if self.record.n_cigar == 0 {
            return Ok(None);
        }
        let pairs: Vec<_> = operations(&self.record).collect();
        PyList::new(py, pairs).map(Some)
    }

    #[setter]
    pub(super) fn set_cigartuples(
        slf: &Bound<'_, Self>,
        values: &Bound<'_, PyAny>,
    ) -> PyResult<()> {
        let mut cigar = Vec::new();
        if !values.is_none() {
            cigar.reserve(values.len()?);
            for pair in values.try_iter()? {
                cigar.push(element(&pair?)?);
            }
        }
        slf.try_borrow_mut()?.replace_cigar(&cigar)
    }

    /// aligned reference position of the read on the reference genome.
    ///
    /// reference_end points to one past the last aligned residue.
    /// Returns None if not available (read is unmapped or no cigar
    /// alignment present).
    #[getter]
    pub(super) fn reference_end(&self) -> Option<i64> {
        self.is_placed().then(|| self.record.end())
    }

    /// aligned length of the read on the reference genome.
    ///
    /// This is equal to `reference_end - reference_start`.
    /// Returns None if not available.
    #[getter]
    pub(super) fn reference_length(&self) -> Option<i64> {
        self.is_placed()
            .then(|| self.record.end() - self.record.pos)
    }

    /// a list of reference positions that this read aligns to.
    ///
    /// By default, this method returns the (0-based) positions on the
    /// reference that are within the read's alignment, leaving gaps
    /// corresponding to deletions and other reference skips.
    ///
    /// When *full_length* is True, the returned list is the same length
    /// as the read and additionally includes None values corresponding
    /// to insertions or soft-clipping, i.e., to bases of the read that
    /// are not aligned to a reference position.
    /// (See also :meth:`get_aligned_pairs` which additionally returns
    /// the corresponding positions along the read.)
    #[pyo3(signature = (full_length=Truth(false)), text_signature = "($self, full_length=False)")]
    pub(super) fn get_reference_positions<'py>(
        &self,
        py: Python<'py>,
        full_length: Truth,
    ) -> PyResult<Bound<'py, PyList>> {
        let mut out: Vec<Bound<'py, PyAny>> = Vec::with_capacity(self.record.l_seq as usize);
        let none = py.None().into_bound(py);
        let mut pos = self.record.pos as u32;
        for (op, n) in operations(&self.record) {
            let end = pos.wrapping_add(n);
            if is_match(op) {
                for i in pos..end {
                    out.push(i.into_pyobject(py)?.into_any());
                }
                pos = end;
            } else if matches!(op, DEL | REF_SKIP) {
                pos = end;
            } else if full_length.0 && matches!(op, INS | SOFT_CLIP) {
                out.extend(std::iter::repeat_n(none.clone(), n as usize));
            }
        }
        PyList::new(py, out)
    }

    /// infer query length from CIGAR alignment.
    ///
    /// This method deduces the query length from the CIGAR alignment
    /// but does not include hard-clipped bases.
    ///
    /// Returns None if CIGAR alignment is not present.
    ///
    /// If *always* is set to True, `infer_read_length` is used instead.
    /// This is deprecated and only present for backward compatibility.
    #[pyo3(signature = (always=Truth(false)), text_signature = "($self, always=False)")]
    pub(super) fn infer_query_length(&self, always: Truth) -> Option<i64> {
        if always.0 {
            return self.infer_read_length();
        }
        (self.record.n_cigar > 0).then(|| self.record.cigar_lengths().0)
    }

    /// infer read length from CIGAR alignment.
    ///
    /// This method deduces the read length from the CIGAR alignment
    /// including hard-clipped bases.
    ///
    /// Returns None if CIGAR alignment is not present.
    fn infer_read_length(&self) -> Option<i64> {
        let lengths = operations(&self.record)
            .filter(|&(op, _)| op == HARD_CLIP || consumes(op).0)
            .map(|(_, n)| i64::from(n));
        (self.record.n_cigar > 0).then(|| lengths.sum())
    }

    /// return the reference sequence in the region that is covered by the
    /// alignment of the read to the reference.
    ///
    /// This method requires the MD tag to be set.
    fn get_reference_sequence<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyString>> {
        PyString::from_bytes(py, &reference_sequence(self)?)
    }

    /// a list of aligned read (query) and reference positions.
    ///
    /// Each item in the returned list is a tuple consisting of
    /// the 0-based offset from the start of the read sequence
    /// followed by the 0-based reference position.
    ///
    /// For inserts, deletions, skipping either query or reference
    /// position may be None.
    ///
    /// For padding in the reference, the reference position will
    /// always be None.
    ///
    /// Parameters
    /// ----------
    ///
    /// matches_only : bool
    ///   If True, only matched bases are returned --- no None on either
    ///   side.
    /// with_seq : bool
    ///   If True, return a third element in the tuple containing the
    ///   reference sequence. For CIGAR 'P' (padding in the reference)
    ///   operations, the third tuple element will be None. Substitutions
    ///   are lower-case. This option requires an MD tag to be present.
    /// with_cigar : bool
    ///   If True, return an extra element in the tuple containing the
    ///   CIGAR operator corresponding to this position tuple.
    ///
    /// Returns
    /// -------
    ///
    /// aligned_pairs : list of tuples
    #[pyo3(signature = (matches_only=Truth(false), with_seq=Truth(false), with_cigar=Truth(false)), text_signature = "($self, matches_only=False, with_seq=False, with_cigar=False)")]
    pub(super) fn get_aligned_pairs<'py>(
        &self,
        py: Python<'py>,
        matches_only: Truth,
        with_seq: Truth,
        with_cigar: Truth,
    ) -> PyResult<Bound<'py, PyList>> {
        let mut out: Vec<Bound<'py, PyTuple>> = Vec::with_capacity(self.record.l_seq as usize);
        if !with_seq.0 && !with_cigar.0 {
            self.each_pair(matches_only.0, |query, position, _, _| {
                out.push((query, position).into_pyobject(py)?);
                Ok(())
            })?;
            return PyList::new(py, out);
        }
        let reference = match with_seq.0 {
            true => Some(reference_sequence(self)?),
            false => None,
        };
        let operators = match with_cigar.0 {
            true => Some(operators(py)?),
            false => None,
        };
        let none = py.None().into_bound(py);
        let mut letters: Vec<Option<Bound<'py, PyAny>>> = vec![None; 256];
        self.each_pair(matches_only.0, |query, position, base, op| {
            let base = match (&reference, base) {
                (Some(reference), Some(i)) => {
                    let letter = *reference
                        .get(i as usize)
                        .ok_or_else(|| PyIndexError::new_err("string index out of range"))?;
                    let known = &mut letters[usize::from(letter)];
                    match known {
                        Some(known) => known.clone(),
                        None => known
                            .insert(char::from(letter).into_pyobject(py)?.into_any())
                            .clone(),
                    }
                }
                _ => none.clone(),
            };
            let op = operators.map(|all| all[op as usize].bind(py));
            out.push(match (reference.is_some(), op) {
                (_, None) => (query, position, base).into_pyobject(py)?,
                (false, Some(op)) => (query, position, op).into_pyobject(py)?,
                (true, Some(op)) => (query, position, base, op).into_pyobject(py)?,
            });
            Ok(())
        })?;
        PyList::new(py, out)
    }

    /// a list of start and end positions of
    /// aligned gapless blocks.
    ///
    /// The start and end positions are in genomic
    /// coordinates.
    ///
    /// Blocks are not normalized, i.e. two blocks
    /// might be directly adjacent. This happens if
    /// the two blocks are separated by an insertion
    /// in the read.
    pub(super) fn get_blocks<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let mut out = Vec::new();
        let mut pos = self.record.pos as u32;
        for (op, n) in operations(&self.record) {
            let end = pos.wrapping_add(n);
            if is_match(op) {
                out.push((pos, end));
            }
            if consumes(op).1 {
                pos = end;
            }
        }
        PyList::new(py, out)
    }

    /// return number of aligned bases of read overlapping the interval
    /// *start* and *end* on the reference sequence.
    ///
    /// Return None if cigar alignment is not available.
    pub(super) fn get_overlap(
        &self,
        start: &Bound<'_, PyAny>,
        end: &Bound<'_, PyAny>,
    ) -> PyResult<Option<u32>> {
        let start = i64::from(c_int::<u32>(start, "uint32_t")?);
        let end = i64::from(c_int::<u32>(end, "uint32_t")?);
        if self.record.n_cigar == 0 {
            return Ok(None);
        }
        let mut overlap = 0u32;
        let mut pos = i64::from(self.record.pos as u32);
        let too_large =
            |kind: &str| PyOverflowError::new_err(format!("value too large to convert to {kind}"));
        for (op, n) in operations(&self.record) {
            let next = pos + i64::from(n);
            if is_match(op) {
                let common = next.min(end) - pos.max(start);
                let common = i32::try_from(common).map_err(|_| too_large("int"))?;
                overlap = overlap.wrapping_add(common.max(0) as u32);
            }
            if consumes(op).1 {
                pos = i64::from(u32::try_from(next).map_err(|_| too_large("uint32_t"))?);
            }
        }
        Ok(Some(overlap))
    }

    /// summary of operations in cigar string.
    ///
    /// The output order in the array is "MIDNSHP=X" followed by a
    /// field for the NM tag. If the NM tag is not present, this
    /// field will always be 0. (Accessing this field via index -1
    /// avoids changes if more CIGAR operators are added in future.)
    ///
    /// +-----+--------------------------+--------+
    /// |M    |pysam.CIGAR_OPS.CMATCH    |0       |
    /// +-----+--------------------------+--------+
    /// |I    |pysam.CIGAR_OPS.CINS      |1       |
    /// +-----+--------------------------+--------+
    /// |D    |pysam.CIGAR_OPS.CDEL      |2       |
    /// +-----+--------------------------+--------+
    /// |N    |pysam.CIGAR_OPS.CREF_SKIP |3       |
    /// +-----+--------------------------+--------+
    /// |S    |pysam.CIGAR_OPS.CSOFT_CLIP|4       |
    /// +-----+--------------------------+--------+
    /// |H    |pysam.CIGAR_OPS.CHARD_CLIP|5       |
    /// +-----+--------------------------+--------+
    /// |P    |pysam.CIGAR_OPS.CPAD      |6       |
    /// +-----+--------------------------+--------+
    /// |=    |pysam.CIGAR_OPS.CEQUAL    |7       |
    /// +-----+--------------------------+--------+
    /// |X    |pysam.CIGAR_OPS.CDIFF     |8       |
    /// +-----+--------------------------+--------+
    /// |B    |pysam.CIGAR_OPS.CBACK     |9       |
    /// +-----+--------------------------+--------+
    /// |NM   |NM tag                    |10 or -1|
    /// +-----+--------------------------+--------+
    ///
    /// If no cigar string is present, empty arrays will be returned.
    ///
    /// Returns:
    ///     arrays :
    ///         two arrays. The first contains the nucleotide counts within
    ///         each cigar operation, the second contains the number of blocks
    ///         for each cigar operation.
    fn get_cigar_stats<'py>(
        &self,
        py: Python<'py>,
    ) -> PyResult<(Bound<'py, PyAny>, Bound<'py, PyAny>)> {
        const FIELDS: usize = 11;
        let mut bases = [0u32; FIELDS];
        let mut blocks = [0u32; FIELDS];
        for (op, n) in operations(&self.record) {
            let op = op as usize;
            if op >= FIELDS {
                return Err(PyIndexError::new_err(
                    "Out of bounds on buffer access (axis 0)",
                ));
            }
            bases[op] = bases[op].wrapping_add(n);
            blocks[op] += 1;
        }
        let aux = self.record.aux();
        if let Some((start, _)) = find_aux(aux, *b"NM") {
            let edits = int_value(aux[start + 2], &aux[start + 3..]).unwrap_or(0);
            bases[FIELDS - 1] = edits as u32;
        }
        let array = |counts: [u32; FIELDS]| {
            crate::compat::convert::array(py, b'I', &counts.map(u32::to_ne_bytes).concat())
        };
        Ok((array(bases)?, array(blocks)?))
    }
}

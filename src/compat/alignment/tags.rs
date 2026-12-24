//! `AlignedSegment`: optional tags.

use super::segment::AlignedSegment;
use crate::{
    compat::convert::{array, array_type, c_int, force_bytes, to_bytes, to_text, Truth},
    hts::{
        bam::{aux_size, find_aux},
        sam::int_value,
    },
};
use pyo3::{
    exceptions::{PyIndexError, PyKeyError, PyOverflowError, PyTypeError, PyValueError},
    prelude::*,
    sync::PyOnceLock,
    types::{PyBytes, PyFloat, PyInt, PyList, PyString, PyTuple},
};

/// Type codes of htslib and of Python's arrays, in the same order.
const TYPES: &[u8; 7] = b"cCsSiIf";
const ARRAY_TYPES: &[u8; 7] = b"bBhHiIf";

/// Format of `struct` and size of each type a list may have.
fn layout(kind: u8) -> Option<(&'static str, usize)> {
    Some(match kind {
        b'c' => ("b", 1),
        b'C' => ("B", 1),
        b's' => ("h", 2),
        b'S' => ("H", 2),
        b'i' => ("i", 4),
        b'I' => ("I", 4),
        b'f' => ("f", 4),
        b'd' => ("d", 8),
        b'A' | b'a' => ("c", 1),
        _ => return None,
    })
}

fn invalid_type(kind: u8) -> PyErr {
    PyValueError::new_err(format!("invalid value type '{}'", char::from(kind)))
}

/// First two bytes of a tag name.
fn name_of(tag: &Bound<'_, PyAny>) -> PyResult<[u8; 2]> {
    let tag = force_bytes(tag)?;
    let tag = tag.ok_or_else(|| PyTypeError::new_err("expected bytes, NoneType found"))?;
    let at = |i: usize| tag.as_bytes().get(i).copied().unwrap_or(0);
    Ok([at(0), at(1)])
}

/// `struct.pack`, little-endian, for its checks and its messages.
///
/// pysam calls it once for all the tags, after its own checks: an error is kept
/// in `failure` until these are done.
fn pack(
    py: Python<'_>,
    format: &str,
    values: Vec<Bound<'_, PyAny>>,
    failure: &mut Option<PyErr>,
) -> PyResult<Vec<u8>> {
    static PACK: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    let format = PyString::new(py, &format!("<{format}")).into_any();
    let arguments = std::iter::once(format).chain(values);
    let arguments = PyTuple::new(py, arguments.collect::<Vec<_>>())?;
    match PACK.import(py, "struct", "pack")?.call1(arguments) {
        Ok(bytes) => Ok(bytes.extract()?),
        Err(error) => {
            failure.get_or_insert(error);
            Ok(Vec::new())
        }
    }
}

/// Value as a number, only to compare it with the bounds of the C types.
fn bound(value: &Bound<'_, PyAny>) -> PyResult<f64> {
    match value.extract::<f64>() {
        Err(e) if e.is_instance_of::<PyOverflowError>(value.py()) => Ok(if value.lt(0)? {
            f64::NEG_INFINITY
        } else {
            f64::INFINITY
        }),
        value => value,
    }
}

/// Smallest type for an integer, None if there is no such type.
fn integer_type(value: &Bound<'_, PyAny>) -> Option<u8> {
    Some(match value.extract::<i64>().ok()? {
        -0x80..=-1 => b'c',
        -0x8000..-0x80 => b's',
        -0x8000_0000..-0x8000 => b'i',
        0..=0xff => b'C',
        0x100..=0xffff => b'S',
        0x1_0000..=0xffff_ffff => b'I',
        _ => return None,
    })
}

/// Type for a value that comes without one.
fn guessed_type(value: &Bound<'_, PyAny>) -> PyResult<Option<u8>> {
    Ok(if value.is_instance_of::<PyInt>() {
        integer_type(value)
    } else if value.is_instance_of::<PyFloat>() {
        Some(b'f')
    } else if value.is_instance_of::<PyString>() || value.is_instance_of::<PyBytes>() {
        Some(b'Z')
    } else if value.is_instance_of::<PyList>()
        || value.is_instance_of::<PyTuple>()
        || value.is_instance(array_type(value.py())?)?
    {
        Some(b'B')
    } else {
        None
    })
}

/// Type of the elements of a list, chosen from its smallest value.
fn list_type(values: &Bound<'_, PyAny>) -> PyResult<u8> {
    static MIN: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    static MAX: PyOnceLock<Py<PyAny>> = PyOnceLock::new();
    let py = values.py();
    let low = MIN.import(py, "builtins", "min")?.call1((values,))?;
    if low.is_exact_instance_of::<PyFloat>() {
        return Ok(b'f');
    }
    if !low.is_exact_instance_of::<PyInt>() {
        let low = if low.is_exact_instance_of::<PyBytes>() {
            low
        } else {
            low.call_method1("encode", ("ascii",))?
        };
        return Ok(if low.len()? == 1 { b'A' } else { b'Z' });
    }
    let high = MAX.import(py, "builtins", "max")?.call1((values,))?;
    let high = bound(&high)?;
    let low = bound(&low)?;
    if low < 0.0 {
        return if low >= -128.0 && high <= 127.0 {
            Ok(b'c')
        } else if low >= -32768.0 && high <= 32767.0 {
            Ok(b's')
        } else if low >= f64::from(i32::MIN) || high <= f64::from(i32::MAX) {
            Ok(b'i')
        } else {
            Err(PyValueError::new_err(
                "at least one signed integer out of range of BAM/SAM specification",
            ))
        };
    }
    if high <= 255.0 {
        Ok(b'C')
    } else if high <= 65535.0 {
        Ok(b'S')
    } else if high <= f64::from(u32::MAX) {
        Ok(b'I')
    } else {
        Err(PyValueError::new_err(
            "at least one integer out of range of BAM/SAM specification",
        ))
    }
}

/// Appends the type and the value of a tag, as `set_tags` stores them.
fn push_value(
    value: &Bound<'_, PyAny>,
    kind: Option<u8>,
    out: &mut Vec<u8>,
    failure: &mut Option<PyErr>,
) -> PyResult<()> {
    let py = value.py();
    let is_list = value.is_exact_instance_of::<PyList>() || value.is_exact_instance_of::<PyTuple>();
    if is_list {
        let kind = kind.map_or_else(|| list_type(value), Ok)?;
        let (format, _) = layout(kind).ok_or_else(|| invalid_type(kind))?;
        let values: Vec<_> = value.try_iter()?.collect::<PyResult<_>>()?;
        out.extend([b'B', kind]);
        out.extend((values.len() as u32).to_le_bytes());
        out.extend(pack(
            py,
            &format!("{}{format}", values.len()),
            values,
            failure,
        )?);
        return Ok(());
    }
    if value.is_instance(array_type(py)?)? {
        let code = value.getattr("typecode")?.extract::<String>()?;
        let kind = match kind {
            Some(kind) => kind,
            None => ARRAY_TYPES
                .iter()
                .position(|c| code.as_bytes() == [*c])
                .map(|i| TYPES[i])
                .ok_or_else(|| PyValueError::new_err(format!("unsupported type code '{code}'")))?,
        };
        let (_, size) = layout(kind).ok_or_else(|| invalid_type(kind))?;
        let count = value.len()?;
        let mut data: Vec<u8> = value.call_method0("tobytes")?.extract()?;
        data.resize(count * size, 0);
        out.extend([b'B', kind]);
        out.extend((count as u32).to_le_bytes());
        out.extend(data);
        return Ok(());
    }
    let kind = match kind {
        Some(kind) => kind,
        None => guessed_type(value)?.ok_or_else(|| {
            let shown = value.str().map(|s| s.to_string()).unwrap_or_default();
            PyValueError::new_err(format!("could not deduce typecode for value {shown}"))
        })?,
    };
    match kind {
        b'Z' | b'H' => {
            let text = force_bytes(value)?
                .ok_or_else(|| PyTypeError::new_err("object of type 'NoneType' has no len()"))?;
            out.push(kind);
            out.extend_from_slice(text.as_bytes());
            out.push(0);
        }
        b'A' | b'a' => {
            out.push(b'A');
            let text = to_bytes(value)?.unwrap_or_default();
            out.extend(pack(
                py,
                "c",
                vec![PyBytes::new(py, &text).into_any()],
                failure,
            )?);
        }
        _ => {
            let (format, _) = layout(kind).ok_or_else(|| invalid_type(kind))?;
            out.push(kind);
            out.extend(pack(py, format, vec![value.clone()], failure)?);
        }
    }
    Ok(())
}

/// The value of a tag, from the bytes that follow its type.
fn read_value<'py>(py: Python<'py>, kind: u8, value: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    Ok(match kind {
        b'Z' | b'H' => to_text(py, value.strip_suffix(b"\0").unwrap_or(value))?.into_any(),
        b'f' => {
            let v = f32::from_le_bytes([value[0], value[1], value[2], value[3]]);
            f64::from(v).into_pyobject(py)?.into_any()
        }
        b'd' => {
            let mut bytes = [0; 8];
            bytes.copy_from_slice(&value[..8]);
            f64::from_le_bytes(bytes).into_pyobject(py)?.into_any()
        }
        b'A' if value[0].is_ascii() => char::from(value[0]).into_pyobject(py)?.into_any(),
        b'A' => return Err(PyOverflowError::new_err("%c arg not in range(0x110000)")),
        b'B' => {
            let code = TYPES.iter().position(|&c| c == value[0]);
            let code = code.map_or(0, |i| ARRAY_TYPES[i]);
            array(py, code, &value[5..])?
        }
        _ => int_value(kind, value)
            .unwrap_or(0)
            .into_pyobject(py)?
            .into_any(),
    })
}

impl AlignedSegment {
    /// Appends a tag to the record.
    fn append_tag(slf: &Bound<'_, Self>, name: [u8; 2], value: &[u8]) -> PyResult<()> {
        let mut segment = slf.try_borrow_mut()?;
        let data = &mut segment.edit().data;
        data.reserve(value.len() + 2);
        data.extend(name);
        data.extend_from_slice(value);
        Ok(())
    }

    pub(super) fn tag_list<'py>(
        &self,
        py: Python<'py>,
        with_value_type: bool,
    ) -> PyResult<Bound<'py, PyList>> {
        let mut aux = self.record.aux();
        let mut out = Vec::new();
        while aux.len() >= 3 {
            let (name, kind) = (&aux[..2], aux[2]);
            let size = aux_size(kind, &aux[3..]).ok_or_else(|| {
                if kind == b'B' {
                    PyValueError::new_err("bad typecode")
                } else {
                    PyKeyError::new_err(format!("unknown type '{}'", char::from(kind)))
                }
            })?;
            let value = &aux[3..3 + size];
            let value = match (kind, int_value(kind, value)) {
                // As pysam, which reads all the integers of 32 bits as signed.
                (b'I', Some(v)) => (v as i32).into_pyobject(py)?.into_any(),
                _ => read_value(py, kind, value)?,
            };
            let size_of_name = name.iter().position(|&c| c == 0).unwrap_or(2);
            let name = to_text(py, &name[..size_of_name])?;
            out.push(if with_value_type {
                (name, value, char::from(kind)).into_pyobject(py)?
            } else {
                (name, value).into_pyobject(py)?
            });
            aux = &aux[3 + size..];
        }
        PyList::new(py, out)
    }
}

#[pymethods]
impl AlignedSegment {
    /// sets a particular field *tag* to *value* in the optional alignment
    /// section.
    ///
    /// *value_type* describes the type of *value* that is to entered
    /// into the alignment record. It can be set explicitly to one of
    /// the valid one-letter type codes. If unset, an appropriate type
    /// will be chosen automatically based on the python type of
    /// *value*.
    ///
    /// An existing value of the same *tag* will be overwritten unless
    /// *replace* is set to False. This is usually not recommended as a
    /// tag may only appear once in the optional alignment section.
    ///
    /// If *value* is `None`, the tag will be deleted.
    ///
    /// This method accepts valid SAM specification value types, which
    /// are::
    ///
    ///    A: printable char
    ///    i: signed int
    ///    f: float
    ///    Z: printable string
    ///    H: Byte array in hex format
    ///    B: Integer or numeric array
    ///
    /// Additionally, it will accept the integer BAM types ('cCsSI')
    ///
    /// For htslib compatibility, 'a' is synonymous with 'A' and the
    /// method accepts a 'd' type code for a double precision float.
    ///
    /// When deducing the type code by the python type of *value*, the
    /// following mapping is applied::
    ///
    ///     i: python int
    ///     f: python float
    ///     Z: python str or bytes
    ///     B: python array.array, list or tuple
    ///
    /// Note that a single character string will be output as 'Z' and
    /// not 'A' as the former is the more general type.
    #[pyo3(signature = (tag, value, value_type=None, replace=Truth(true)), text_signature = "($self, tag, value, value_type=None, replace=True)")]
    pub(super) fn set_tag(
        slf: &Bound<'_, Self>,
        tag: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
        value_type: Option<&Bound<'_, PyAny>>,
        replace: Truth,
    ) -> PyResult<()> {
        if tag.len()? != 2 {
            return Err(PyValueError::new_err(format!(
                "Invalid tag: {}",
                tag.str()?
            )));
        }
        let name = name_of(tag)?;
        if replace.0 {
            let mut segment = slf.try_borrow_mut()?;
            let found = find_aux(segment.record.aux(), name);
            if let Some((start, end)) = found {
                let record = segment.edit();
                let base = record.data.len() - record.aux().len();
                record.data.drain(base + start..base + end);
            }
        }
        if value.is_none() {
            return Ok(());
        }
        let kind = match value_type {
            None => guessed_type(value)?,
            Some(kind) => {
                let kind = kind.cast::<PyString>().map_err(|_| {
                    PyTypeError::new_err("'in <string>' requires string as left operand")
                })?;
                let kind = kind.to_cow()?;
                if "aAsSIcCZidfH".contains(&*kind) {
                    let first = kind.bytes().next();
                    Some(first.ok_or_else(|| PyIndexError::new_err("string index out of range"))?)
                } else {
                    None
                }
            }
        };
        let kind = kind.ok_or_else(|| -> PyErr {
            let shown = |v: &Bound<'_, PyAny>| v.str().map(|s| s.to_string());
            let shown_type = value_type.map_or(Ok("None".into()), shown);
            PyValueError::new_err(format!(
                "can't guess type or invalid type code specified: {} {}",
                shown(value).unwrap_or_default(),
                shown_type.unwrap_or_default()
            ))
        })?;
        let mut out = Vec::with_capacity(16);
        out.push(kind);
        match kind {
            b'Z' | b'H' => {
                if let Some(text) = force_bytes(value)? {
                    out.extend_from_slice(text.as_bytes());
                }
                out.push(0);
            }
            b'A' | b'a' => {
                let text = force_bytes(value)?;
                let letter = text.and_then(|text| text.as_bytes().first().copied());
                out[0] = b'A';
                out.push(letter.unwrap_or(0));
            }
            b'i' => out.extend(c_int::<i32>(value, "int32_t")?.to_le_bytes()),
            b'I' => out.extend(c_int::<u32>(value, "uint32_t")?.to_le_bytes()),
            b's' => out.extend(c_int::<i16>(value, "int16_t")?.to_le_bytes()),
            b'S' => out.extend(c_int::<u16>(value, "uint16_t")?.to_le_bytes()),
            b'c' => out.extend(c_int::<i8>(value, "int8_t")?.to_le_bytes()),
            b'C' => out.push(c_int(value, "uint8_t")?),
            b'f' => out.extend((value.extract::<f64>()? as f32).to_le_bytes()),
            b'd' => out.extend(value.extract::<f64>()?.to_le_bytes()),
            _ => {
                out.clear();
                let mut failure = None;
                push_value(value, None, &mut out, &mut failure)?;
                failure.map_or(Ok(()), Err)?;
            }
        }
        Self::append_tag(slf, name, &out)
    }

    /// returns true if the optional alignment section
    /// contains a given *tag*.
    fn has_tag(&self, tag: &Bound<'_, PyAny>) -> PyResult<bool> {
        Ok(find_aux(self.record.aux(), name_of(tag)?).is_some())
    }

    /// retrieves data from the optional alignment section
    /// given a two-letter *tag* denoting the field.
    ///
    /// The returned value is cast into an appropriate python type.
    ///
    /// This method is the fastest way to access the optional
    /// alignment section if only few tags need to be retrieved.
    ///
    /// Possible value types are "AcCsSiIfZHB" (see BAM format
    /// specification) as well as additional value type 'd' as
    /// implemented in htslib.
    ///
    /// Parameters
    /// ----------
    /// tag : str
    ///     Data tag.
    ///
    /// with_value_type : Optional[bool]
    ///     If set to True, the return value is a tuple of (tag value, type code).
    ///     (default False)
    ///
    /// Returns
    /// -------
    /// Any or tuple(Any, str)
    ///     A python object with the value of the `tag`. The type of the
    ///     object depends on the data type in the data record.
    ///
    /// Raises
    /// ------
    /// KeyError
    ///     If `tag` is not present, a KeyError is raised.
    #[pyo3(signature = (tag, with_value_type=Truth(false)), text_signature = "($self, tag, with_value_type=False)")]
    pub(super) fn get_tag<'py>(
        &self,
        tag: &Bound<'py, PyAny>,
        with_value_type: Truth,
    ) -> PyResult<Bound<'py, PyAny>> {
        let py = tag.py();
        let aux = self.record.aux();
        let Some((start, end)) = find_aux(aux, name_of(tag)?) else {
            return Err(PyKeyError::new_err(format!(
                "tag '{}' not present",
                tag.str()?
            )));
        };
        let (kind, value) = (aux[start + 2], &aux[start + 3..end]);
        let object = read_value(py, kind, value)?;
        if !with_value_type.0 {
            return Ok(object);
        }
        let mut name = String::from(char::from(kind));
        if kind == b'B' {
            name.push(char::from(value[0]));
        }
        Ok((object, name).into_pyobject(py)?.into_any())
    }

    /// the fields in the optional alignment section.
    ///
    /// Returns a list of all fields in the optional
    /// alignment section. Values are converted to appropriate python
    /// values. For example: ``[(NM, 2), (RG, "GJP00TM04")]``
    ///
    /// If *with_value_type* is set, the value type as encode in
    /// the AlignedSegment record will be returned as well:
    ///
    /// [(NM, 2, "i"), (RG, "GJP00TM04", "Z")]
    ///
    /// This method will convert all values in the optional alignment
    /// section. When getting only one or few tags, please see
    /// :meth:`get_tag` for a quicker way to achieve this.
    #[pyo3(signature = (with_value_type=Truth(false)), text_signature = "($self, with_value_type=False)")]
    fn get_tags<'py>(
        &self,
        py: Python<'py>,
        with_value_type: Truth,
    ) -> PyResult<Bound<'py, PyList>> {
        self.tag_list(py, with_value_type.0)
    }

    /// sets the fields in the optional alignment section with
    /// a list of (tag, value) tuples.
    ///
    /// The value type of the values is determined from the
    /// python type. Optionally, a type may be given explicitly as
    /// a third value in the tuple, For example:
    ///
    /// x.set_tags([(NM, 2, "i"), (RG, "GJP00TM04", "Z")]
    ///
    /// This method will not enforce the rule that the same tag may appear
    /// only once in the optional alignment section.
    pub(super) fn set_tags(slf: &Bound<'_, Self>, tags: &Bound<'_, PyAny>) -> PyResult<()> {
        let mut aux = Vec::new();
        let mut failure = None;
        if !tags.is_none() && tags.len()? > 0 {
            for tag in tags.try_iter()? {
                let tag = tag?;
                if !matches!(tag.len()?, 2 | 3) {
                    return Err(PyValueError::new_err(format!(
                        "malformatted tag: {}",
                        tag.str()?
                    )));
                }
                let fields: Vec<_> = tag.try_iter()?.collect::<PyResult<_>>()?;
                let kind =
                    match fields.get(2).filter(|kind| !kind.is_none()) {
                        None => None,
                        Some(kind) => {
                            let kind = to_bytes(kind)?.unwrap_or_default();
                            let first = kind.first().copied();
                            Some(first.ok_or_else(|| {
                                PyIndexError::new_err("string index out of range")
                            })?)
                        }
                    };
                aux.extend(name_of(&fields[0])?);
                push_value(&fields[1], kind, &mut aux, &mut failure)?;
            }
        }
        failure.map_or(Ok(()), Err)?;
        slf.try_borrow_mut()?.edit().set_aux(&aux);
        Ok(())
    }
}

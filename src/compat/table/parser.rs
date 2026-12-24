//! Parsers, which turn the lines of a table into rows.

use super::{
    gtf::{present, GFF3Proxy, GTFProxy},
    proxy::{BedProxy, Kind, TupleProxy, VCFProxy},
    text::Encoding,
};
use crate::compat::convert::c_int;
use pyo3::{
    exceptions::{PyAssertionError, PyNotImplementedError, PyTypeError},
    prelude::*,
    types::{PyBytes, PyDict, PyTuple},
};

#[pyclass(module = "rubam.compat.pysam.libctabix", subclass)]
#[derive(Default)]
pub(super) struct Parser {
    pub(super) encoding: Encoding,
    /// `None` for the classes that are written in Python.
    kind: Option<Kind>,
}

impl Parser {
    /// The row of a line.
    pub(super) fn parse(slf: &Bound<'_, Self>, line: &[u8]) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let (kind, encoding) = {
            let parser = slf.borrow();
            (parser.kind, parser.encoding.copy(py))
        };
        match kind {
            Some(Kind::Gtf) => present(py, GTFProxy::create(Kind::Gtf, encoding), line),
            Some(Kind::Gff3) => present(py, GFF3Proxy::create(encoding), line),
            Some(Kind::Bed) => present(py, BedProxy::create(encoding), line),
            Some(Kind::Vcf) => present(py, VCFProxy::create(encoding), line),
            Some(_) => present(py, TupleProxy::new(Kind::Tuple, encoding), line),
            None if slf.hasattr("_parse")? => {
                let line = PyBytes::new(py, line);
                slf.call_method1("_parse", (line,)).map(Bound::unbind)
            }
            None => Err(PyNotImplementedError::new_err(format!(
                "parse method of {} not implemented",
                slf.str()?
            ))),
        }
    }
}

#[pymethods]
impl Parser {
    #[new]
    #[pyo3(signature = (*_args, **_kwargs))]
    fn new(_args: &Bound<'_, PyTuple>, _kwargs: Option<&Bound<'_, PyDict>>) -> Self {
        Self::default()
    }

    #[pyo3(signature = (encoding=None))]
    fn __init__(&mut self, encoding: Option<&Bound<'_, PyAny>>) -> PyResult<()> {
        self.encoding = Encoding::given(encoding)?;
        Ok(())
    }

    fn set_encoding(&mut self, encoding: &Bound<'_, PyAny>) -> PyResult<()> {
        self.encoding = Encoding::new(encoding)?;
        Ok(())
    }

    fn get_encoding(&self, py: Python<'_>) -> Py<PyAny> {
        self.encoding.object(py)
    }

    /// The encoding, and what Python classes add.
    fn __getstate__(slf: &Bound<'_, Self>) -> (Py<PyAny>, Option<Py<PyAny>>) {
        let own = slf.getattr("__dict__").ok().map(Bound::unbind);
        (slf.borrow().encoding.object(slf.py()), own)
    }

    fn __setstate__(
        slf: &Bound<'_, Self>,
        state: (Bound<'_, PyAny>, Option<Bound<'_, PyDict>>),
    ) -> PyResult<()> {
        let (encoding, own) = state;
        slf.try_borrow_mut()?.encoding = Encoding::new(&encoding)?;
        if let Some(own) = own {
            slf.getattr("__dict__")?.call_method1("update", (own,))?;
        }
        Ok(())
    }

    fn __call__(
        slf: &Bound<'_, Self>,
        buffer: &Bound<'_, PyAny>,
        length: &Bound<'_, PyAny>,
    ) -> PyResult<Py<PyAny>> {
        let Ok(buffer) = buffer.cast::<PyBytes>() else {
            return Err(PyTypeError::new_err(format!(
                "expected bytes, {} found",
                buffer.get_type().name()?
            )));
        };
        let bytes = buffer.as_bytes();
        let end = bytes.iter().position(|&c| c == 0).unwrap_or(bytes.len());
        let length: i32 = c_int(length, "int")?;
        if usize::try_from(length) != Ok(end) {
            return Err(PyAssertionError::new_err(format!(
                "length of buffer ({end}) != number of bytes ({length})"
            )));
        }
        Self::parse(slf, &bytes[..end])
    }
}

macro_rules! parsers {
    ($($(#[$doc:meta])* $class:ident $name:literal $kind:ident,)*) => {
        $($(#[$doc])*
        #[pyclass(module = "rubam.compat.pysam.libctabix", name = $name, extends = Parser, subclass)]
        pub(super) struct $class;

        #[pymethods]
        impl $class {
            #[new]
            #[pyo3(signature = (*_args, **_kwargs))]
            fn new(
                _args: &Bound<'_, PyTuple>,
                _kwargs: Option<&Bound<'_, PyDict>>,
            ) -> PyClassInitializer<Self> {
                let parser = Parser {
                    kind: Some(Kind::$kind),
                    ..Parser::default()
                };
                PyClassInitializer::from(parser).add_subclass(Self)
            }
        })*

        pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
            m.add_class::<Parser>()?;
            $(m.add_class::<$class>()?;)*
            Ok(())
        }
    };
}

parsers! {
    /// converts a :term:`tabix row` into a python tuple.
    ///
    /// A field in a row is accessed by numeric index.
    ///
    AsTuple "asTuple" Tuple,

    /// converts a :term:`tabix row` into a GFF record with the following
    /// fields:
    ///
    /// +----------+----------+-------------------------------+
    /// |*Column*  |*Name*    |*Content*                      |
    /// +----------+----------+-------------------------------+
    /// |1         |contig    |the chromosome name            |
    /// +----------+----------+-------------------------------+
    /// |2         |source    |The feature source             |
    /// +----------+----------+-------------------------------+
    /// |3         |feature   |The feature type               |
    /// +----------+----------+-------------------------------+
    /// |4         |start     |genomic start coordinate       |
    /// |          |          |(0-based)                      |
    /// +----------+----------+-------------------------------+
    /// |5         |end       |genomic end coordinate         |
    /// |          |          |(0-based)                      |
    /// +----------+----------+-------------------------------+
    /// |6         |score     |feature score                  |
    /// +----------+----------+-------------------------------+
    /// |7         |strand    |strand                         |
    /// +----------+----------+-------------------------------+
    /// |8         |frame     |frame                          |
    /// +----------+----------+-------------------------------+
    /// |9         |attributes|the attribute field            |
    /// +----------+----------+-------------------------------+
    ///
    AsGff3 "asGFF3" Gff3,

    /// converts a :term:`tabix row` into a GTF record with the following
    /// fields:
    ///
    /// +----------+----------+-------------------------------+
    /// |*Column*  |*Name*    |*Content*                      |
    /// +----------+----------+-------------------------------+
    /// |1         |contig    |the chromosome name            |
    /// +----------+----------+-------------------------------+
    /// |2         |source    |The feature source             |
    /// +----------+----------+-------------------------------+
    /// |3         |feature   |The feature type               |
    /// +----------+----------+-------------------------------+
    /// |4         |start     |genomic start coordinate       |
    /// |          |          |(0-based)                      |
    /// +----------+----------+-------------------------------+
    /// |5         |end       |genomic end coordinate         |
    /// |          |          |(0-based)                      |
    /// +----------+----------+-------------------------------+
    /// |6         |score     |feature score                  |
    /// +----------+----------+-------------------------------+
    /// |7         |strand    |strand                         |
    /// +----------+----------+-------------------------------+
    /// |8         |frame     |frame                          |
    /// +----------+----------+-------------------------------+
    /// |9         |attributes|the attribute field            |
    /// +----------+----------+-------------------------------+
    ///
    /// GTF formatted entries also define the following fields that
    /// are derived from the attributes field:
    ///
    /// +--------------------+------------------------------+
    /// |*Name*              |*Content*                     |
    /// +--------------------+------------------------------+
    /// |gene_id             |the gene identifier           |
    /// +--------------------+------------------------------+
    /// |transcript_id       |the transcript identifier     |
    /// +--------------------+------------------------------+
    ///
    AsGtf "asGTF" Gtf,

    /// converts a :term:`tabix row` into a bed record
    /// with the following fields:
    ///
    /// +-----------+-----------+------------------------------------------+
    /// |*Column*   |*Field*    |*Contents*                                |
    /// +-----------+-----------+------------------------------------------+
    /// |1          |contig     |contig                                    |
    /// +-----------+-----------+------------------------------------------+
    /// |2          |start      |genomic start coordinate (zero-based)     |
    /// +-----------+-----------+------------------------------------------+
    /// |3          |end        |genomic end coordinate plus one           |
    /// |           |           |(zero-based)                              |
    /// +-----------+-----------+------------------------------------------+
    /// |4          |name       |name of feature.                          |
    /// +-----------+-----------+------------------------------------------+
    /// |5          |score      |score of feature                          |
    /// +-----------+-----------+------------------------------------------+
    /// |6          |strand     |strand of feature                         |
    /// +-----------+-----------+------------------------------------------+
    /// |7          |thickStart |thickStart                                |
    /// +-----------+-----------+------------------------------------------+
    /// |8          |thickEnd   |thickEnd                                  |
    /// +-----------+-----------+------------------------------------------+
    /// |9          |itemRGB    |itemRGB                                   |
    /// +-----------+-----------+------------------------------------------+
    /// |10         |blockCount |number of bocks                           |
    /// +-----------+-----------+------------------------------------------+
    /// |11         |blockSizes |',' separated string of block sizes       |
    /// +-----------+-----------+------------------------------------------+
    /// |12         |blockStarts|',' separated string of block genomic     |
    /// |           |           |start positions                           |
    /// +-----------+-----------+------------------------------------------+
    ///
    /// Only the first three fields are required. Additional
    /// fields are optional, but if one is defined, all the preceding
    /// need to be defined as well.
    ///
    AsBed "asBed" Bed,

    /// converts a :term:`tabix row` into a VCF record with
    /// the following fields:
    ///
    /// +----------+---------+------------------------------------+
    /// |*Column*  |*Field*  |*Contents*                          |
    /// +----------+---------+------------------------------------+
    /// |1         |contig   |chromosome                          |
    /// +----------+---------+------------------------------------+
    /// |2         |pos      |chromosomal position, zero-based    |
    /// +----------+---------+------------------------------------+
    /// |3         |id       |id                                  |
    /// +----------+---------+------------------------------------+
    /// |4         |ref      |reference allele                    |
    /// +----------+---------+------------------------------------+
    /// |5         |alt      |alternate alleles                   |
    /// +----------+---------+------------------------------------+
    /// |6         |qual     |quality                             |
    /// +----------+---------+------------------------------------+
    /// |7         |filter   |filter                              |
    /// +----------+---------+------------------------------------+
    /// |8         |info     |info                                |
    /// +----------+---------+------------------------------------+
    /// |9         |format   |format specifier.                   |
    /// +----------+---------+------------------------------------+
    ///
    /// Access to genotypes is via index::
    ///
    ///     contig = vcf.contig
    ///     first_sample_genotype = vcf[0]
    ///     second_sample_genotype = vcf[1]
    ///
    AsVcf "asVCF" Vcf,
}

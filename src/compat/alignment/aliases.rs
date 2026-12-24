//! `AlignedSegment`: names used before pysam 0.8.

use super::segment::AlignedSegment;
use crate::compat::convert::Truth;
use pyo3::{prelude::*, types::PyList};

/// Properties that are another name for a value of this file or another one.
macro_rules! read_write {
    ($($old:ident $set_old:ident $new:literal;)*) => {
        #[pymethods]
        impl AlignedSegment {
            $(
                #[doc = concat!("deprecated, use :attr:`", $new, "` instead.")]
                #[getter($old)]
                fn $old<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
                    slf.getattr(pyo3::intern!(slf.py(), $new))
                }

                #[setter($old)]
                fn $set_old(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
                    slf.setattr(pyo3::intern!(slf.py(), $new), value)
                }
            )*
        }
    };
}

macro_rules! read_only {
    ($($old:ident $new:literal;)*) => {
        #[pymethods]
        impl AlignedSegment {
            $(
                #[doc = concat!("deprecated, use :attr:`", $new, "` instead.")]
                #[getter($old)]
                fn $old<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
                    slf.getattr(pyo3::intern!(slf.py(), $new))
                }
            )*
        }
    };
}

read_write! {
    qname set_qname "query_name";
    tid set_tid "reference_id";
    pos set_pos "reference_start";
    mapq set_mapq "mapping_quality";
    rnext set_rnext "next_reference_id";
    pnext set_pnext "next_reference_start";
    tlen set_tlen "template_length";
    seq set_seq "query_sequence";
    qual set_qual "query_qualities_str";
    alen set_alen "reference_length";
    aend set_aend "reference_end";
    rlen set_rlen "query_length";
    mrnm set_mrnm "next_reference_id";
    mpos set_mpos "next_reference_start";
    rname set_rname "reference_id";
    isize set_isize "template_length";
}

read_only! {
    query "query_alignment_sequence";
    qqual "query_alignment_qualities_str";
    qstart "query_alignment_start";
    qend "query_alignment_end";
    qlen "query_alignment_length";
}

#[pymethods]
impl AlignedSegment {
    /// deprecated, use :attr:`cigarstring` or :attr:`cigartuples` instead.
    #[getter(cigar)]
    fn cigar<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        Ok(self.cigartuples(py)?.unwrap_or_else(|| PyList::empty(py)))
    }

    #[setter(cigar)]
    fn set_cigar(slf: &Bound<'_, Self>, value: &Bound<'_, PyAny>) -> PyResult<()> {
        Self::set_cigartuples(slf, value)
    }

    /// deprecated, use :meth:`get_blocks()` instead.
    #[getter(blocks)]
    fn block_list<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        self.get_blocks(py)
    }

    /// deprecated, use :meth:`get_aligned_pairs()` instead.
    #[getter(aligned_pairs)]
    fn pair_list<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        self.get_aligned_pairs(py, Truth(false), Truth(false), Truth(false))
    }

    /// deprecated, use :meth:`infer_query_length()` instead.
    #[getter]
    fn inferred_length(&self) -> Option<i64> {
        self.infer_query_length(Truth(false))
    }

    /// deprecated, use :meth:`get_reference_positions()` instead.
    #[getter]
    fn positions<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        self.get_reference_positions(py, Truth(false))
    }

    /// deprecated, use :meth:`get_tags()` instead.
    #[getter(tags)]
    fn tag_property<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        self.tag_list(py, false)
    }

    #[setter(tags)]
    fn set_tag_property(slf: &Bound<'_, Self>, tags: &Bound<'_, PyAny>) -> PyResult<()> {
        Self::set_tags(slf, tags)
    }

    /// deprecated, use :meth:`get_overlap()` instead.
    fn overlap<'py>(slf: &Bound<'py, Self>) -> PyResult<Bound<'py, PyAny>> {
        slf.call_method0("get_overlap")
    }

    /// deprecated, use :meth:`get_tag()` instead.
    fn opt<'py>(&self, tag: &Bound<'py, PyAny>) -> PyResult<Bound<'py, PyAny>> {
        self.get_tag(tag, Truth(false))
    }

    /// deprecated, use :meth:`set_tag()` instead.
    #[pyo3(name = "setTag", signature = (tag, value, value_type=None, replace=Truth(true)), text_signature = "($self, tag, value, value_type=None, replace=True)")]
    fn set_tag_alias(
        slf: &Bound<'_, Self>,
        tag: &Bound<'_, PyAny>,
        value: &Bound<'_, PyAny>,
        value_type: Option<&Bound<'_, PyAny>>,
        replace: Truth,
    ) -> PyResult<()> {
        Self::set_tag(slf, tag, value, value_type, replace)
    }
}

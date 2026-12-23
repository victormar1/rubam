//! `bcftools stats` — per-sample summary (Ts/Tv, het/hom, totals).

use std::io;

use noodles::vcf::variant::{record_buf::samples::sample::Value, RecordBuf};
#[cfg(feature = "python")]
use pyo3::exceptions::PyIOError;
#[cfg(feature = "python")]
use pyo3::prelude::*;
#[cfg(feature = "python")]
use pyo3::types::PyDict;

use super::io::Input;

// ---------------------------------------------------------------------------
// Result types
// ---------------------------------------------------------------------------

#[derive(Default, Debug)]
pub struct StatsResult {
    pub total_records: usize,
    /// Records without ALT allele, `<*>` and `<NON_REF>` set aside
    pub no_alts: usize,
    pub snps: usize,
    pub indels: usize,
    pub mnps: usize,
    /// Records with a symbolic, breakend or complex allele
    pub complex: usize,
    pub transitions: usize,
    pub transversions: usize,
    pub samples: Vec<(String, SampleStats)>,
}

#[derive(Default, Debug, Clone)]
pub struct SampleStats {
    pub hom_ref: usize,
    pub het: usize,
    pub hom_alt: usize,
    pub missing: usize,
}

// ---------------------------------------------------------------------------
// Variant classification
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    /// Not a variant of its own: `*`, `<*>`, `<NON_REF>` or a copy of REF
    Reference,
    /// The two bases that differ
    Snp(u8, u8),
    Mnp,
    Indel,
    Other,
}

/// Classify one ALT allele by the part that differs from REF, like htslib.
fn classify(reference: &str, alt: &str) -> Class {
    if matches!(alt, "*" | "." | "<*>" | "<X>" | "<NON_REF>") {
        return Class::Reference;
    }
    if alt.contains(['<', '[', ']']) {
        return Class::Other;
    }
    let (mut r, mut a) = (reference.as_bytes(), alt.as_bytes());
    while let ([x, r_rest @ ..], [y, a_rest @ ..]) = (r, a) {
        if !x.eq_ignore_ascii_case(y) {
            break;
        }
        (r, a) = (r_rest, a_rest);
    }
    while let ([r_rest @ .., x], [a_rest @ .., y]) = (r, a) {
        if !x.eq_ignore_ascii_case(y) {
            break;
        }
        (r, a) = (r_rest, a_rest);
    }
    match (r, a) {
        ([], []) => Class::Reference,
        ([], _) | (_, []) => Class::Indel,
        ([x], [y]) => Class::Snp(x.to_ascii_uppercase(), y.to_ascii_uppercase()),
        _ if r.len() == a.len() => Class::Mnp,
        _ => Class::Other,
    }
}

fn is_transition(r: u8, a: u8) -> bool {
    matches!(
        (r, a),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

fn is_base(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

// ---------------------------------------------------------------------------
// Native stats
// ---------------------------------------------------------------------------

fn count_sample(genotype: Option<&Value>, stats: &mut SampleStats) {
    let Some(Value::Genotype(genotype)) = genotype else {
        stats.missing += 1;
        return;
    };
    let alleles: Option<Vec<usize>> = genotype.as_ref().iter().map(|a| a.position()).collect();
    match alleles.as_deref() {
        None | Some([]) => stats.missing += 1,
        Some([first, rest @ ..]) if rest.iter().all(|a| a == first) => match first {
            0 => stats.hom_ref += 1,
            _ => stats.hom_alt += 1,
        },
        Some(_) => stats.het += 1,
    }
}

/// Native stats. Like bcftools, a record counts once in each class found among
/// its ALT alleles, and every SNP allele counts for Ts/Tv.
pub fn stats_native(input: &str) -> io::Result<StatsResult> {
    let mut source = Input::open(input)?;
    let names = source.header.sample_names().iter();
    let mut result = StatsResult {
        samples: names.map(|n| (n.clone(), Default::default())).collect(),
        ..Default::default()
    };
    let mut record = RecordBuf::default();
    while source.read(&mut record)? {
        result.total_records += 1;
        let alts = record.alternate_bases().as_ref();
        let reference = record.reference_bases();
        // An overlapping deletion (`*`) is an ALT allele without a class
        let is_reference =
            |alt: &String| alt != "*" && matches!(classify(reference, alt), Class::Reference);
        if alts.iter().flatten().all(is_reference) {
            result.no_alts += 1;
        }
        let (mut snp, mut mnp, mut indel, mut other) = (false, false, false, false);
        for alt in alts.iter().flatten() {
            match classify(reference, alt) {
                Class::Reference => {}
                Class::Snp(r, a) => {
                    snp = true;
                    if is_transition(r, a) {
                        result.transitions += 1;
                    } else if is_base(r) && is_base(a) {
                        result.transversions += 1;
                    }
                }
                Class::Mnp => mnp = true,
                Class::Indel => indel = true,
                Class::Other => other = true,
            }
        }
        result.snps += usize::from(snp);
        result.mnps += usize::from(mnp);
        result.indels += usize::from(indel);
        result.complex += usize::from(other);

        let samples = record.samples();
        let column = samples.keys().as_ref().get_index_of("GT");
        for (i, (_, stats)) in result.samples.iter_mut().enumerate() {
            let genotype = column.and_then(|c| samples.get_index(i)?.values().get(c)?.as_ref());
            count_sample(genotype, stats);
        }
    }
    Ok(result)
}

// ---------------------------------------------------------------------------
// Python-facing wrapper
// ---------------------------------------------------------------------------

#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(name = "bcftools_stats")]
pub fn bcftools_stats(py: Python<'_>, input: &str) -> PyResult<Py<PyAny>> {
    let s = stats_native(input).map_err(|e| PyIOError::new_err(format!("bcftools stats: {e}")))?;
    let dict = PyDict::new(py);
    dict.set_item("total_records", s.total_records)?;
    dict.set_item("no_alts", s.no_alts)?;
    dict.set_item("snps", s.snps)?;
    dict.set_item("indels", s.indels)?;
    dict.set_item("mnps", s.mnps)?;
    dict.set_item("complex", s.complex)?;
    dict.set_item("transitions", s.transitions)?;
    dict.set_item("transversions", s.transversions)?;
    dict.set_item(
        "ts_tv_ratio",
        if s.transversions == 0 {
            0.0_f64
        } else {
            s.transitions as f64 / s.transversions as f64
        },
    )?;
    let samples = PyDict::new(py);
    for (name, ss) in &s.samples {
        let sd = PyDict::new(py);
        sd.set_item("hom_ref", ss.hom_ref)?;
        sd.set_item("het", ss.het)?;
        sd.set_item("hom_alt", ss.hom_alt)?;
        sd.set_item("missing", ss.missing)?;
        samples.set_item(name, sd)?;
    }
    dict.set_item("samples", samples)?;
    Ok(dict.into())
}

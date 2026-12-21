//! Pure-Rust ports of bcftools subcommands.
//!
//! Mirrors `src/tools/` (samtools side). Each subcommand file exposes a
//! `_native` Rust function (`io::Result`) and a pyfunction wrapper. The
//! `rubam-bcftools` shadow CLI binary in `src/bin/bcftools.rs` calls the
//! native fns. Phase B of `paper/PLAN_v0.3.md` implements them.

pub mod concat;
pub mod index;
pub mod norm;
pub mod query;
pub mod repair;
pub mod sort;
pub mod stats;
pub mod view;

/// Supply the reserved integer END type while parsing text VCF. Keep
/// explicit definitions intact and never edit a BCF dictionary.
pub(crate) fn vcf_read_header(mut h: noodles::vcf::Header) -> noodles::vcf::Header {
    use noodles::vcf::header::record::value::{
        map::{
            info::{Number, Type},
            Info,
        },
        Map,
    };
    h.infos_mut().entry("END".into()).or_insert_with(|| {
        Map::<Info>::new(
            Number::Count(1),
            Type::Integer,
            "End position of the variant",
        )
    });
    h
}

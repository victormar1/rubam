//! Pure-Rust ports of bcftools subcommands.
//!
//! Mirrors `src/tools/` (samtools side). Each subcommand file exposes a
//! `_native` Rust function (`io::Result`) and a pyfunction wrapper. The
//! `rubam-bcftools` shadow CLI binary in `src/bin/bcftools.rs` calls the
//! native fns.

pub mod concat;
pub mod index;
pub(crate) mod io;
pub mod norm;
pub(crate) mod output;
pub mod query;
pub mod repair;
pub mod sort;
pub mod stats;
pub mod view;

/// Definitions used to decode records, never to write a header. Characters are
/// read as strings, since an escaped character spans several bytes.
pub(crate) fn read_types(mut h: noodles::vcf::Header) -> noodles::vcf::Header {
    use noodles::vcf::header::record::value::map::{format, info::Type};
    for info in h.infos_mut().values_mut() {
        if info.ty() == Type::Character {
            *info.type_mut() = Type::String;
        }
    }
    for entry in h.formats_mut().values_mut() {
        if entry.ty() == format::Type::Character {
            *entry.type_mut() = format::Type::String;
        }
    }
    h
}

/// Same for text VCF, where the reserved integer END can be undeclared. A BCF
/// dictionary is never extended.
pub(crate) fn vcf_read_header(h: noodles::vcf::Header) -> noodles::vcf::Header {
    use noodles::vcf::header::record::value::{
        map::{
            info::{Number, Type},
            Info,
        },
        Map,
    };
    let mut h = read_types(h);
    h.infos_mut().entry("END".into()).or_insert_with(|| {
        Map::<Info>::new(
            Number::Count(1),
            Type::Integer,
            "End position of the variant",
        )
    });
    h
}

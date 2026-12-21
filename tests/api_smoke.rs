//! Smoke test: the public api::* re-exports compile.
//!
//! Each type is filled in by tasks A2..A6. This test only checks that the
//! imports resolve and that downstream Rust crates can `use rubam::api::*`.

use rubam::api::{AlignedSegment, AlignmentFile, Aux, Cigar, Header};

#[test]
fn types_compile() {
    let _ = std::any::TypeId::of::<AlignmentFile>();
    let _ = std::any::TypeId::of::<AlignedSegment>();
    let _ = std::any::TypeId::of::<Header>();
    let _ = std::any::TypeId::of::<Cigar>();
    // Aux carries a lifetime, so use a concrete instantiation for the type id.
    let _ = std::any::TypeId::of::<Aux<'static>>();
}

#[test]
fn indexed_query_respects_half_open_windows() {
    let f = AlignmentFile::open("tests/fixtures/smoke.bam").unwrap();
    assert_eq!(
        f.fetch("chr1", 0, usize::MAX)
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap()
            .len(),
        50
    );
    assert_eq!(f.fetch("chr1", 0, 0).unwrap().count(), 0);
    assert!(f.fetch("absent", 0, 1).is_err());
}

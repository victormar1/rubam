# Parser checks

The [nightly workflow](../.github/workflows/fuzz-nightly.yml) runs four
targets on Linux. Each checks a parser used by rubam. The harness has its
own [manifest](Cargo.toml) and lockfile. The default rubam crate also
builds without Python.

| Target | Scope |
|---|---|
| `fuzz_bam_reader` | BAM header and record decoding |
| `fuzz_vcf_parser` | VCF header and record parsing |
| `fuzz_cigar_walker` | CIGAR parsing and reference and query lengths |
| `fuzz_aux_tags` | SAM auxiliary fields |

The workflow uses nightly Rust, caches corpora between runs and allocates
300 seconds per target. These checks cover parser code. Use the
[project tests](../CONTRIBUTING.md#run-checks) for Python behavior, CLI
output and platform-specific file handling.

Keep inputs synthetic. For a new target, keep the target name consistent
in [fuzz_targets](fuzz_targets), the manifest and the workflow matrix.
Report security-sensitive findings through the [private reporting process](../SECURITY.md).

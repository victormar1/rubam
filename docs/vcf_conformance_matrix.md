# VCF reader conformance

[The comparison suite](../tests/vcf_conformance/test_conformance.py) reads
the same input with `rubam.VariantFile` and the independent
`pysam.VariantFile` from pysam 0.24.1. It compares records in file order.
Use the [compatibility guide](pysam_compatibility_matrix.md) for the separate
`rubam.compat.pysam` interface.

## Coverage by fixture

All eight [VCF fixtures](../tests/vcf_conformance/fixtures) are synthetic.
For each one, the tests compare record counts and seven fields on every row.
Those fields are chromosome, one-based position, REF, ordered ALT alleles,
IDs, quality and FILTER values. The test splits pysam's semicolon-separated
ID string into a tuple. Missing IDs become an empty tuple.

| File | Records | Cases beyond the shared comparison |
|---|---:|---|
| `snv_only.vcf` | 220 | Compare INFO keys and values, with absolute error below `0.001` for numeric values |
| `mnv.vcf` | 110 | Equal-length substitutions spanning multiple bases |
| `indels.vcf` | 220 | Insertions and deletions of different lengths |
| `multi_allelic.vcf` | 60 | Compare ALT order on every record. Check the first record's two `AF` values against the fixture |
| `phased_gt.vcf` | 60 | Compare GT and DP across samples. Check the first record's two explicit phasing flags |
| `missing_values.vcf` | 60 | Compare each FORMAT field, including missing genotypes and missing scalar values |
| `multi_sample.vcf` | 60 | Compare all FORMAT fields for each of five samples |
| `format_complex.vcf` | 60 | Compare GT, DP, AD, GQ and PL, including vector values |

The eight files contain **850 records** in total. The suite also creates
three single-record cases at runtime. A symbolic deletion with `END`, a
breakend and a phased triploid genotype exercise ALT, zero-based start,
exclusive stop, reference length, GT and phasing. These cases check
representation. They do not reconstruct events, resolve breakend mates
or validate likelihood vectors at every ploidy.

## Reproduce the 19 tests

Run from a matching source checkout with the Python extension built.
Use a separate environment with the real pysam package. Do not call
`install_as_pysam()` in the comparison process.

```sh
python -m pip install pytest "pysam==0.24.1"
python -m pytest -q -rs tests/vcf_conformance/test_conformance.py
```

The suite has eight core comparisons, eight focused tests and three
structural or polyploid cases. All 19 passed on Linux against pysam 0.24.1 with
CPython 3.10, using both the 0.6.0 wheel and the 0.6.1 release build. The [CI workflow](../.github/workflows/integration.yaml)
installs the reference package on Linux and macOS with Python 3.11.
If pysam is missing, pytest skips this module. A skip supplies no comparison.

## Related checks

- [Variant files](../tests/test_variant_file.py) covers creation, mutation
  and writing without requiring the reference package.
- [Regional streaming](../tests/test_variant_streaming.py) exercises TBI
  and CSI, overlap boundaries, independent readers and failed exports.
- [Wide cohorts](../tests/test_wide_variant_stream.py) and
  [parallel decoding](../tests/test_parallel_variants.py) check sample
  order, offsets, error handling and record reuse.
- [External sorting](../tests/test_variant_external_sort.py) and
  [failure cases](../tests/test_variant_sort_failures.py) cover stable ties,
  multiple merge passes, output protection and interruption.
- [Sample selection](alpha.md#selecting-and-checking-variants) explains
  intentional removal of INFO fields and metadata during projection.
  The comparisons above describe unmodified input.

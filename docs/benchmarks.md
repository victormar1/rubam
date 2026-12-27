# Validation and historical benchmarks

Choose the evidence that matches the operation you plan to use. The test
suites check behavior. The historical timings below describe specific inputs
and hardware conditions from an earlier benchmark campaign.

## Current checks

| Question | Evidence |
|---|---|
| Can an installed wheel read a BAM and index a VCF? | [Isolated wheel tests](wheel_smoke_test.md) |
| What does the pysam comparison cover? | [Upstream Python suite](alpha.md#pysam-compatibility-checks) and [VCF field comparisons](vcf_conformance_matrix.md) |
| Which CRAM references and index layouts are exercised? | [Reader contracts](alpha.md#cram-reader-contracts), [matrix](../tests/test_cram_matrix.py) and [cross-reader cases](../tests/test_cram_interfaces.py) |
| Which Windows path forms are tested? | [Windows file handling](windows_native_stress.md) |
| How do I reproduce the repository tests? | [Build and test instructions](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md) |

The [0.6.0 integration run](https://github.com/victormar1/rubam/actions/runs/52097249326)
covered 17 platform and Python combinations. Results across jobs include
repeated tests. The [wheel checks](https://github.com/victormar1/rubam/actions/runs/52097249266)
and [upstream API comparisons](https://github.com/victormar1/rubam/actions/runs/52097249347)
are separate workflows with different inputs.

## Historical depth timings

The [archived tables](https://github.com/victormar1/rubam/blob/v0.6.0/README.md#speed)
report the shortest wall time of three runs in seconds. Each column gives
the requested thread count from that campaign. Tool implementations differ
in how they use threads. The values were carried forward from earlier
releases. No new performance measurements were made for 0.6.1.

| Input | Threads | rubam | samtools depth | pysam | mosdepth |
|---|---:|---:|---:|---:|---:|
| Synthetic chr20, 10 Mb, 30× | 1 | 4.14 | 8.34 | 8.95 | 15.32 |
| Synthetic chr20, 10 Mb, 30× | 8 | 1.51 | 5.79 | 9.11 | 13.88 |
| HG002 GIAB, chr20, paired 250 bp | 1 | 60.4 | 89.7 | 109.7 | 36.7 |
| HG002 GIAB, chr20, paired 250 bp | 2 | 35.3 | 43.5 | 110.7 | 36.8 |
| HG002 GIAB, chr20, paired 250 bp | 4 | 21.8 | 44.1 | 111.5 | 36.7 |
| HG002 GIAB, chr20, paired 250 bp | 8 | 17.1 | 43.8 | 109.4 | 36.3 |
| HG002 GIAB, chr20, paired 250 bp | 16 | 17.1 | 45.2 | 111.1 | 37.1 |
| HG002 PacBio HiFi, chr20, 1–10 Mb | 1 | 5.3 | 9.7 | 10.6 | 19.0 |
| HG002 PacBio HiFi, chr20, 1–10 Mb | 8 | 1.9 | 5.8 | 10.5 | 19.0 |
| Synthetic spliced reads, chr20, 1–10 Mb | 1 | 4.6 | 8.3 | 11.0 | — |
| Synthetic spliced reads, chr20, 1–10 Mb | 8 | 2.3 | 5.8 | 10.8 | — |

The [historical comparisons](https://github.com/victormar1/rubam/blob/v0.6.0/README.md#correctness)
also reported matching depth values at five million selected positions and
matching core fields for 319,349 HG002 variants. These counts describe the
selected positions and fields. They cannot establish agreement on other
inputs or command options.

## Measure your own workload

Record versions, hardware, storage, compression, thread settings and whether
data were cached. Match the requested intervals, base and mapping quality
thresholds, read masks, zero-depth rows, overlap handling and depth caps
before comparing output. Separate full scans from indexed queries. Include
the cost of writing results when that is part of the task. For external
sorting, record the temporary volume and spill budget as well as peak RSS.
Use synthetic or redistributable fixtures in public reports.

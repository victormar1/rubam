# Native bcftools commands in 0.5.0-rc.1

`rubam-bcftools` and `rubam.tools.bcftools` implement the subset below. An
unknown option or subcommand is an error with exit code 2, and a run that fails
exits with 1 and leaves any previous output untouched.

| Command | Options | Behavior |
| --- | --- | --- |
| `view` | `-r`, `-s`, `-h`, `-H` | `-r` takes a comma-separated list of `chr`, `chr:pos`, `chr:start-` or `chr:start-end`, one-based inclusive, and keeps records whose reference span overlaps. The input is read sequentially, without an index. `-s` keeps the header order and [removes INFO except END](alpha.md#selecting-and-checking-variants) |
| `norm` | `-m -`, `-f` | `-m -` splits multi-allelic sites with their Number=A, R and G values. `-f` checks REF, trims, left-aligns and sorts again. Symbolic, `*` and breakend alleles are not aligned |
| `concat` | | Merges the declarations of two or more sorted files with the same samples. Conflicting types and interleaved contigs are errors |
| `query` | `-f` | `%CHROM`, `%POS`, `%END`, `%ID`, `%REF`, `%ALT`, `%QUAL`, `%FILTER`, `%INFO/KEY` or `%KEY`, and `[...]` loops with `%SAMPLE`, `%GT`, `%TGT` and FORMAT keys. `%KEY{0}` takes one value of a list |
| `sort` | | In memory, by contig declaration then position. Ties keep the input order |
| `index` | `-t`, `-c`, `-f` | TBI or CSI for a sorted BGZF VCF, CSI for a BCF |
| `stats` | | Records, no-ALT, SNP, MNP, indel, complex, Ts/Tv and genotype counts per sample, in its own layout |

`-o` is required. `-O v`, `z` or `b` sets the format, which otherwise follows
the extension of the output. Other bcftools commands and options, including
filter expressions, `-R`, `-S` and `-m +`, are not implemented.

## Differences from bcftools

- `stats` counts a SNP whose first REF and ALT bases are equal (`AC>AT`) in
  Ts/Tv. bcftools counts it among the SNPs only. Breakends count as complex.
- `query` writes `.` for `%KEY{1}` on a single value. bcftools writes the value.
- `norm` writes alleles added from a soft-masked reference in uppercase.
- `view` and `norm` keep dropped trailing FORMAT fields dropped.
- Ambiguous REF bases take the first base they stand for (`R` becomes `A`), as
  the VCF specification asks.
- A record without INFO/END spans its REF, whatever its SVLEN, before VCF 4.5.
- Input must be a file. A pipe is refused.

## Checks

`tests/test_variant_correctness.py` holds values obtained with bcftools 1.13.

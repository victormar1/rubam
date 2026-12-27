# Native bcftools commands in 0.6.1

[Guide index](README.md) · [Installing the standalone commands](rust.md#install-the-commands)

## pysam command dispatch

The `rubam.compat.pysam.bcftools` module runs the following calls inside the
Python extension. Each call accepts one regular local file. Use a UTF-8 path.
The [standalone tools](#standalone-tools) have their own options.

| Command | In-process options | Behavior |
| --- | --- | --- |
| `index` | `-c`, `-t`, `-f`, `-o` | Build CSI by default. Use `-t` for TBI on BGZF VCF. An existing index needs `-f` unless it is older than its input, measured in whole seconds. |
| `query` | `-l`, `-f`, `-N`, `-o` | List samples or render a format string. A format without a newline gets one automatically unless `-N` is present. |
| `view` | `-H`, `--no-version`, `-h` with `--no-version`, `-O v/z/b`, `-o` | Write records only, a header only or both. Output defaults to plain VCF. Explicit file extensions `.vcf`, `.vcf.gz`, `.vcf.bgz` and `.bcf` select the encoding even with `-O`. BCF requires a header. |

```python
from rubam.compat import pysam

bcf = pysam.bcftools
bcf.view("--no-version", "-Oz", "-o", "out.vcf.gz", "in.vcf",
         catch_stdout=False, native_only=True)
bcf.index("out.vcf.gz", native_only=True)
print(bcf.query("-f", r"%CHROM\t%POS\t%REF/%ALT[\t%SAMPLE=%GT]\n",
                "out.vcf.gz", native_only=True), end="")
```

Formats can use `%CHROM`, `%POS`, `%END`, `%ID`, `%REF`, `%ALT`, `%QUAL`,
`%FILTER`, `%INFO/KEY`, declared INFO keys and sample loops such as
`[%SAMPLE=%GT:%DP\t]`. Missing values print as `.`. Within a loop, a
declared FORMAT key takes precedence over a site key of the same name.
Subscripts, dotted tags, `%TGT`, filters, regions, remote files and stdin
need an external program. So do sample selection with `view -s` and headers
with bcftools version and command text. The standalone sample filter has
different rules for INFO and metadata.

Native query formats use ASCII letters and digits in tag names regardless
of the process locale. In `%INFO/DPµ`, rubam prints the DP value followed
by a literal `µ`. Some builds of pysam on macOS read `DPµ` as the tag
name. Use `%INFO/DP µ` to separate the tag and unit portably.

### Capture and errors

- For `view` and formatted `query`, default capture adds a final `-o` to
  collect the result. Pass `catch_stdout=False` for a caller-supplied `-o`.
  Use `save_stdout=path` to redirect the stream. Its filename does not select
  the output encoding.
- `query -l` captures the sample list from stdout, as printed by the CLI.
  The pysam 0.24.1 wrapper can return an empty string here because the
  command ignores its capture file.
- Regular file outputs are staged next to the destination and published
  after success. Streams may receive partial output. A missing BGZF EOF
  marker prevents a full read or normal indexing. Use `index -f` only
  after independently checking the file. Header-only reads can still work.
- Unsupported calls normally use bcftools on `PATH`. `RUBAM_BCFTOOLS`
  selects an explicit external program even for supported calls. An input
  or write error in an accepted native command is reported directly.

### Running without external tools

Pass `native_only=True` to a compatibility command or set
`RUBAM_NATIVE_ONLY=1` for the process. A call cannot loosen the process
setting. Unsupported requests raise `pysam.SamtoolsError` before opening
the requested output. The global setting also blocks the legacy
`rubam.samtools`, `rubam.bcftools` and external tabix wrappers. Run
`rubam doctor` to inspect `native_commands`, `native_only` and `executables`
without printing executable paths.

## Standalone tools

`rubam-bcftools` and `rubam.tools.bcftools` implement the subset below. An
unknown option or subcommand gives exit code 2. Ordinary run errors give
exit code 1. See the interruption and output rules for `sort` below.

| Command | Options | Behavior |
| --- | --- | --- |
| `view` | `-r`, `-s`, `-h`, `-H` | `-r` takes a comma-separated list of `chr`, `chr:pos`, `chr:start-` or `chr:start-end`, one-based inclusive, and keeps records whose reference span overlaps. The input is read sequentially, without an index. `-s` keeps the header order and [removes INFO except END](alpha.md#selecting-and-checking-variants) |
| `norm` | `-m -`, `-f` | `-m -` splits multi-allelic sites with their Number=A, R and G values. `-f` checks REF, trims, left-aligns and sorts again. Symbolic, `*` and breakend alleles are not aligned |
| `concat` | | Merges the declarations of two or more sorted files with the same samples. Conflicting types and interleaved contigs are errors |
| `query` | `-f` | `%CHROM`, `%POS`, `%END`, `%ID`, `%REF`, `%ALT`, `%QUAL`, `%FILTER`, `%INFO/KEY` or `%KEY`, and `[...]` loops with `%SAMPLE`, `%GT`, `%TGT` and FORMAT keys. `%KEY{0}` takes one value of a list |
| `sort` | `-m` / `--max-mem`, `-T` / `--temp-dir` | [External sort](alpha.md#sorting-vcf-and-bcf-on-disk) by contig declaration then position. Ties keep the input order |
| `index` | `-t`, `-c`, `-f` | TBI or CSI for a sorted BGZF VCF, CSI for a BCF |
| `stats` | | Records, no-ALT, SNP, MNP, indel, complex, Ts/Tv and genotype counts per sample, in its own layout |

The CLI requires `-o` for `view`, `norm`, `concat`, `sort` and `query`.
For the four commands that write variants, `-O v`, `-O z` or `-O b` sets
the format. Otherwise the output extension selects it. `query` writes text.
`stats` prints to stdout and includes the input path and sample names.
Review both before sharing a report.

Standalone `index` writes next to its input and defaults to TBI. For BCF,
select CSI with `rubam-bcftools index -c calls.bcf` or the Python function
`rubam.tools.bcftools.index("calls.bcf", csi=True)`. The compatibility
wrapper at the top of this page defaults to CSI.

Filter expressions, `-R`, `-S` and `-m +` are outside the standalone subset.

For `sort`, `-m` takes a positive integer in bytes with an optional binary
suffix `K`, `M` or `G` (case insensitive). The default is 64 MiB. `-T` names
an existing directory for the temporary runs. The CLI exits with status
130 when it handles an interruption. Only regular output files support
atomic replacement. Streams can carry a partial result on failure.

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

The [standalone comparisons](../tests/test_variant_correctness.py) include
values from bcftools 1.13. The [dispatch tests](../tests/test_compat_bcftools_dispatch.py)
compare the compatibility wrapper with pysam 0.24.1 where available.
[Native-only tests](../tests/test_compat_bcftools_native.py) cover calls
that must work without executables on `PATH`.

# Historical depth option comparison, May 2026

This snapshot describes the binaries tested on 2026-05-13. For current
`rubam-samtools depth` options, see the [command guide](../../docs/samtools_compatibility.md)
and [CLI tests](../test_cli_samtools.py).

The Windows binaries were invoked from WSL Ubuntu 22.04 and compared
with samtools 1.13. At that time the dispatcher returned `unknown
subcommand "depth"` for all eleven cases. The separate `rubam-depth`
program accepted one interval as positional arguments. The observations
below apply to that build.

## Status legend

| status        | meaning                                                             |
|---------------|---------------------------------------------------------------------|
| **yes**       | `rubam-samtools depth <args>` accepts the option and matches samtools |
| **partial**   | accepted but output diverges                                         |
| **no**        | not accepted by `rubam-samtools depth`                              |
| *fallback*    | the standalone `rubam-depth` binary may cover the same intent       |

Output match column applies to the **rubam-samtools** invocation
unless explicitly marked "(via rubam-depth)".

## Matrix

| option       | supported | output match           | notes                                                                                                                                  |
|--------------|-----------|------------------------|----------------------------------------------------------------------------------------------------------------------------------------|
| *(no flag)*  | no        | n/a                    | `unknown subcommand "depth"`. **Default behaviour diverges**: samtools skips zero-depth positions, `rubam-depth` always emits them.   |
| `-a`         | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth` output is **exact** on `chr20:1-1000` (`-a` matches rubam-depth's default).    |
| `-aa`        | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth` is exact within the requested region; unused-ref behaviour untested (fixture has one chromosome). |
| `-q 13`      | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth -q 13` is **exact** vs `samtools depth -a -q 13`. Note `rubam-depth`'s default is `-q 13`, samtools's is `-q 0`. |
| `-Q 10`      | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth -Q 10` is **exact** vs `samtools depth -a -Q 10`.                                |
| `-r REGION`  | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth` takes the region as 3 positional args (`<chrom> <start> <end>`) — same semantics, different shape. |
| `-b BED`     | no        | n/a                    | `unknown subcommand "depth"`. **No `rubam-depth` equivalent**: only single-region invocation is supported. |
| `-G 0x4`     | no        | n/a                    | `unknown subcommand "depth"`. **No `rubam-depth` equivalent**: no flag-filter knob; UNMAP/SECONDARY/etc. filtering not exposed.        |
| `-d 100`     | no        | n/a                    | `unknown subcommand "depth"`. *Fallback:* `rubam-depth -d 100` is **exact** vs `samtools depth -a -d 100`.                              |
| `-H`         | no        | n/a                    | `unknown subcommand "depth"`. **No `rubam-depth` equivalent**: rubam never emits a header row.                                         |
| `-o FILE`    | no        | n/a                    | `unknown subcommand "depth"`. **No `rubam-depth` equivalent**: output is stdout only (the caller pipes/redirects).                     |

## Summary

| count | category                                                              |
|-------|-----------------------------------------------------------------------|
| 0     | options supported by `rubam-samtools depth`                           |
| 0     | options partially supported by `rubam-samtools depth`                 |
| 11    | options not implemented (incl. default behaviour)                     |
| 6     | options covered with **exact** output by the `rubam-depth` fallback   |
| 4     | options with **no** `rubam-depth` equivalent (`-b`, `-G`, `-H`, `-o`) |
| 1     | options where `rubam-depth` **diverges** from samtools default (no flag → emits zero-depth rows samtools omits) |

## Reproduction artefacts

- Per-option stdout/stderr captures: `tests/samtools_depth_options/results/`
- Machine-readable summary TSV: `tests/samtools_depth_options/results/summary.tsv`
- BED file used for `-b`: `tests/samtools_depth_options/results/region.bed`

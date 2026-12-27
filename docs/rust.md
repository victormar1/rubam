# Rust library and command-line tools

The [crate](https://crates.io/crates/rubam/0.6.1) requires Rust 1.91 or later.
Choose the library to call rubam from Rust. Choose the binaries to run commands
in a shell. Both use the default build without Python.

## Add the library to an application

Start in a directory where you can create a project.

```sh
cargo new --bin coverage-demo
cd coverage-demo
cargo add rubam@0.6.1
```

If the application already exists, change to its directory and run just
`cargo add rubam@0.6.1`. From the parent directory you can also run
`cargo add --manifest-path coverage-demo/Cargo.toml rubam@0.6.1`.

If Cargo reports `could not find Cargo.toml`, it is looking for the consuming
project. Use the application's manifest. Running `cargo add rubam` in rubam's
own checkout would try to add the package to itself.

The equivalent entry in the application's `Cargo.toml` is

```toml
[dependencies]
rubam = "0.6.1"
```

This requirement allows compatible patch updates. Use `rubam = "=0.6.1"`
when the exact version is required.

## Count overlapping BAM records

Save this program as `src/main.rs` in the new application. It expects
`sample.bam` and its BAI or CSI beside the application's `Cargo.toml` when
you run `cargo run` from that directory.

```rust
use rubam::api::{AlignmentFile, Result};

fn main() -> Result<()> {
    let bam = AlignmentFile::open("sample.bam")?;
    let mut count = 0;
    for record in bam.fetch("chr1", 0, 1_000)? {
        record?;
        count += 1;
    }
    println!("{count} records overlap chr1:1-1000");
    Ok(())
}
```

To try it without your own data, [install the commands](#install-the-commands).
In a new project with no existing `sample.bam` or index, run

```sh
rubam-synth-bam --output sample.bam --chrom chr1 --length 1000 --coverage 5 --read-length 100 --seed 42
cargo run
```

The synthetic file contains 50 alignments on one reference. The program
prints `50 records overlap chr1:1-1000`. It counts records, including
overlapping mates individually. Depth at a base is a different measurement.

## Reader behavior

- `AlignmentFile::open` reads the BAM header. Use a mutable handle and
  `records()` to stream an unindexed BAM in file order.
- `fetch` uses zero-based, half-open coordinates and an independent reader.
  Use `fetch_with_index("chr1", 0, 1_000, Some(path))` for a custom index,
  where `path` is a `&std::path::Path`. Use a `.csi` suffix for CSI.
- A query can fail when opened or later while decoding. Handle both
  `Result` values as in the example. `flatten()` on the iterator would
  silently discard read errors.
- `header()` exposes the reference dictionary. On a record, use
  `is_unmapped()` to check mapping status. A placed unmapped read may
  still have a reference and position.
- `qual()` returns raw scores. `seq().as_bytes()` allocates decoded bases.
  `cigar()` yields a result for each operation. In `aux(b"SA")` a missing
  tag and a decoding error have separate error variants.

See the [Rust API](https://docs.rs/rubam/0.6.1/rubam/api/) for the types,
[depth module](https://docs.rs/rubam/0.6.1/rubam/depth/) for one-based
coverage queries and [tools](https://docs.rs/rubam/0.6.1/rubam/tools/) for
file operations.

## Install the commands

This works outside any Cargo project.

```sh
cargo install rubam --version 0.6.1 --locked --bins
```

Cargo normally places the programs in `$HOME/.cargo/bin` on Unix or
`$HOME\.cargo\bin` in PowerShell. Ensure that directory is on `PATH`.
To keep compilation files on a larger disk, add `--target-dir PATH`.
To change the installation location, add `--root PATH` and put its
`bin` subdirectory on `PATH`.

| Program | Use |
|---|---|
| `rubam-depth` | Dense depth for one interval |
| [`rubam-samtools`](samtools_compatibility.md) | Alignment and reference file operations |
| [`rubam-bcftools`](bcftools_compatibility.md#standalone-tools) | Variant queries, indexing, sorting and conversion |
| `rubam-synth-bam` | Generate a synthetic BAM and its BAI for local tests |

The `rubam` command comes from the Python package. Installing the Rust
executables leaves the Python environment unchanged.

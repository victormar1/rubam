# Contributing to rubam

For installation as a user, start with the [Python guide](docs/README.md)
or [Rust walkthrough](docs/rust.md). The steps below build the repository.

## Build a checkout

Use Rust 1.91 or later with a working linker. CPython 3.11 is the version
used for the upstream pysam comparisons. Start in a shell without another
active virtual environment. If Conda is active, run `conda deactivate`
before activating the project environment.

```sh
git clone https://github.com/victormar1/rubam
cd rubam
python -m venv .venv
```

Activate the environment with `. .venv/bin/activate` on Linux or macOS,
or `.\.venv\Scripts\Activate.ps1` in PowerShell. From the repository root,
build both the CLI programs and the editable Python extension.

```sh
python -m pip install maturin pytest numpy
cargo build --release --locked --bins --no-default-features
maturin develop --release --locked
python -m rubam.smoke_test
```

The default Cargo build works without Python. Maturin enables the
`python` feature through [pyproject.toml](pyproject.toml). Rebuild the
extension after changing Rust. If you use a custom `CARGO_TARGET_DIR`,
point `RUBAM_SAMTOOLS_BIN` and `RUBAM_BCFTOOLS_BIN` at the release
executables for CLI tests.

## Run checks

```sh
cargo fmt --check
cargo test --locked --release --no-default-features
cargo doc --locked --no-default-features --no-deps --lib
python -m pytest -ra
```

The last command reports skipped cases. Install optional packages for the
paths you change, including pandas, PyArrow or Polars for table exports.
On Linux or macOS with CPython 3.11, install `pysam==0.24.1` for comparisons.
Keep the upstream import separate from the rubam alias. The
[upstream workflow](.github/workflows/pysam-compat.yml) runs pysam's own
tests in an isolated environment. The [wheel workflow](.github/workflows/wheel-smoke-test.yml)
tests installed packages outside the checkout.

## Where to make changes

| Area | Source | Useful checks |
|---|---|---|
| Rust BAM API and coverage | [src/api](src/api), [src/depth.rs](src/depth.rs) | Cargo tests and Rust examples |
| Main Python readers | [src/alignment.rs](src/alignment.rs), [src/variant.rs](src/variant.rs), [rubam](rubam) | [Alignment](tests/test_alignment_file.py), [CRAM](tests/test_cram_interfaces.py), [variants](tests/test_variant_streaming.py) |
| pysam interface and codecs | [rubam/compat](rubam/compat), [src/compat](src/compat), [src/hts](src/hts) | [Compatibility guide](docs/pysam_compatibility_matrix.md) |
| Native commands | [src/tools](src/tools), [src/bin](src/bin) | [samtools](docs/samtools_compatibility.md), [bcftools](docs/bcftools_compatibility.md) |
| Parser checks | [fuzz](fuzz/README.md) | Separate nightly workflow |

Keep paths portable. Windows reserves `aux`, `con`, `prn`, `nul`,
`com1`–`com9` and `lpt1`–`lpt9` even with extensions. Use a descriptive
filename such as `aux_data.rs`.

## Fixtures and privacy

Reuse [the smoke BAM](tests/fixtures/smoke.bam) or generate a small synthetic
fixture. The optional `RUBAM_TEST_CRAM` and `RUBAM_TEST_REF` variables
select a local CRAM and reference for additional tests. Keep private data,
headers, sample identifiers, local paths and captured logs out of commits,
packages and public reports. See the [security policy](SECURITY.md) for
private reporting.

## Submit changes

- Branch from `main`. Add a regression test for a fix and update the
  [guide](docs/README.md) for changed behavior.
- Run the checks above. Report any platform or dependency exclusions.
- Use `cargo fmt` defaults and four-space Python indentation. Type hints
  are welcome. Write an imperative commit subject of at most 72 characters
  and explain the reason in the body.
- Add user-visible changes under **Unreleased** in the [changelog](CHANGELOG.md).
  The project follows SemVer from 0.3.0. Breaking changes in the 0.x series
  require a minor release and migration instructions.

By contributing you agree to license your contribution under the
[MIT license](LICENSE).

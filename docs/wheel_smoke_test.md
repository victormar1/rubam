# Verify a Python wheel

A source checkout can hide a missing extension or package file. Use a fresh
environment outside the checkout to test what users install. A compatible
wheel needs neither a Rust compiler nor a separate HTS tool installation.

## Check the published package

```sh
python -m pip install --only-binary=:all: "rubam==0.6.1"
python -I -m rubam.smoke_test
rubam doctor
```

`--only-binary=:all:` makes pip report a missing wheel instead of building
from source. To test a local build, replace the package requirement with the
path to one matching `.whl` file. Use a new environment for each build.

A successful run ends with

```text
sampled 401 positions, max depth = 10
smoke test OK
```

The first line reflects the bundled fixture. The test itself checks that the
arrays are nonempty, have equal length and contain positive coverage. It also
prints the loaded version and fixture path. Remove local paths before sharing logs.

## What runs

[`rubam.smoke_test`](../rubam/smoke_test.py) loads the native extension and
resolves `tests/fixtures/smoke.bam` relative to the installed package. The
wheel also includes its BAI. This synthetic file contains 50 reads on a
1,000-base `chr1`.

1. `get_depths` samples positions 100 through 500 inclusive.
2. The test writes a temporary single-record VCF. The compatibility layer
   converts it to BGZF VCF with `view` and builds a TBI with `index -t`.
3. An indexed query of `[2, 3)` finds the record at position 3. The formatted
   `query` output must be `c:3`, a tab, `v1` and a newline.

All three bcftools calls request `native_only=True`. The test exercises
installation, data files and a small set of native operations. The
[upstream pysam suite](alpha.md#pysam-compatibility-checks) and
[VCF comparisons](vcf_conformance_matrix.md) cover other cases.

## Platforms and continuous integration

The [wheel workflow](../.github/workflows/wheel-smoke-test.yml) builds three
`cp38-abi3` wheels with locked dependencies. It cleans the wheel metadata,
then installs each artifact in a fresh virtual environment for each listed
interpreter. The test runs away from the source with `PYTHONPATH` cleared.

| Wheel | Hosted test platform | CPython versions | Installs |
|---|---|---|---:|
| manylinux x86-64 | Ubuntu 24.04 | 3.8–3.13 | 6 |
| Windows AMD64 | Windows 2022 for 3.8, Windows latest for the others | 3.8–3.13 | 6 |
| macOS universal2 | Apple Silicon | 3.9–3.13 | 5 |

The macOS wheel contains arm64 and x86-64 code. This matrix does not run
on an Intel Mac or exercise Python 3.8 on macOS. The `cp38` baseline names
the stable ABI used for the extension. It does not imply a test on every
newer interpreter.

The [0.6.0 run](https://github.com/victormar1/rubam/actions/runs/52097249266)
completed all three builds and 17 installations. The
[current workflow runs](https://github.com/victormar1/rubam/actions/workflows/wheel-smoke-test.yml)
cover pushes to `main` and `validation/release-*`, pull requests to `main`
and manual runs. The [release workflow](../.github/workflows/release.yml)
builds separate artifacts on a version tag. Check the published files too.

## Troubleshooting

| Symptom | Check |
|---|---|
| pip cannot find a matching distribution | Check the interpreter, architecture and pip version with `python -m pip debug --verbose`. If a wheel is unavailable, see the [source build](https://github.com/victormar1/rubam/blob/main/CONTRIBUTING.md) |
| The import points to the checkout | Run `python -I -c "import rubam; print(rubam.__file__)"` from a new environment. An editable installation can still point to the source |
| Extension and distribution versions differ | Run `rubam doctor`. Rebuild an editable installation or reinstall the intended wheel in that interpreter |
| The BAM fixture is missing | Check `python -m pip show -f rubam` for both `smoke.bam` and `smoke.bam.bai`. Verify the wheel includes in [pyproject.toml](../pyproject.toml) |
| A standalone command is missing | pip supplies `rubam`. Install the [Rust binaries](rust.md#install-the-commands) separately for `rubam-samtools` and `rubam-bcftools` |

# Security Policy

## Reporting a Vulnerability

Report vulnerabilities through
[GitHub private vulnerability reporting](https://github.com/victormar1/rubam/security/advisories/new).
Include the version, platform, impact and minimal steps to reproduce.
Use a small synthetic example. Never upload real patient data, raw sequencing
files, identifying headers, private paths or credentials, even in a private report.

Do **not** open a public GitHub issue for security-sensitive reports.

### Response SLA

- We will acknowledge receipt within **14 calendar days**.
- We will provide a triage assessment (accepted / needs-info / not-a-vuln)
  within the same window.
- Fix timelines depend on severity. Critical issues are prioritized over
  feature work.

Coordinated disclosure is welcome — propose an embargo date and we will
work with you on a coordinated release.

## Supported Versions

Security fixes are backported to currently supported minor lines only.

| Version | Supported          |
| ------- | ------------------ |
| 0.6.x   | Yes                |
| 0.5.x   | Yes                |
| < 0.5   | No                 |

When a new minor version ships, the oldest supported line drops out
of this table.

## Supply-Chain Hardening

- GitHub scans for supported secrets and checks pushes. Dependabot alerts
  are enabled for known dependency vulnerabilities.
- The security workflow runs Cargo Audit and Cargo Deny on changes to
  `main` and `validation/release-*`, pull requests to `main` and a weekly
  schedule. Cargo Deny includes
  the Python feature. The fuzz harness has a separate lockfile.
- The release workflow builds from an existing version tag. The SBOM
  workflow generates CycloneDX reports for version tags.
- Keep local research material outside the package. Run
  `cargo package --list` and inspect the wheel and source archive before release.
  Use the release workflow on GitHub-hosted runners. Locally built wheels can
  embed the developer's paths in the native library and CycloneDX metadata.

### Reproducing the checks locally

The supply-chain tooling is **not** vendored. Install on demand:

```bash
# Audit (RustSec advisories)
cargo install cargo-audit --locked
cargo audit
cargo audit --file fuzz/Cargo.lock

# Deny (licenses, bans, sources, advisories)
cargo install cargo-deny --locked
cargo deny check

# SBOM (CycloneDX JSON + XML)
cargo install cargo-cyclonedx --locked
cargo cyclonedx --format json
cargo cyclonedx --format xml
```

The `--locked` flag uses each tool’s own dependency lockfile during installation.

## Threat Model — what is in scope

- Memory-safety bugs reachable from user-supplied BAM/VCF/BCF/CRAM input.
- Path-traversal or symlink-escape in index/output file handling.
- Denial-of-service via pathological compressed inputs (zip-bomb-style).
- Vulnerabilities in pinned dependencies that affect rubam's API surface.

## Out of scope

- Bugs requiring an attacker-controlled `Cargo.toml` (i.e. the user must
  already have full code execution on the build host).
- Issues in `pyo3` extension loading on systems with broken Python ABIs —
  report those upstream to PyO3.
- Performance regressions without a security impact.

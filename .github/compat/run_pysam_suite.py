"""Run the pinned upstream Python API tests against a freshly built wheel."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
from xml.etree import ElementTree

# The Python API does not include Cython compilation, C linking or upstream stubs.
IGNORE = ("compile_test.py", "linking_test.py", "typechecking_test.py")
# These tests use samtools or the POSIX head command directly or via pysam.
EXTERNAL = (
    "AlignmentFile_test.py::TestSAMFromStringIO::testRaises",
    "AlignmentFilePileup_test.py::TestPileUpColumns",
    "samtools_test.py::TestSamtools",
    "samtools_test.py::TestPysam",
    "test_samtools_python.py::test_bedcov_split_lines",
    "test_samtools_python.py::test_bedcov",
    "StreamFiledescriptors_test.py::TestStream::test_text_processing",
)
LOGGING = "AlignmentFile_test.py::TestLogging"
# Counts from the pinned 0.24.1 archive. Python 3.11 skips one more native
# case than 3.10. Review the split when changing the archive or interpreter.
EXTERNAL_COUNT = 14
NATIVE_COUNT = 1009
LOGGING_COUNT = 3
SYSTEMS = {"win32": "Windows", "linux": "Linux", "darwin": "macOS"}


def prepare(archive, wheels, work):
    with tarfile.open(archive, "r:gz") as src:
        if not all(m.isfile() or m.isdir() for m in src):
            raise ValueError("unexpected link or device in upstream fixture archive")
        src.extractall(work, filter="data")
    tests = work / "pysam-0.24.1" / "tests"
    for folder in ("pysam_data", "tabix_data", "cbcf_data"):
        if not (tests / folder / "all.stamp").is_file():
            raise ValueError(f"unbuilt upstream fixtures in {folder}")

    # The CRAM fixtures can name the Linux build host's reference. Provide
    # ex1.fa by digest on every runner so no host path or network is needed.
    cache = work / "refcache"
    cache.mkdir()
    for entry in (tests / "pysam_data" / "ex1.fa").read_bytes().split(b">")[1:]:
        seq = b"".join(entry.splitlines()[1:]).upper()
        (cache / hashlib.md5(seq, usedforsecurity=False).hexdigest()).write_bytes(seq)

    wheel, = wheels.resolve().glob("*.whl")
    venv = work / "venv"
    subprocess.run([sys.executable, "-m", "venv", "--without-pip", str(venv)], check=True)
    python = venv / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    subprocess.run([sys.executable, "-m", "pip", "--python", str(python), "install",
                    "pytest>=8,<10", str(wheel)], cwd=work, check=True)

    alias = work / "alias"
    (alias / "pysam").mkdir(parents=True)
    (alias / "pysam" / "__init__.py").write_text(
        "from rubam.compat import install_as_pysam\ninstall_as_pysam()\n", encoding="utf-8"
    )
    env = dict(os.environ, PYTHONPATH=str(alias),
               PYTEST_DISABLE_PLUGIN_AUTOLOAD="1", PYTHONDONTWRITEBYTECODE="1",
               REF_CACHE=str(cache / "%s"))
    for name in ("RUBAM_NATIVE_ONLY", "RUBAM_SAMTOOLS", "RUBAM_BCFTOOLS"):
        env.pop(name, None)
    verify = (
        "import pathlib, sys, pysam, rubam.compat\n"
        "assert pysam is rubam.compat.pysam\n"
        "assert pathlib.Path(rubam.__file__).resolve().is_relative_to(pathlib.Path(sys.prefix).resolve())\n"
        "print('Testing rubam', rubam.__version__, 'on Python', sys.version.split()[0])"
    )
    subprocess.run([str(python), "-B", "-c", verify], cwd=tests, env=env, check=True)
    # Exercise the installed wheel on each host, outside the upstream alias
    # and counts. -I excludes PYTHONPATH and the checkout from imports.
    local = Path(__file__).resolve().parents[2] / "tests"
    subprocess.run(
        [str(python), "-I", "-B", "-m", "pytest", "-q", "--tb=short",
         "--import-mode=importlib", "-p", "no:cacheprovider",
         str(local / "test_cram_interfaces.py"), str(local / "test_parallel_variants.py"),
         str(local / "test_wide_variant_stream.py")],
        cwd=work, env=dict(env, RUBAM_NATIVE_ONLY="1"), check=True, timeout=300,
    )
    return python, tests, env


def run_group(name, args, work, python, tests, env):
    xml = work / f"{name}.xml"
    cmd = [str(python), "-B", "-m", "pytest", "-q", "-rsf", "--tb=short", "-p", "no:cacheprovider",
           "-W", "error::pytest.PytestUnhandledThreadExceptionWarning"]
    if sys.platform == "linux":
        # Raw descriptor tests interact with pytest fd capture and fork.
        cmd.append("--capture=sys")
    options = dict(cwd=tests, stdin=subprocess.DEVNULL, timeout=600)
    if name == "external" and os.name == "nt":
        # Collect the actual test names, including parametrizations. Keep
        # exclusions separate from skips issued by the upstream tests.
        proc = subprocess.run(cmd + ["--collect-only", "--disable-warnings", *args], env=env, capture_output=True,
                              text=True, **options)
        print(proc.stdout, proc.stderr)
        proc.check_returncode()
        collected = set()
        for target in EXTERNAL:
            matches = {line for line in proc.stdout.splitlines()
                       if line == target or line.startswith((target + "::", target + "["))}
            if not matches:
                raise RuntimeError(f"no external cases collected for {target}")
            collected.update(matches)
        return [name, 0, 0, len(collected), 0]
    if name != "external":
        empty = work / "empty-path"
        empty.mkdir(exist_ok=True)
        env = dict(env, RUBAM_NATIVE_ONLY="1", PATH=str(empty))
        if name == "logging":
            env["PYTHONPATH"] += os.pathsep + str(Path(__file__).resolve().parent)
    try:
        proc = subprocess.run(cmd + [f"--junitxml={xml}", *args], env=env, **options)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"pytest timed out in {name}") from exc
    if proc.returncode not in (0, 1) or not xml.is_file():
        raise RuntimeError(f"pytest aborted in {name}, code {proc.returncode}")
    passed = skipped = failed = 0
    for case in ElementTree.parse(xml).iter("testcase"):
        if case.find("failure") is not None or case.find("error") is not None:
            failed += 1
        elif case.find("skipped") is not None:
            skipped += 1
        else:
            passed += 1
    if proc.returncode and not failed:
        raise RuntimeError(f"pytest failed outside a test in {name}, code {proc.returncode}")
    return [name, passed, skipped, 0, failed]


def publish(reports):
    lines = ["## Upstream pysam 0.24.1", "",
             "| System | Group | Passed | Skipped | Excluded | Failed or errored |",
             "| --- | --- | ---: | ---: | ---: | ---: |"]
    for system, groups in sorted(reports.items()):
        totals = [sum(counts) for counts in zip(*(row[1:] for row in groups))]
        for row in [*groups, ["**Total**", *totals]]:
            lines.append("| " + " | ".join(map(str, [system, *row])) + " |")
    lines.extend(["", "Excludes Cython compilation, C linking and type checking on every system.",
                  "Windows collects external-tool cases separately and applies the logging cleanup only to TestLogging.",
                  "Linux uses Python stream capture for the descriptor tests."])
    report = "\n".join(lines) + "\n"
    print(report)
    if path := os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(path, "a", encoding="utf-8") as out:
            out.write(report)
    for system, groups in reports.items():
        windows = system == "Windows"
        expected = {"native": (NATIVE_COUNT, 3), "external": (EXTERNAL_COUNT, 2)}
        if windows:
            expected.update(native=(NATIVE_COUNT - LOGGING_COUNT, 3), logging=(LOGGING_COUNT, 0))
        if sorted(row[0] for row in groups) != sorted(expected):
            raise RuntimeError(f"unexpected test groups for {system}")
        for name, passed, skipped, excluded, failed in groups:
            count, max_skips = expected[name]
            exclusions = EXTERNAL_COUNT if windows and name == "external" else 0
            if failed or skipped > max_skips or excluded != exclusions or passed + skipped + excluded != count:
                print(f"{system} {name} failed or changed coverage", file=sys.stderr)
                return 1
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fixtures-archive", "wheel-dir", "work-dir", "summary-json", "summarize"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    if args.summarize:
        reports = {}
        for file in args.summarize.glob("compat-summary-*.json"):
            report = json.loads(file.read_text(encoding="utf-8"))
            if len(report) != 1 or reports.keys() & report.keys():
                raise RuntimeError(f"unexpected or duplicate platform summary in {file.name}")
            reports.update(report)
        status = publish(reports)
        if set(reports) != set(SYSTEMS.values()):
            raise RuntimeError(f"missing or unexpected summaries for {set(SYSTEMS.values()) ^ set(reports)}")
        return status
    if not all((args.fixtures_archive, args.wheel_dir, args.work_dir, args.summary_json)):
        parser.error("provide the fixtures, wheel and work directories and a summary path")
    args.work_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(dir=args.work_dir.resolve()))
    runner = prepare(args.fixtures_archive, args.wheel_dir, work)
    core = [f"--ignore={file}" for file in IGNORE]
    core.extend(f"--deselect={target}" for target in EXTERNAL)
    if os.name == "nt":
        core.append(f"--deselect={LOGGING}")
    groups = [run_group("native", core, work, *runner),
              run_group("external", EXTERNAL, work, *runner)]
    if os.name == "nt":
        groups.append(run_group("logging", ["-p", "close_test_log", LOGGING], work, *runner))
    reports = {SYSTEMS[sys.platform]: groups}
    args.summary_json.write_text(json.dumps(reports), encoding="utf-8")
    return publish(reports)


if __name__ == "__main__":
    sys.exit(main())

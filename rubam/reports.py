"""Local validation reports. Only panel output includes genomic labels."""
from __future__ import annotations

from collections import Counter, defaultdict
import json
import os
from pathlib import Path

from ._rubam import AlignmentFile, VariantFile, __version__, get_depths


def _version_key(version):
    return version.replace("-alpha.", "a").replace("-beta.", "b").replace("-rc.", "rc")


def doctor_cli(args):
    """Emit only reviewed fields. Exceptions and paths may contain identifiers."""
    # Imported here, as they would make `import rubam` twice as long.
    from importlib import metadata, util
    import platform
    import sysconfig
    from .compat.pysam import _commands

    try:
        installed = metadata.version("rubam")
    except metadata.PackageNotFoundError:
        installed = None
    try:
        native_only = _commands.native_only()
    except ValueError:
        native_only = None
    # platform.machine() can start cmd.exe to query the Windows version.
    # Use the interpreter's build target on Windows, even in a fresh process.
    if os.name == "nt":
        architecture = sysconfig.get_platform().partition("-")[2].upper() or "x86"
    else:
        architecture = os.uname().machine
    report = {
        "extension": __version__, "distribution": installed,
        "version_match": installed == _version_key(__version__),
        "architecture": architecture, "python": platform.python_version(),
        "native_tabix": True, "numpy": util.find_spec("numpy") is not None,
        "native_only": native_only,
        "native_commands": _commands.NATIVE_COMMANDS,
        "executables": {
            name: bool(_commands._find(_commands.program_name(name)))
            for name in ("rubam-samtools", "rubam-bcftools", "samtools", "bcftools")
        },
        "files": [],
    }
    if native_only is None:
        report["configuration_error"] = "RUBAM_NATIVE_ONLY must be 0 or 1"
    reference = None
    if args.reference:
        try:
            if not Path(args.reference).is_file():
                raise OSError
            with open(args.reference + ".fai", encoding="utf-8") as fh:
                reference = {row[0]: int(row[1]) for row in (line.split("\t") for line in fh)}
            report["reference"] = bool(reference)
        except (OSError, ValueError, IndexError):
            report["reference"] = False
    ok = native_only is not None and report["version_match"] and report.get("reference", True)
    for name in args.paths:
        item = {"readable": False}
        report["files"].append(item)
        try:
            path = Path(name)
            suffixes = {".bam": [".bai", ".csi"], ".cram": [".crai"], ".bcf": [".csi"],
                        ".gz": [".tbi", ".csi"], ".vcf": []}[path.suffix.lower()]
            index = next((Path(name + ext) for ext in suffixes if Path(name + ext).is_file()), None)
            item["index"] = "missing" if suffixes else "not_required"
            if index:
                item["index"] = ("older" if index.stat().st_mtime_ns < path.stat().st_mtime_ns
                                 else "present")
            if path.suffix.lower() in (".bam", ".cram"):
                with AlignmentFile(name, reference_filename=args.reference) as handle:
                    item["contigs"] = len(handle.references)
                    if reference is not None:
                        item["compatible"] = all(reference.get(c) == n for c, n in
                                                 zip(handle.references, handle.lengths))
            else:
                with VariantFile(name) as handle:
                    item["contigs"] = len(handle.header.contigs)
                    if reference is not None:
                        item["compatible"] = all(c in reference for c in handle.header.contigs)
            item["readable"] = True
        except (OSError, ValueError, KeyError, TypeError):
            pass
        ok &= item["readable"] and item.get("index") in ("present", "not_required") and item.get("compatible", True)
    print(json.dumps(report, sort_keys=True))
    return int(not ok)


def verify_export(path, *, expected_samples):
    """Read the entire export. This checks column counts, never anonymity."""
    count = 0
    info = False
    with VariantFile(os.fspath(path)) as f:
        names = f.header.samples
        if len(names) != expected_samples:
            raise ValueError("unexpected number of samples")
        metadata_groups = f.metadata_groups
        for record in f:
            if tuple(record.samples) != names or record.sample_columns != len(names):
                raise ValueError("inconsistent sample columns")
            info |= bool(set(record.info) - {"END"})
            count += 1
    return {"extension": __version__, "samples": len(names), "records": count,
            "custom_header_groups": metadata_groups, "info_beyond_end": info,
            "anonymity_verified": False}


def export_cli(args):
    try:
        print(json.dumps(verify_export(args.path, expected_samples=args.expected_samples)))
    except (OSError, ValueError, TypeError):
        print(json.dumps({"error": "unreadable export or unexpected columns"}))
        return 1
    return 0


def _summary(bam, regions, thresholds, options):
    hist, low = Counter(), []
    for chrom, start, end in regions:
        for lo in range(start, end, 100000):
            _, depths = get_depths(bam, chrom, lo + 1, min(lo + 100000, end), **options)
            hist.update(depths)
            for i, d in enumerate(depths, lo):
                if d >= thresholds[0]:
                    continue
                if low and low[-1][0] == chrom and low[-1][2] == i:
                    low[-1][2] += 1
                else:
                    low.append([chrom, i, i + 1])
    n = sum(hist.values())
    def at(k):
        for d in sorted(hist):
            k -= hist[d]
            if k < 0:
                return d
    return {"bases": n, "median": (at((n - 1) // 2) + at(n // 2)) / 2 if n else None,
            "percent": {str(t): 100 * sum(v for d, v in hist.items() if d >= t) / n
                        if n else None for t in thresholds}, "low": low}


def panel_coverage(bam, bed, *, thresholds=(10, 20, 30), min_mapq=0, min_bq=13, num_threads=4):
    """BED columns 1-4. Merge overlaps per gene. Low runs are below the smallest threshold."""
    thresholds = sorted(set(thresholds))
    if not thresholds or any(not isinstance(t, int) or t < 0 for t in thresholds):
        raise ValueError("expected nonnegative integer thresholds")
    options = dict(min_mapq=min_mapq, min_bq=min_bq, num_threads=num_threads, max_depth=2**32-1)
    groups, rows = defaultdict(list), []
    with AlignmentFile(bam) as f:
        lengths = dict(zip(f.references, f.lengths))
    with open(bed, encoding="utf-8") as fh:
        for i, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            try:
                chrom, a, b = fields[:3]
                start, end = int(a), int(b)
                if not 0 <= start <= end <= lengths[chrom]:
                    raise ValueError
            except (KeyError, ValueError):
                raise ValueError(f"Invalid BED interval on line {i}") from None
            name = fields[3] if len(fields) >= 4 else None
            region = (chrom, start, end)
            if name:
                groups[name].append(region)
            rows.append(dict(contig=chrom, start=start, end=end, gene=name,
                             **_summary(bam, [region], thresholds, options)))
    genes = {}
    for gene, regions in groups.items():
        merged = []
        for c, a, b in sorted(regions):
            if merged and merged[-1][0] == c and a <= merged[-1][2]:
                merged[-1][2] = max(merged[-1][2], b)
            else:
                merged.append([c, a, b])
        genes[gene] = _summary(bam, merged, thresholds, options)
    return {"intervals": rows, "genes": genes, "filters": options, "thresholds": thresholds}


def panel_cli(args):
    print(json.dumps(panel_coverage(args.bam, args.bed, thresholds=args.thresholds)))
    return 0

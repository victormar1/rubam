"""Remove local Cargo build URIs from unsigned wheels before distribution."""
import base64
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import zipfile


def clean_sbom(data):
    doc = json.loads(data)
    root = doc["metadata"]["component"]
    ref = root.get("bom-ref", "")
    if ref.startswith("path+file://"):
        package = "pkg:cargo/{}@{}".format(root["name"], root["version"])

        def rewrite(value):
            if isinstance(value, dict):
                return {k: rewrite(v) for k, v in value.items()}
            if isinstance(value, list):
                return [rewrite(v) for v in value]
            if isinstance(value, str):
                if value == ref or value.startswith(ref + " "):
                    return package + value[len(ref):]
                if value.startswith(package + "?download_url=file:"):
                    _, sep, target = value.partition("#")
                    return package + sep + target
            return value

        data = (json.dumps(rewrite(doc), indent=2, ensure_ascii=False) + "\n").encode()
    if b"file://" in data.lower() or b"file%3a" in data.lower():
        raise ValueError("unresolved local URI in SBOM")
    return data


def prepare(path):
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        with zipfile.ZipFile(path) as src, zipfile.ZipFile(staged, "w") as dest:
            names = src.namelist()
            if len(set(names)) != len(names) or any(
                n.endswith(("/RECORD.jws", "/RECORD.p7s")) for n in names
            ):
                raise ValueError("duplicate wheel members or already signed")
            record, = (n for n in names if n.endswith(".dist-info/RECORD"))
            rows = list(csv.reader(io.StringIO(src.read(record).decode())))
            entries = {row[0]: row for row in rows}
            if len(entries) != len(rows) or set(entries) != set(names):
                raise ValueError("unexpected wheel manifest")
            seen = False
            for member in src.infolist():
                name = member.filename
                if name == record:
                    continue
                data = src.read(name)
                if "/sboms/" in name and name.endswith(".cyclonedx.json"):
                    data = clean_sbom(data)
                    digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest())
                    entries[name][1:] = ["sha256=" + digest.decode().rstrip("="), str(len(data))]
                    seen = True
                dest.writestr(member, data)
            if not seen:
                raise ValueError("missing CycloneDX SBOM")
            buf = io.StringIO(newline="")
            csv.writer(buf, lineterminator="\n").writerows(rows)
            dest.writestr(src.getinfo(record), buf.getvalue().encode())
        staged.replace(path)


if __name__ == "__main__":
    wheels = list(Path(sys.argv[1]).glob("*.whl"))
    if not wheels:
        raise SystemExit("no wheels found")
    for wheel in wheels:
        prepare(wheel)

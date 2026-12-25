#!/usr/bin/env python3
"""Prepare new, explicit tag names in a clean checkout before signing the batch."""

from pathlib import Path
import io
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from paper_release import ROOT, build, ensure, receipt
from opentimestamps.core.timestamp import DetachedTimestampFile
from opentimestamps.core.serialize import StreamDeserializationContext


def check_certificate(payload, raw):
    receipt(payload, raw)
    parsed = DetachedTimestampFile.deserialize(StreamDeserializationContext(io.BytesIO(raw)))
    ensure(list(parsed.timestamp.all_attestations()), "No calendar attestations")


def prepare(tags):
    ensure(1 <= len(tags) <= 30 and len(set(tags)) == len(tags), "Invalid tag list")
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        manifests = []
        for tag in tags:
            assets = build(tag)
            ensure(not (ROOT / "timestamps/releases" / tag).exists(), f"Existing folder for {tag}")
            check_certificate(assets[tag + ".pdf"], assets[tag + ".pdf.ots"])
            dest = base / tag
            dest.mkdir()
            for name, payload in assets.items():
                if name.endswith(".sha256"):
                    (dest / name).write_bytes(payload)
            manifests.append(dest / (tag + "-assets.sha256"))
        subprocess.run(["ots", "stamp", *map(str, manifests)], check=True, timeout=180)
        for tag, m in zip(tags, manifests):
            check_certificate(m.read_bytes(), Path(str(m) + ".ots").read_bytes())
            rebuilt = build(tag)
            ensure(rebuilt[m.name] == m.read_bytes(), "Build not reproducible")
            print("Prepared", tag, len(rebuilt[tag + "-files.sha256"].splitlines()), "entries")
        for tag in tags:
            shutil.copytree(base / tag, ROOT / "timestamps/releases" / tag)
        (ROOT / "timestamps/release-batch.txt").write_text(",".join(tags) + "\n")


if __name__ == "__main__":
    prepare(sys.argv[1:])

"""Verify the PC-91556 original ZIP or unpacked directory, entirely read-only.
No execution of any file from the archive. Python 3.9+ standard library.
"""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(data):
    return sha256(data).hexdigest()


def inspect(read):
    manifest = read("SHA256SUMS")
    require(digest(manifest) ==
            "00498add6e2e9b39cc842a40cfb3f02fac4395511d979ff97d04c93ada49ee1e",
            "Expected the original PC-91556 SHA256SUMS at commit 831d8a31")
    files = {}
    # The pinned manifest fixes the exact paths before any entry is read.
    for line in manifest.decode("ascii").splitlines():
        expected, name = line.split("  ", 1)
        files[name] = read(name)
        require(digest(files[name]) == expected, "Digest mismatch for " + name)
    print("PC-91556 original manifest and", len(files), "file hashes verified.")
    proof = files["proof.md"]
    print("Released proof.md", len(proof), "bytes", digest(proof))
    import json
    meta = json.loads(files["trajectory/manifest.json"])
    excerpt = files["trajectory/session.jsonl"]
    call, result = [json.loads(line) for line in excerpt.splitlines()]
    require(meta["complete"] is False and meta["events"] == 2, "Excerpt scope")
    require(meta["sources"][0]["sha256"] == digest(excerpt), "Excerpt hash")
    require((call["type"], result["type"]) == ("tool_call", "tool_result")
            and call["call_id"] == result["call_id"], "Event pair")
    require(call["text"] == "python -I -B check.py", "Recorded command")
    require(call["t"] == meta["started"] == "2026-12-31T10:04:46Z"
            and result["t"] == meta["ended"] == "2026-12-31T10:04:48Z", "Record times")
    output = result["text"].encode("utf-8")
    require(output == files["check.txt"], "Recorded output")
    print("Excerpt", call["t"], "through", result["t"])
    print("Command", call["text"], " | check.py SHA-256", digest(files["check.py"]))
    print("Result matches check.txt exactly.")
    print("Times refer to the released excerpt only. No earlier run is certified.")
    for name in ("audit-lower.md", "audit-upper.md"):
        require(digest(proof).upper().encode() in files[name], name)
    require(digest(files["check.py"]).upper().encode() in files["audit-upper.md"],
            "Upper review script hash")
    print("Both audit digests match proof.md. The upper audit also matches check.py.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path,
                        help="original PC-91556-reproducibility.zip or its unpacked root")
    source = parser.parse_args().original
    if source.is_dir():
        inspect(lambda name: (source / name).read_bytes())
    else:
        with ZipFile(source) as archive:
            inspect(archive.read)

"""Verify the PC-91550 original ZIP or unpacked directory, entirely read-only.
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
            "f4628bb669176a70e875bda105424a1c659b968a6d9e22454a8dd325ba8ed158",
            "Expected the original PC-91550 SHA256SUMS at commit 831d8a31")
    files = {}
    # The pinned manifest fixes the exact paths before any entry is read.
    for line in manifest.decode("ascii").splitlines():
        expected, name = line.split("  ", 1)
        files[name] = read(name)
        require(digest(files[name]) == expected, "Digest mismatch for " + name)
    print("PC-91550 original manifest and", len(files), "file hashes verified.")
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
    require(call["t"] == meta["started"] == "2026-12-31T09:57:35Z"
            and result["t"] == meta["ended"] == "2026-12-31T09:57:36Z", "Record times")
    output = result["text"].encode("utf-8")
    require(output == files["check_output.txt"], "Recorded output")
    print("Excerpt", call["t"], "through", result["t"])
    print("Command", call["text"], " | check.py SHA-256", digest(files["check.py"]))
    print("Result matches check_output.txt exactly.")
    print("Times refer to the released excerpt only. No earlier run is certified.")
    require(output in files["log.md"], "Log output")
    print("The same three output lines occur in log.md.")
    text = proof.splitlines(keepends=True)
    # Remove exactly two complete insertions, including their following spaces.
    edits = {
        77: b"Set the quotient to zero on the nonnegative diagonal. ",
        183: (b"In the contour formula at the origin, the old clusters stay away "
              b"from zero, so the weight $s e^{-2s\\sqrt{-z}}$ with $s=1/(1+t)$ "
              b"is smooth in the perturbation and the form resolvent is "
              b"differentiable there. "),
    }
    for number, addition in edits.items():
        require(text[number-1].count(addition) == 1, "Line " + str(number))
        text[number-1] = text[number-1].replace(addition, b"", 1)
    reviewed = b"".join(text)
    require(digest(reviewed) ==
            "5427fab831526776ae57f80d5488166e129a630d0e8f8f6d422cee6952588642",
            "Pre-clarification manuscript")
    require(digest(reviewed)[:12].encode() in files["review.md"], "Review prefix")
    print("Reconstructed earlier proof", len(reviewed), "bytes", digest(reviewed))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path,
                        help="original PC-91550-reproducibility.zip or its unpacked root")
    source = parser.parse_args().original
    if source.is_dir():
        inspect(lambda name: (source / name).read_bytes())
    else:
        with ZipFile(source) as archive:
            inspect(archive.read)

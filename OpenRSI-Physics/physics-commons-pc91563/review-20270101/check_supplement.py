"""Verify the PC-91563 original ZIP or unpacked directory, entirely read-only.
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
            "6d611b0c9c52dbe6c15bf9a25faccc166a13cfbd2ece44ec796fbc7182c0ce9f",
            "Expected the original PC-91563 SHA256SUMS at commit 831d8a31")
    files = {}
    # The pinned manifest fixes the exact paths before any entry is read.
    for line in manifest.decode("ascii").splitlines():
        expected, name = line.split("  ", 1)
        files[name] = read(name)
        require(digest(files[name]) == expected, "Digest mismatch for " + name)
    print("PC-91563 original manifest and", len(files), "file hashes verified.")
    proof = files["proof.md"]
    print("Released proof.md", len(proof), "bytes", digest(proof))
    lines = proof.splitlines(keepends=True)
    require(b"F_B(" in lines[146], "Expected transfer identity on line 147")
    for number in (146, 148):
        require(lines[number-1] == b"$$\n", "Delimiter at line " + str(number))
        lines[number-1] = b"$\n"
    audited = b"".join(lines)
    expected = "f149f7affad0b963240ea0c709d168b664ad67bedf65736f7d8e24c5cf97ed35"
    require(expected.upper().encode() in files["audit.md"], "Audit citation")
    require(len(audited) == 14498 and digest(audited) == expected, "Audited proof")
    print("Reconstructed audited manuscript", len(audited), "bytes", digest(audited))
    # The single terminal LF matters. Check that deleting or doubling it fails.
    require(audited.endswith(b"\n") and not audited.endswith(b"\n\n"), "Final LF")
    require(digest(audited[:-1]) != expected and digest(audited+b"\n") != expected,
            "Final newline controls")
    for number in (146, 148):
        lines[number-1] = b"$$\n"
    require(b"".join(lines) == proof, "Forward byte comparison")
    print("Only lines 146 and 148 change. Terminal LF preserved. Both controls passed.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path,
                        help="original PC-91563-reproducibility.zip or its unpacked root")
    source = parser.parse_args().original
    if source.is_dir():
        inspect(lambda name: (source / name).read_bytes())
    else:
        with ZipFile(source) as archive:
            inspect(archive.read)

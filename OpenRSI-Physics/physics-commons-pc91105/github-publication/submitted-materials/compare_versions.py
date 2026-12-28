"""Reconstruct the audited Python file in memory and compare the two checksums."""
from pathlib import Path
from hashlib import sha256

released = Path(__file__).with_name("check.py").read_bytes()
audited = released + b"\n"
for data, expected in (
    (released, "4288f6e6101047968520cd86fd77d5f0292f2e67bf12eca2fbfc7c48ab60206a"),
    (audited, "f87f54b4b61227834d33bae500ea92bf184350ff25f6415c46351242263dc739"),
):
    if sha256(data).hexdigest() != expected:
        raise ValueError("Unexpected check.py version or line endings")
    print(len(data), expected)

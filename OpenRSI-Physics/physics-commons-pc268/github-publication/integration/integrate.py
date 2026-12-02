"""Merge only the PC-268 source material into a copy of the physics repository."""

import argparse
import hashlib
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
WORK = HERE.parent
SOURCE = "OpenRSI-Physics/physics-commons-pc268"
FIELD = "quantum-information"
SLUG = "pc268-ree-negativity"
FIGURE = "pc268-negativity-bounds"
TITLE = "The minimum relative entropy of entanglement at fixed two-qubit negativity"
PAGE = f"https://gawakkyu0603-bit.github.io/physics/en/{FIELD}/{SLUG}/index.html"
ORIGINAL_BLOBS = {
    "LICENSE-APACHE-2.0.txt": "d645695673349e3947e8e5ae42332d0ac3164cd7",
    "README.md": "32a13ea7efdd630933aab00c89aa059d3b3c1752",
    "log.md": "9e5db674007d9d750e4999018b66b05046734f8b",
    "proof.md": "fbd212b8c8a8446c020c395021ee90dee39c8cc8",
    "verification.txt": "b05dc129aa0a0c16e0c76a6a48a174aa588bd673",
    "verify_envelope.py": "dcd19abf42ce0cd2c27ca124860bad8e55517a2e",
    "verify_horodecki.py": "1f7deb71e7477dad158392deb5fc89851ec30928",
}


def append_section(planned, repo, relative, marker, block):
    """Preserve the original encoding and line endings when adding an index entry."""
    path = repo / relative
    raw = path.read_bytes() if path.exists() else b""
    newline = b"\r\n" if b"\r\n" in raw else b"\n"
    addition = block.encode().replace(b"\n", newline)
    if marker.encode() in raw:
        if addition not in raw:
            raise ValueError(f"Reconcile an existing PC-268 reference in {relative}.")
        return
    separator = b"" if not raw else (newline if raw.endswith(newline) else 2*newline)
    planned[relative] = raw + separator + addition


def add_entry(entries, value, keys):
    existing = [e for e in entries if all(e.get(k) == value.get(k) for k in keys)]
    if not existing:
        entries.append(value)
    elif existing != [value]:
        raise ValueError(f"Conflicting existing catalog entry: {value['slug']}")


def integrate(repo, originals, paper, guides, state_path):
    repo = repo.resolve()
    catalog_path = "site-src/catalog.json"
    catalog_raw = (repo / catalog_path).read_bytes()
    catalog = json.loads(catalog_raw)
    if (catalog["owner"], catalog["repository"]) != ("gawakkyu0603-bit", "physics"):
        raise ValueError("Unexpected destination repository.")
    state = json.loads(state_path.read_text(encoding="utf8")) if state_path.exists() else {}
    prior = state.get("files", {}) if state.get("checkout") == str(repo) else {}
    planned = {}
    paper_files = {f"{SOURCE}/materials/paper/{p}": paper/p for p in
                   ("main.pdf", "main.tex", "submission-record.tex", "BUILD.md")}
    paper_files[f"{SOURCE}/reading-guides/COVERAGE.md"] = guides/"COVERAGE.md"
    for audience in ("general", "student", "expert"):
        name = f"{SLUG}-{audience}-en.html"
        paper_files["site-src/content/" + name] = guides/name
    for extension in ("svg", "json"):
        name = f"{FIGURE}.{extension}"
        paper_files["site-src/figures/" + name] = guides/name
    for name, expected in ORIGINAL_BLOBS.items():
        data = (originals/name).read_bytes()
        header = f"blob {len(data)}\0".encode()
        if hashlib.sha1(header + data).hexdigest() != expected:
            raise ValueError(f"Original differs from the published Git blob: {name}")
        paper_files[f"{SOURCE}/{name}"] = originals/name
    owned = {}
    for dest, src in paper_files.items():
        data = src.read_bytes()
        target = repo/dest
        if target.exists() and target.read_bytes() != data:
            if hashlib.sha256(target.read_bytes()).hexdigest() != prior.get(dest):
                raise ValueError(f"Would overwrite an unrelated file: {dest}")
        owned[dest] = hashlib.sha256(data).hexdigest()
        planned[dest] = data

    add_entry(catalog["fields"], {
        "slug": FIELD, "name": {"en": "Quantum information"},
        "summary": {"en": "Entanglement, quantum states and information-theoretic bounds."}
    }, ["slug"])
    add_entry(catalog["papers"], {
        "slug": SLUG, "field": FIELD, "title": TITLE, "author": "Yohtaro Soga",
        "version": "1", "source_path": SOURCE, "content_prefix": SLUG + "-",
        "languages": ["en"], "audiences": ["general", "student", "expert"],
        "summary": {"en": "A sharp two-qubit entanglement bound, a classification of the states attaining it, and a stronger bound for states with an unbalanced partial-transpose witness."},
        "scope": {"en": ["At fixed negativity the single-copy relative entropy of entanglement has a sharp lower bound. Every entangled state that attains it is locally equivalent to a Bell-diagonal state.",
                           "The maximum at fixed negativity and a closed formula for arbitrary two-qubit inputs remain outside this result."]},
        "hero_figure": FIGURE,
        "documents": [{"id": "main", "label": "Manuscript PDF",
                       "path": f"downloads/{SLUG}.pdf",
                       "source_path": f"{SOURCE}/materials/paper/main.pdf"}],
    }, ["field", "slug", "version"])
    if json.loads(catalog_raw) != catalog:
        newline = "\r\n" if b"\r\n" in catalog_raw else "\n"
        planned[catalog_path] = (json.dumps(catalog, ensure_ascii=False, indent=2) + "\n").replace("\n", newline).encode()
    append_section(planned, repo, "README.md", SOURCE, f"""## Quantum information

[OpenRSI-Physics research materials](OpenRSI-Physics/README.md)

| Research | Scope | Materials |
| --- | --- | --- |
| [{TITLE}]({SOURCE}/README.md) | A sharp lower bound at fixed negativity, all states attaining it, and a state-dependent refinement. | [Reading guides]({PAGE}) · [PDF]({SOURCE}/materials/paper/main.pdf) · [LaTeX source]({SOURCE}/materials/paper/main.tex) |
""")
    append_section(planned, repo, "OpenRSI-Physics/README.md", "physics-commons-pc268", f"""## Quantum information

[PC-268. {TITLE}](physics-commons-pc268/README.md)

The paper determines the minimum single-copy relative entropy of entanglement at fixed two-qubit negativity and identifies all entangled states attaining it. [Read the paper](physics-commons-pc268/materials/paper/main.pdf) · [English reading guides]({PAGE}) · [Reproduction code](physics-commons-pc268/verify_envelope.py)
""")
    field_index = "OpenRSI-Physics/README.md"
    if field_index in planned and not (repo/field_index).exists():
        planned[field_index] = b"# OpenRSI-Physics research\n\n" + planned[field_index]
    append_section(planned, repo, "site-src/COVERAGE.md", SOURCE, f"""## Quantum information

[{TITLE}](../{SOURCE}/reading-guides/COVERAGE.md)
""")
    changed = []
    for name, data in planned.items():
        target = repo/name
        if not target.resolve().is_relative_to(repo):
            raise ValueError(f"Destination escapes checkout: {name}")
        if not target.exists() or target.read_bytes() != data:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            changed.append(name)
    state_path.parent.mkdir(parents=True, exist_ok=True)
    state_path.write_text(json.dumps({"checkout": str(repo), "files": owned}, indent=2) + "\n", encoding="utf8")
    print(json.dumps({"merged": changed, "original_git_blobs_checked": len(ORIGINAL_BLOBS)}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=WORK/"secondary-base")
    parser.add_argument("--originals", type=Path, default=WORK.parent/"outputs"/"PC-268")
    parser.add_argument("--paper", type=Path, default=WORK/"secondary-paper")
    parser.add_argument("--guides", type=Path, default=WORK/"secondary-guides")
    parser.add_argument("--state", type=Path, default=HERE/"merge-state.json")
    a = parser.parse_args()
    integrate(a.repo, a.originals, a.paper, a.guides, a.state)

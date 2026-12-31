#!/usr/bin/env python3
"""Build or check one paper's reproducible, byte-preserving release assets."""

import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import subprocess
import zipfile

MAGIC = bytes.fromhex("004f70656e54696d657374616d7073000050726f6f6600bf89e2e884e892940108")
ROOT = Path(__file__).resolve().parents[1]


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sums(files):
    return "".join(f"{sha(files[name])}  {name}\n" for name in sorted(files)).encode()


def tracked(dirname):
    raw = subprocess.check_output(["git", "ls-files", "-z", "--", dirname], cwd=ROOT)
    return sorted(x.decode() for x in raw.split(b"\0") if x)


def read(path):
    p = ROOT / path
    ensure(p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(ROOT), path)
    return p.read_bytes()


def pack(files):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_STORED) as z:
        for path, data in sorted(files.items()):
            info = zipfile.ZipInfo(path, (1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            mode = 0o100755 if (ROOT / path).is_file() and (ROOT / path).stat().st_mode & 0o111 else 0o100644
            info.external_attr = mode << 16
            z.writestr(info, data)
    with zipfile.ZipFile(buf) as z:
        ensure(z.testzip() is None and sorted(z.namelist()) == sorted(files), "Invalid archive")
        for n, data in files.items():
            ensure(z.read(n) == data, n)
    return buf.getvalue()


def receipt(data, proof):
    ensure(proof.startswith(MAGIC + hashlib.sha256(data).digest()) and
           len(proof) > len(MAGIC) + 32, "Wrong detached timestamp digest")


def build(tag):
    matches = []
    for date in ("20261229", "20261230", "20261231"):
        editions = json.loads(read(f"timestamps/editions-{date}/distributions.json"))
        if tag in editions:
            matches.append((editions[tag], date))
    ensure(len(matches) <= 1, f"Duplicate distribution tag {tag}")
    if matches:
        return supplemented(tag, *matches[0])
    match = re.fullmatch(r"(ostqd-(\d{2,})|dctc)-v([1-9]\d*)", tag)
    ensure(match, f"Invalid paper release tag {tag!r}")
    papers = json.loads(read("site-src/catalog.json"))["papers"]
    if match[1] == "dctc":
        candidates = [p for p in papers if p["slug"] == "dctc-schur-weyl" and p["field"] == "independent-letters"]
    else:
        ensure(match[2] == f"{int(match[2]):02d}", "Non-canonical paper number")
        candidates = [p for p in papers if p.get("series") == "ostqd"
                      and p["field"] == "quantum-gravity" and p["series_order"] == int(match[2])]
    ensure(len(candidates) == 1, "Unknown or ambiguous paper")
    p = candidates[0]
    doc = next(d for d in p["documents"] if d["id"] == "main")
    src = doc["source_path"]
    parts = PurePosixPath(src).parts
    ensure(len(parts) == 5 and parts[0] == p["field"] and parts[1] not in (".", "..")
           and parts[2] in ("v1", "materials") and parts[3:] == ("paper", "main.pdf"), src)
    root = "/".join(parts[:2]) + "/"
    names = tracked(root)
    ensure(src in names and root + "CITATION.cff" in names, "Missing PDF or citation record")
    files = {}
    for path in names:
        ensure(path.startswith(root) and not re.search(r"[\r\n\\]", path) and ".." not in PurePosixPath(path).parts, path)
        files[path] = read(path)
    pdf = files[src]
    ensure(pdf.startswith(b"%PDF-") and pdf == read("docs/" + doc["path"])
           and sha(pdf) == doc["sha256"], f"PDF mismatch for {tag}")
    proofname = "timestamps/" + p["slug"] + ".pdf.ots"
    proof = read(proofname)
    receipt(pdf, proof)
    files[proofname] = proof
    catalog = read("timestamps/README.md").decode().splitlines()
    row, = (line for line in catalog if line.startswith("| [")
            and "https://aixiv.science/abs/" in line and f"../docs/{doc['path']})" in line)
    urls = re.findall(r"\((https://aixiv\.science/abs/aixiv\.\d{6}\.\d{6}(?:v\d+\.\d+)?)\)", row)
    ensure(len(urls) >= 2 and all(v.startswith(urls[0] + "v") for v in urls[1:]), "aiXiv record mismatch")
    home = f"https://gawakkyu0603-bit.github.io/physics/en/{p['field']}/{p['slug']}/index.html"
    captures = re.findall(r"\((https://web\.archive\.org/web/\d{14}/(https://[^)]+))\)",
                          read("timestamps/wayback.md").decode())
    records = []
    for url in [home] + urls:
        snapshots = sorted(set(link for link, target in captures if target == url))
        ensure(snapshots, "Missing archive for " + url)
        records.append({"url": url, "captures": snapshots})
    meta = {"tag": tag, "title": p["title"], "paper": src, "sha256": sha(pdf),
            "pdf_receipt": proofname, "public_pages": records}
    # A submission can have a byline distinct from the repository PDF.
    for url in urls[1:]:
        name = "timestamps/" + url.rsplit("/", 1)[1] + ".pdf.ots"
        if (ROOT / name).is_file():
            extra = read(name)
            digest = extra[len(MAGIC):len(MAGIC)+32].hex()
            ensure(extra.startswith(MAGIC) and len(digest) == 64 and
                   any(digest in line and name in line for line in catalog), name)
            files[name] = extra
            meta.setdefault("separate_submission_receipts", []).append(
                {"edition": url, "sha256": digest, "receipt": name})
    return distribution(tag, files, meta, pdf, proof)


def supplemented(tag, folder, date):
    """Build one date-specific edition without replacing the canonical source."""
    ensure(re.fullmatch(r"(?:quantum-gravity|independent-letters|OpenRSI-Physics)/[a-z0-9-]+", folder), folder)
    record = f"{folder}/supplement-{date}/edition.json"
    meta = json.loads(read(record))
    ensure(meta["date"] == f"{date[:4]}-{date[4:6]}-{date[6:]}", "Edition date mismatch")
    name = meta["paper"]
    prefix = "dctc" if name == "D-CTC" else name.lower()
    ensure(tag.rsplit("-v", 1)[0] == prefix and meta["folder"] == folder, tag)
    paths = tracked(folder + "/")
    ensure(record in paths and folder + "/README.md" in paths, "Missing source records")
    files = {}
    for path in paths:
        ensure(path.startswith(folder + "/") and not re.search(r"[\r\n\\]", path)
               and ".." not in PurePosixPath(path).parts, path)
        files[path] = read(path)
    pdfpath = f"docs/downloads/editions-{date}/{name}.pdf"
    proofpath = f"timestamps/editions-{date}/{name}.pdf.ots"
    ensure(meta["pdf"] == pdfpath and meta["receipt"] == proofpath, tag)
    pdf = read(pdfpath)
    proof = read(proofpath)
    ensure(pdf.startswith(b"%PDF-") and sha(pdf) == meta["sha256"], tag)
    receipt(pdf, proof)
    files[pdfpath] = pdf
    files[proofpath] = proof
    if "verification_archive" in meta:
        archive = pdfpath[:-4] + ".zip"
        ensure(meta["verification_archive"] == archive, "Unexpected verification archive")
        files[archive] = read(archive)
        ensure(sha(files[archive]) == meta["verification_sha256"], "Verification archive mismatch")
        with zipfile.ZipFile(io.BytesIO(files[archive])) as source:
            required = ["check.py", "check-output.txt", "solution.md"]
            if tag == "pc-90992-v2":
                required.append("LICENSE-APACHE-2.0.txt")
                ensure(source.read("check_shift.py") == files[f"{folder}/supplement-{date}/check_shift.py"],
                       "Stale shift check")
            else:
                required.extend(["check_intervals.py", "check-bins.txt", "check-intervals-output.txt"])
            for item in required:
                ensure(source.read(item) == files[folder + "/" + item], f"Stale {item}")
            tex = name + ".tex"
            ensure(source.read(tex) == files[f"{folder}/supplement-{date}/{tex}"], "Stale manuscript")
    if tag == "pc-90992-v2":
        edition = "aixiv.261227.000010v1.2"
        corrected = f"timestamps/openrsi-physics/{edition}.pdf.ots"
        ensure(meta["corrected_aiXiv"] == edition and meta["corrected_aiXiv_receipt"] == corrected
               and meta["corrected_aiXiv_url"] == "https://aixiv.science/abs/" + edition
               and meta["corrected_aiXiv_pdf"] == f"https://aixiv.science/pdf/{edition}.pdf"
               and meta["corrected_aiXiv_sha256"] == sha(pdf), "Wrong corrected edition")
        ensure(files[f"{folder}/aixiv/v1.2/{name}.pdf"] == pdf and read(corrected) == proof
               and files[f"{folder}/aixiv/v1.2/{name}.tex"] == files[f"{folder}/supplement-{date}/{name}.tex"],
               "Corrected distribution differs from aiXiv")
        files[corrected] = proof
    submitted = meta["aiXiv_receipt"]
    ensure(re.fullmatch(r"timestamps/(?:openrsi-physics/)?[a-z0-9.-]+\.pdf\.ots", submitted), submitted)
    original = read(submitted)
    ensure(original.startswith(MAGIC + bytes.fromhex(meta["aiXiv_sha256"])), "Wrong submission receipt")
    files[submitted] = original
    guide = meta["guide"]
    site = "https://gawakkyu0603-bit.github.io/physics/"
    ensure(guide.startswith(site) and pdfpath[5:] in read("docs/" + guide[len(site):]).decode(), guide)
    url = meta["aiXiv_url"]
    ensure(url == "https://aixiv.science/abs/" + meta["aiXiv"], url)
    links = []
    for source in ["wayback.md", "openrsi-physics/wayback.md",
                   "openrsi-physics/commons-20261227-pc8.md", "editions-20261229/captures.md"]:
        links.extend(re.findall(r"\((https://web\.archive\.org/web/\d{14}/(https://[^)]+))\)",
                                read("timestamps/" + source).decode()))
    pages = []
    for page in [guide, url.rsplit("v", 1)[0], url]:
        captures = sorted({link for link, target in links if target == page})
        if page != guide:
            ensure(captures, "Missing aiXiv archive " + page)
        pages.append({"url": page, "captures": captures})
    meta.update(tag=tag, paper_id=name, paper=pdfpath, pdf_receipt=proofpath, public_pages=pages)
    return distribution(tag, files, meta, pdf, proof)


def distribution(tag, files, meta, pdf, proof):
    files["PUBLICATION.json"] = (json.dumps(meta, ensure_ascii=False, indent=2) + "\n").encode()
    inside = sums(files)
    files["SHA256SUMS"] = inside
    assets = {tag + ".pdf": pdf, tag + ".pdf.ots": proof, tag + ".zip": pack(files),
              tag + "-files.sha256": inside}
    assets[tag + "-assets.sha256"] = sums(assets)
    return assets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("out", type=Path)
    parser.add_argument("--prepare", action="store_true", help="Build before the manifest receipt is available")
    args = parser.parse_args()
    tag = args.tag
    assets = build(tag)
    manifest = tag + "-assets.sha256"
    saved = ROOT / "timestamps" / "releases" / tag
    if not args.prepare:
        for name in (manifest, tag + "-files.sha256"):
            ensure(assets[name] == (saved / name).read_bytes(), f"Changed release input for {tag}")
        proof = (saved / (manifest + ".ots")).read_bytes()
        receipt(assets[manifest], proof)
        assets[manifest + ".ots"] = proof
    args.out.mkdir(parents=True, exist_ok=True)
    ensure(not list(args.out.iterdir()), "Choose an empty output directory")
    for name, data in assets.items():
        (args.out / name).write_bytes(data)
    print(tag, len(assets[tag + "-files.sha256"].splitlines()), "files", sha(assets[manifest]))


if __name__ == "__main__":
    main()

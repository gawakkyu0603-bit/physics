"""Prepend the supplied supplement to the hash-checked aiXiv PDF.

Use Python 3 and PyMuPDF. Pass the unchanged source PDF as the only argument.
Run pdflatex twice on supplement.tex first if rebuilding the insert.
The receipts identify the distributed bytes. Local PDF metadata may differ.
"""
from pathlib import Path
import sys
import hashlib
import json
import fitz

here = Path(__file__).resolve().parent
record = json.loads((here / "edition.json").read_text())
src = Path(sys.argv[1])
if hashlib.sha256(src.read_bytes()).hexdigest() != record["aiXiv_sha256"]:
    raise SystemExit("Incorrect source PDF")
body = fitz.open(src)
supp = fitz.open(here / "supplement.pdf")
pos = len(supp)
outline = body.get_toc()
body.insert_pdf(supp, start_at=0, links=True)
body.set_toc([[1, record["heading"], 1]] +
             [[lvl, title, pg + pos] for lvl, title, pg in outline])
body.set_page_labels([{"startpage": 0, "prefix": "S", "style": "D", "firstpagenum": 1},
                      {"startpage": pos, "prefix": "", "style": "D", "firstpagenum": 1}])
meta = body.metadata
meta["subject"] = ("Supplemented edition. 29 December 2026. Source: " +
                   record["aiXiv"] + ". Original page numbering retained.")
meta["modDate"] = ""
body.set_metadata(meta)
body.save(here / (record["paper"] + "-rebuilt.pdf"), garbage=0, deflate=True)

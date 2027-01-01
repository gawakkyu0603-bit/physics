"""Append the dated supplement to a newly compiled main.pdf."""
from pathlib import Path
import fitz

here = Path(__file__).resolve().parent
with fitz.open("main.pdf") as doc, fitz.open(here / "../supplement-20261229/supplement.pdf") as extra:
    first = len(doc) + 1
    doc.insert_pdf(extra, links=True)
    doc.set_toc(doc.get_toc() + [[1, "Supplement of 29 December 2026", first]])
    doc.save("OSTQD-14.pdf", garbage=3, deflate=True, no_new_id=True)

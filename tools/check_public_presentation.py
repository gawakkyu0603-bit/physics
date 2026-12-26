#!/usr/bin/env python3
"""Check current public presentation and approved single-paper inventories."""
import hashlib
import posixpath
import json
from pathlib import Path
import re
from bs4 import BeautifulSoup
from site_catalog import load_catalog, generated_page_paths, paper_page_path

ROOT=Path(__file__).resolve().parents[1]
catalog=load_catalog(ROOT)
papers=catalog["papers"]
pattern=re.compile(r"(?i)\b(?:current version:|version\s+\d+|reviewer|referee|peer[- ]review|revision history|review response|round[- ]\d+)\b")
for rel in sorted(generated_page_paths(catalog)):
    soup=BeautifulSoup((ROOT/"docs"/rel).read_text(encoding="utf-8"),"html.parser")
    for node in soup.select("svg, .katex-mathml"):
        node.decompose()
    assert not pattern.search(soup.get_text(" ",strip=True)), rel
    if rel=="index.html" or rel in {f"{lang}/index.html" for lang in catalog["languages"]}:
        expected=papers
    elif rel in {f"{lang}/{field['slug']}/index.html" for lang in catalog["languages"] for field in catalog["fields"]}:
        expected=[p for p in papers if p["field"]==rel.split("/")[1]]
    else:
        expected=None
    if expected is not None:
        assert [x.get_text(" ",strip=True) for x in soup.select(".paper-index h3")]==[(f"Paper {p['series_order']} — " if p.get("series") else "")+p["title"] for p in expected], rel
    for paper in papers:
        if not paper.get("series") or rel not in {paper_page_path(paper,lang,a) for lang in paper["languages"] for a in ["index",*paper["audiences"]]}:
            continue
        members=[p for p in papers if p.get("series")==paper["series"]]
        if len(members)>1:
            assert [x.get_text(" ",strip=True) for x in soup.select(".series-list li")]==[f"Paper {p['series_order']} — {p['title']}" for p in members], rel
            links=soup.select(".series-list li > a[href]")
            lang=rel.split("/",1)[0]
            targets=[paper_page_path(p,lang,"index") for p in members]
            assert [posixpath.normpath(posixpath.join(posixpath.dirname(rel),a["href"])) for a in links]==targets, rel
            current=paper_page_path(paper,lang,"index")
            assert [(t,a["aria-current"]) for t,a in zip(targets,links) if a.has_attr("aria-current")]==[(current,"page" if rel==current else "true")], rel
for manifest in sorted((ROOT/"site-src/imports").glob("*.json")):
    spec=json.loads(manifest.read_text())
    if "archive" not in spec:
        continue
    if not any(all(str(p.get(k))==str(v) for k,v in spec["paper"].items()) and spec["document"] in p.get("documents",[]) for p in papers):
        continue
    dest=ROOT/spec["destination"]
    expected={x["path"]:x["sha256"] for x in spec["files"] if x["path"] not in spec.get("exclude",[])}
    for item in spec.get("editorial_replacements", []):
        assert item["path"] in expected
        expected[item["path"]] = item["published_sha256"]
    for name,sha in expected.items():
        assert hashlib.sha256((dest/name).read_bytes()).hexdigest()==sha, name
    assert {p.relative_to(dest).as_posix() for p in dest.rglob("*") if p.is_file()}==set(expected)|{"README.md","SHA256SUMS"}, dest
    assert not (ROOT/spec["archive"]).exists()
    print(f"{spec['paper']['slug']}: {len(expected)} published files checked after import")
print(f"Public presentation checked: {len(generated_page_paths(catalog))} pages and scientific series order.")

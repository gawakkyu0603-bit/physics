"""Publication regressions using isolated, synthetic research collections.

No production docs are rebuilt, original research is read or changed, or network
requests are made. Run: python3 -m unittest discover -s tests -v
"""
from contextlib import redirect_stdout
from copy import deepcopy
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

from bs4 import BeautifulSoup

REPOSITORY = Path(__file__).resolve().parents[1]
TOOLS = REPOSITORY / "tools"
sys.path.insert(0, str(TOOLS))

from check_public_presentation import check_index  # noqa: E402
from site_catalog import load_catalog  # noqa: E402
from import_public_bundle import insert_catalog_paper  # noqa: E402
import submit_indexnow  # noqa: E402
from verify_site import verify_site  # noqa: E402


class PublicationFixture:
    def __init__(self, root):
        self.root = root
        self.catalog = {
            "owner": "example-research",
            "repository": "collection",
            "public_base_url": "https://example-research.github.io/collection/",
            "languages": ["en"],
            "sitemap_filename": "sitemap-pages.xml",
            "fields": [{
                "slug": "stellar-physics",
                "name": {"en": "Stellar physics"},
                "summary": {"en": "Synthetic publication regression fixtures."},
            }],
            "papers": [],
        }
        self.write("site-src/figures.py", 'def figure(fid, lang):\n    raise ValueError("No generated fixture figure: " + fid)\n')
        self.write("docs/assets/site.css", "/* Fixture asset. */\n")
        self.write("docs/assets/site.js", "// Fixture asset.\n")
        self.write("docs/assets/favicon.svg", '<svg xmlns="http://www.w3.org/2000/svg"/>\n')
        self.write("docs/googleabcdef12.html", "google-site-verification: googleabcdef12.html\n")
        self.write("docs/BingSiteAuth.xml", "<users><user>fixture-ownership-token</user></users>\n")
        self.ownership = {
            name: (root / "docs" / name).read_bytes()
            for name in ["googleabcdef12.html", "BingSiteAuth.xml"]
        }

    def write(self, relative, data):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(data, bytes):
            path.write_bytes(data)
        else:
            path.write_text(data, encoding="utf-8")
        return path

    def save(self):
        self.write("site-src/catalog.json", json.dumps(self.catalog, indent=2) + "\n")

    def paper(self, slug="modes", version="1", field="stellar-physics", documents=True):
        paper = {
            "slug": slug,
            "field": field,
            "archive_slug": slug + "-research",
            "title": f"{slug.title()} research",
            "subtitle": "A synthetic fixture for publication behavior",
            "author": "Fixture Author",
            "version": version,
            "date": "2026-11-26",
            "content_prefix": f"{slug}-v{version}-",
            "audiences": ["general", "student", "expert"],
            "languages": ["en"],
            "summary": {"en": "A distinct paper with its own supplied materials."},
            "documents": [],
        }
        self.catalog["papers"].append(paper)
        if documents:
            self.document(paper, "main", ".pdf", "both")
        self.fragments(paper)
        return paper

    def document(self, paper, identifier, extension, identity="both"):
        filename = identifier + extension
        source = f"{paper['field']}/{paper['archive_slug']}/v{paper['version']}/paper/{filename}"
        published = f"downloads/{paper['slug']}-v{paper['version']}-{filename}"
        data = f"Synthetic original: {paper['slug']} version {paper['version']}, {identifier}\n".encode()
        if extension == ".html":
            data = b"<!doctype html><title>Supplied notes</title><p>Original supporting notes.</p>\n"
        self.write(source, data)
        self.write("docs/" + published, data)
        document = {"id": identifier, "label": identifier.title() + " document", "path": published}
        if identity in {"both", "source"}:
            document["source_path"] = source
        if identity in {"both", "hash"}:
            document["sha256"] = hashlib.sha256(data).hexdigest()
        paper["documents"].append(document)
        return document

    def fragments(self, paper, extra="", with_figure=True):
        main_link = '<p><a href="{{PAPER_PDF}}">Read the supplied main document</a></p>' if any(
            document["id"] == "main" for document in paper["documents"]
        ) else ""
        for audience in paper["audiences"]:
            diagram = f'''<figure class="diagram" id="{audience}-figure"><svg viewBox="0 0 100 30" role="img"><title>Fixture schematic</title>
<text x="2" y="20">Conditional example</text></svg><figcaption>An explanatory schematic.</figcaption></figure>''' if with_figure else ""
            body = f"""<article lang="en">
<header class="article-header"><h1>{paper['title']} — {audience} — version {paper['version']}</h1>
<p class="lead">Background for this synthetic research paper.</p></header>
<aside class="tldr" id="{audience}-tldr"><h2>TL;DR</h2><p>Question, conditional result, and limits.</p></aside>
<section id="{audience}-result"><h2 id="{audience}-result-heading">Result and conditions</h2>
<p>The supplied version is {paper['version']}; this example makes no scientific evidence claim.</p>
{diagram}
{main_link}{extra}
</section></article>
"""
            self.write(f"site-src/content/{paper['content_prefix']}{audience}-en.html", body)

    def build(self):
        self.save()
        return subprocess.run(
            [sys.executable, str(TOOLS / "build_site.py"), "--root", str(self.root)],
            cwd=self.root, text=True, capture_output=True, timeout=30,
        )

    def sitemap_urls(self):
        tree = ET.parse(self.root / "docs" / self.catalog["sitemap_filename"])
        ns = "{http://www.sitemaps.org/schemas/sitemap/0.9}"
        return [node.text for node in tree.findall(ns + "url/" + ns + "loc")]


class PublicationRegressionTests(unittest.TestCase):
    def setUp(self):
        self.directory = TemporaryDirectory(prefix="physics-publication-test-")
        self.addCleanup(self.directory.cleanup)
        self.fixture = PublicationFixture(Path(self.directory.name))

    def build_successfully(self):
        completed = self.fixture.build()
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        return completed

    def verify_successfully(self):
        report = verify_site(self.fixture.root)
        self.assertEqual(report["error_count"], 0, json.dumps(report["errors"], indent=2))
        return report

    def series_fixture(self):
        fixture = self.fixture
        fixture.catalog['fields'].append(dict(slug='openrsi-physics',
            name={'en': 'Commons'}, summary={'en': 'Example'}))
        layout = {'collections': [
            dict(slug='openrsi-physics', title='Commons', summary='Example'),
            dict(slug='openphysics-bench', title='Bench', summary='Example')],
            'standalone': {'pc101': dict(title='Independent guide', summary='Example')}}
        fixture.write('site-src/research-series.json', json.dumps(layout))
        for name in ('index', 'general', 'student', 'expert'):
            fixture.write(f'docs/en/openrsi-physics/pc101/{name}.html', 'Independent guide')
        fixture.paper('star')
        fixture.paper('pc102', field='openrsi-physics')
        fixture.paper('problem-1', field='openrsi-physics')
        self.build_successfully()
        return load_catalog(fixture.root)

    def index_html(self, rel):
        return BeautifulSoup((self.fixture.root / 'docs' / rel).read_text(), 'html.parser')

    def test_series_home_checks_counts_order_and_destinations(self):
        catalog = self.series_fixture()
        for rel in ('index.html', 'en/index.html'):
            soup = self.index_html(rel)
            check_index(catalog, rel, soup)
            cards = soup.select('.series-entry')
            self.assertEqual([a.h2.text for a in cards], ['Commons', 'Bench', 'Stellar physics'])
            self.assertIn('Browse 2 papers', cards[0].span.text)
            self.assertIn('View the paper', cards[1].span.text)
            cards[0]['href'] = cards[1]['href']
            with self.assertRaises(AssertionError):
                check_index(catalog, rel, soup)
            soup = self.index_html(rel)
            soup.select_one('.series-entry span').string = 'Browse 3 papers'
            with self.assertRaises(AssertionError):
                check_index(catalog, rel, soup)

    def test_separate_benchmark_and_standalone_paper_indexes(self):
        catalog = self.series_fixture()
        for slug, titles in [('openphysics-bench', ['Problem-1 research']),
                             ('openrsi-physics', ['Independent guide', 'Pc102 research'])]:
            rel = f'en/{slug}/index.html'
            soup = self.index_html(rel)
            check_index(catalog, rel, soup)
            self.assertEqual([a.text for a in soup.select('.paper-index h3')], titles)
            soup.select_one('.paper-index h3 a')['href'] = 'wrong/index.html'
            with self.assertRaises(AssertionError):
                check_index(catalog, rel, soup)
            soup = self.index_html(rel)
            soup.select_one('.paper-index li').decompose()
            with self.assertRaises(AssertionError):
                check_index(catalog, rel, soup)

    def test_benchmark_return_links_preserve_paper_urls(self):
        self.series_fixture()
        for paper, expected in [('problem-1', ('../../openphysics-bench/index.html', 'Bench')),
                                ('pc102', ('../index.html', 'Commons'))]:
            for level in ('index', 'general', 'student', 'expert'):
                soup = self.index_html(f'en/openrsi-physics/{paper}/{level}.html')
                link = soup.select('.path a')[1]
                self.assertEqual((link['href'], link.text), expected)

    def test_index_supplements_survive_build_and_are_verified(self):
        self.series_fixture()
        layout = self.fixture.root / 'site-src/research-series.json'
        series = json.loads(layout.read_text())
        downloads = {'Proof & checks': 'downloads/pc101-check.pdf', 'ZIP': 'downloads/pc101-check.zip'}
        series['standalone']['pc101']['index_downloads'] = downloads
        layout.write_text(json.dumps(series))
        for path in downloads.values():
            self.fixture.write('docs/' + path, b'example')
        self.build_successfully()
        self.build_successfully()
        rel = 'en/openrsi-physics/index.html'
        soup = self.index_html(rel)
        catalog = load_catalog(self.fixture.root)
        check_index(catalog, rel, soup)
        links = soup.select('.paper-index li p a')
        self.assertEqual([(a.text, a['href']) for a in links],
                         [(name, '../../' + path) for name, path in downloads.items()])
        links[0].decompose()
        with self.assertRaises(AssertionError):
            check_index(catalog, rel, soup)
        (self.fixture.root / 'docs' / downloads['ZIP']).unlink()
        self.assertNotEqual(self.fixture.build().returncode, 0)
        for invalid in ('downloads/pc102-check.pdf', 'downloads/pc101-ok/../../other.pdf'):
            downloads['ZIP'] = invalid
            layout.write_text(json.dumps(series))
            with self.assertRaises(ValueError):
                load_catalog(self.fixture.root)

    def test_source_root_links_distinguish_files_and_directories(self):
        paper = self.fixture.paper()
        paper['source_path'] = 'stellar-physics/modes-research/v1'
        self.fixture.fragments(paper, '<a href="{{SOURCE_ROOT}}">Sources</a>'
                              '<a href="{{SOURCE_ROOT}}/paper/main.pdf">PDF</a>')
        self.build_successfully()
        rel = 'en/stellar-physics/modes/general.html'
        soup = self.index_html(rel)
        self.assertIn('/tree/main/', soup.find('a', string='Sources')['href'])
        self.assertIn('/blob/main/', soup.find('a', string='PDF')['href'])
        self.verify_successfully()
        file = self.fixture.root / 'docs' / rel
        file.write_text(file.read_text(encoding='utf-8').replace('/tree/main/', '/blob/main/'),
                        encoding='utf-8')
        self.assertIn('wrong blob or tree', str(verify_site(self.fixture.root)['errors']))

    def test_standalone_transition_preserves_guides_and_downloads(self):
        self.series_fixture()
        root = self.fixture.root
        manifest = root / 'site-src/generated-files.json'
        data = json.loads(manifest.read_text())
        paths = ['en/openrsi-physics/pc101/index.html', 'downloads/pc101.pdf', 'downloads/pc101.zip']
        for path in paths:
            self.fixture.write('docs/' + path, b'preserve')
            role = 'page' if path.endswith('.html') else 'document'
            data['files'].append(dict(path=path, role=role, sha256=hashlib.sha256(b'preserve').hexdigest()))
        manifest.write_text(json.dumps(data))
        self.build_successfully()
        owned = {f['path'] for f in json.loads(manifest.read_text())['files']}
        for path in paths:
            self.assertNotIn(path, owned)
            self.assertEqual((root / 'docs' / path).read_bytes(), b'preserve')

    def test_legacy_home_still_checks_the_paper_list(self):
        self.fixture.paper('star')
        self.build_successfully()
        catalog = load_catalog(self.fixture.root)
        soup = self.index_html('index.html')
        check_index(catalog, 'index.html', soup)
        soup.select_one('.paper-index h3').decompose()
        with self.assertRaises(AssertionError):
            check_index(catalog, 'index.html', soup)

    def test_pdf_only_import_preserves_companion_sources_and_other_catalog_entries(self):
        import zipfile
        from import_public_bundle import load
        root = self.fixture.root
        destination = "stellar-physics/modes-research/v1"
        source = destination + "/paper/main.pdf"
        served = "docs/downloads/modes.pdf"
        old_pdf, new_pdf = b"%PDF-1.4\nold\n", b"%PDF-1.4\nnew\n"
        original_notes, archive_notes = b"published notes\n", b"updated notes\n"
        sha = lambda raw: hashlib.sha256(raw).hexdigest()
        self.fixture.write(source, old_pdf)
        self.fixture.write(served, old_pdf)
        self.fixture.write(destination + "/VERIFICATION.md", original_notes)
        self.fixture.write(destination + "/README.md", "Research materials\n")
        self.fixture.write(destination + "/SHA256SUMS",
                           f"{sha(old_pdf)}  paper/main.pdf\n{sha(original_notes)}  VERIFICATION.md\n")
        old_doc = {"id": "main", "label": "Paper", "path": "downloads/modes.pdf",
                   "source_path": source, "sha256": sha(old_pdf), "page_count": 1}
        paper = {"slug": "modes", "field": "stellar-physics", "version": "1",
                 "source_path": destination, "documents": [old_doc]}
        other = {"slug": "other", "field": "independent", "documents": []}
        catalog = {"papers": [paper, other]}
        self.fixture.write("site-src/catalog.json", json.dumps(catalog))
        archive = root / "approved.zip"
        with zipfile.ZipFile(archive, "w") as bundle:
            bundle.writestr("bundle/paper/main.pdf", new_pdf)
            bundle.writestr("bundle/VERIFICATION.md", archive_notes)
            bundle.writestr("bundle/REVISION_RESPONSE.md", b"private")
        new_doc = dict(old_doc, sha256=sha(new_pdf))
        spec = {"archive": "approved.zip", "archive_sha256": sha(archive.read_bytes()),
                "source_prefix": "bundle/", "destination": destination,
                "files": [{"path": "paper/main.pdf", "sha256": sha(new_pdf)},
                          {"path": "VERIFICATION.md", "sha256": sha(original_notes)},
                          {"path": "REVISION_RESPONSE.md", "sha256": sha(b"private")}],
                "exclude": ["REVISION_RESPONSE.md"],
                "paper": {"slug": "modes", "field": "stellar-physics", "version": "1"},
                "document": new_doc, "replace_pdf_only": True,
                "archive_only_sha256": {"VERIFICATION.md": sha(archive_notes)}}
        manifest = self.fixture.write("site-src/imports/approved.json", json.dumps(spec))
        # A wrong companion hash or altered public URL must fail without edits.
        wrong = deepcopy(spec)
        wrong["archive_only_sha256"]["VERIFICATION.md"] = sha(b"wrong")
        manifest.write_text(json.dumps(wrong), encoding="utf-8")
        with self.assertRaises(ValueError):
            load(root, manifest)
        self.assertEqual((root / source).read_bytes(), old_pdf)
        self.assertTrue(archive.exists())
        wrong = deepcopy(spec)
        wrong["document"]["path"] = "downloads/different.pdf"
        manifest.write_text(json.dumps(wrong), encoding="utf-8")
        with self.assertRaises(ValueError):
            load(root, manifest)
        self.assertEqual((root / source).read_bytes(), old_pdf)
        self.assertTrue(archive.exists())
        manifest.write_text(json.dumps(spec), encoding="utf-8")
        self.assertTrue(load(root, manifest))
        self.assertEqual((root / source).read_bytes(), new_pdf)
        self.assertEqual((root / served).read_bytes(), old_pdf)
        self.assertEqual((root / destination / "VERIFICATION.md").read_bytes(), original_notes)
        self.assertEqual((root / destination / "SHA256SUMS").read_text(),
                         f"{sha(new_pdf)}  paper/main.pdf\n{sha(original_notes)}  VERIFICATION.md\n")
        self.assertFalse(archive.exists())
        self.assertFalse((root / destination / "REVISION_RESPONSE.md").exists())
        self.assertEqual(json.loads((root / "site-src/catalog.json").read_text())["papers"],
                         [dict(paper, documents=[new_doc]), other])

    def test_new_series_paper_keeps_other_research_group_unchanged(self):
        papers = [
            {"field": "gravity", "slug": "one", "series": "linked", "series_order": 1},
            {"field": "gravity", "slug": "two", "series": "linked", "series_order": 2},
            {"field": "independent", "slug": "other-a"},
            {"field": "independent", "slug": "other-b"},
        ]
        original = deepcopy(papers)
        added = {"field": "gravity", "slug": "three", "series": "linked", "series_order": 3}
        insert_catalog_paper(papers, added)
        self.assertEqual(papers, original[:2] + [added] + original[2:])
        insert_catalog_paper(papers, {"field": "gravity", "slug": "standalone"})
        self.assertEqual([p["slug"] for p in papers],
                         ["one", "two", "three", "standalone", "other-a", "other-b"])
        insert_catalog_paper(papers, {"field": "new-field", "slug": "new"})
        self.assertEqual(papers[-1]["slug"], "new")
        self.assertEqual(papers[-3:-1], original[2:])

    def test_material_update_survives_regeneration_on_every_reading_page(self):
        paper = self.fixture.paper()
        self.fixture.document(paper, "report", ".pdf")
        self.fixture.document(paper, "archive", ".zip")
        links = {"Expanded files": "https://example.org/tree/files",
                 "Submission": "https://example.org/issues/1",
                 "Earlier result": "https://example.org/issues/2"}
        paper["material_update"] = dict(id="two-boundaries", title="Update & details",
            summary="A new interval", documents={"report": "PDF", "archive": "Archive"}, links=links)
        self.build_successfully()
        self.build_successfully()
        for audience in ("index", "general", "student", "expert"):
            soup = self.index_html(f"en/stellar-physics/modes/{audience}.html")
            self.assertEqual(len(soup.select("#two-boundaries")), 1)
            panel = soup.select_one("#two-boundaries")
            self.assertEqual(panel.h2.text, "Update & details")
            targets = ["../../../downloads/modes-v1-report.pdf",
                       "../../../downloads/modes-v1-archive.zip", *links.values()]
            self.assertEqual([a["href"] for a in panel.select("a")], targets)
            for href in targets:
                self.assertEqual(len(soup.find_all("a", href=href)), 1)
            self.assertTrue(soup.select_one('#downloads a[href$="main.pdf"]'))
        self.verify_successfully()

    def test_material_update_rejects_bad_references(self):
        paper = self.fixture.paper()
        update = paper["material_update"] = dict(id="update", title="Update", summary="Description")
        for key, value in (("documents", {"missing": "No file"}),
                           ("links", {"Bad URL": "javascript:void(0)"})):
            with self.subTest(key=key):
                update[key] = value
                self.fixture.save()
                with self.assertRaisesRegex(ValueError, "material_update"):
                    load_catalog(self.fixture.root)
                del update[key]

    def test_single_paper_without_supplement_or_optional_research_metadata(self):
        self.fixture.paper()
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["html_pages"], 7)
        self.assertEqual(report["checks"]["article_pages"], 3)
        urls = self.fixture.sitemap_urls()
        self.assertEqual(len(urls), 7)
        self.assertTrue(all(url.endswith(".html") for url in urls))
        html = (self.fixture.root / "docs/en/stellar-physics/modes/expert.html").read_text()
        for absent in ["Supplement", "Research preprint", "AI’s contributions", "Verification scope", "cat-v4"]:
            self.assertNotIn(absent, html)
        self.assertNotIn("/releases/tag/", html)
        self.assertNotIn("VERIFICATION.md", html)
        self.assertNotIn("README.md", html)

    def test_multiple_distinct_papers_with_arbitrary_documents_and_no_documents(self):
        first = self.fixture.paper("modes")
        self.fixture.document(first, "notes", ".html", "hash")
        self.fixture.fragments(first, '<p><a href="{{DOCUMENT:notes}}">Supporting notes</a></p>')
        self.fixture.catalog["fields"].append({
            "slug": "fluid-dynamics", "name": {"en": "Fluid dynamics"}, "summary": {"en": "Independent work."},
        })
        second = self.fixture.paper("vortices", "3", "fluid-dynamics", documents=False)
        second["status_label"] = "Published article"
        second["publication_note"] = "A distinct publication status supplied for this paper."
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["html_pages"], 12)
        self.assertEqual(report["checks"]["article_pages"], 6)
        self.assertEqual(len(self.fixture.sitemap_urls()), 12)
        self.assertFalse(any("/downloads/" in url for url in self.fixture.sitemap_urls()))
        second_html = (self.fixture.root / "docs/en/fluid-dynamics/vortices/expert.html").read_text()
        self.assertNotIn("Published article", second_html)
        self.assertNotIn("A distinct publication status supplied for this paper.", second_html)
        self.assertNotIn("Current version:", (self.fixture.root / "docs/en/index.html").read_text())
        self.assertNotIn("· Version ", (self.fixture.root / "docs/en/fluid-dynamics/vortices/index.html").read_text())
        self.assertNotIn("modes-v1-main.pdf", second_html)
        self.assertNotIn("/releases/tag/", second_html)
        self.assertNotIn("AI’s contributions", second_html)

    def test_research_series_is_ordered_independently_of_manuscript_versions(self):
        later = self.fixture.paper("follow-up", "1")
        earlier = self.fixture.paper("foundation", "9")
        later.update(series="linked-research", series_order=2)
        earlier.update(series="linked-research", series_order=1)
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["html_pages"], 11)
        for index in ("docs/index.html", "docs/en/index.html", "docs/en/stellar-physics/index.html"):
            page = (self.fixture.root / index).read_text()
            self.assertLess(page.index("Paper 1 — Foundation research"), page.index("Paper 2 — Follow-Up research"))
        first = (self.fixture.root / "docs/en/stellar-physics/foundation/index.html").read_text()
        second = (self.fixture.root / "docs/en/stellar-physics/follow-up/index.html").read_text()
        self.assertIn('../follow-up/index.html', first)
        self.assertIn('../foundation/index.html', second)
        self.assertNotIn("Current version:", first)

    def test_latest_numeric_version_wins_and_previous_download_is_retired(self):
        older = self.fixture.paper("modes", "2")
        self.build_successfully()
        old_document = older["documents"][0]
        old_original = self.fixture.root / old_document["source_path"]
        original_bytes = old_original.read_bytes()
        newer = self.fixture.paper("modes", "10")
        self.fixture.catalog["papers"] = [newer, older]
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["selected_versions"], {"stellar-physics/modes": "10"})
        self.assertEqual(report["checks"]["html_pages"], 7)
        self.assertFalse((self.fixture.root / "docs" / old_document["path"]).exists())
        self.assertTrue((self.fixture.root / "docs" / newer["documents"][0]["path"]).is_file())
        self.assertEqual(old_original.read_bytes(), original_bytes)
        page = (self.fixture.root / "docs/en/stellar-physics/modes/general.html").read_text()
        self.assertIn("version 10", page)
        self.assertNotIn("modes-v2-main.pdf", page)
        self.assertEqual(len(load_catalog(self.fixture.root)["all_papers"]), 2)

        # Explicit ordering must not override the natural order of numeric versions.
        older["version_order"] = 100
        newer["version_order"] = 1
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["selected_versions"], {"stellar-physics/modes": "10"})
        self.assertFalse((self.fixture.root / "docs" / old_document["path"]).exists())
        page = (self.fixture.root / "docs/en/stellar-physics/modes/general.html").read_text()
        self.assertIn("version 10", page)
        self.assertNotIn("modes-v2-main.pdf", page)

    def test_removed_paper_pages_are_cleaned_but_manual_ownership_files_survive(self):
        older = self.fixture.paper("old-modes")
        self.build_successfully()
        old_page = self.fixture.root / "docs/en/stellar-physics/old-modes/expert.html"
        self.assertTrue(old_page.is_file())
        self.fixture.catalog["papers"] = []
        self.fixture.paper("new-modes")
        self.build_successfully()
        self.verify_successfully()
        self.assertFalse(old_page.exists())
        self.assertFalse((self.fixture.root / "docs" / older["documents"][0]["path"]).exists())
        for name, expected in self.fixture.ownership.items():
            self.assertEqual((self.fixture.root / "docs" / name).read_bytes(), expected)
        self.assertFalse((self.fixture.root / "docs/e81508ec01118f8fa87bfd01b38042cf.txt").exists())

    def test_cleanup_refuses_a_manually_changed_retired_download_atomically(self):
        older = self.fixture.paper("modes", "2")
        self.build_successfully()
        manifest = self.fixture.root / "site-src/generated-files.json"
        page = self.fixture.root / "docs/en/stellar-physics/modes/expert.html"
        manifest_before, page_before = manifest.read_bytes(), page.read_bytes()
        retired = self.fixture.root / "docs" / older["documents"][0]["path"]
        manually_changed = retired.read_bytes() + b"Manual addition outside the generated snapshot.\n"
        retired.write_bytes(manually_changed)
        self.fixture.paper("modes", "10")
        completed = self.fixture.build()
        self.assertNotEqual(completed.returncode, 0)
        self.assertEqual(retired.read_bytes(), manually_changed)
        self.assertEqual(manifest.read_bytes(), manifest_before)
        self.assertEqual(page.read_bytes(), page_before)

    def test_readable_guides_may_have_no_figures(self):
        paper = self.fixture.paper()
        self.fixture.fragments(paper, with_figure=False)
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["article_pages"], 3)
        page = (self.fixture.root / "docs/en/stellar-physics/modes/general.html").read_text()
        self.assertNotIn("<figure", page)

    def test_configured_hash_detects_coordinated_source_and_served_file_changes(self):
        paper = self.fixture.paper()
        self.build_successfully()
        self.verify_successfully()
        document = paper["documents"][0]
        for filename in [document["source_path"], "docs/" + document["path"]]:
            self.fixture.write(filename, b"Both copies changed after the independent digest was recorded.\n")
        report = verify_site(self.fixture.root)
        self.assertGreater(report["error_count"], 0)
        self.assertTrue(any("independent SHA-256" in str(error) for error in report["errors"]))

    def test_source_only_identity_detects_a_modified_served_document(self):
        paper = self.fixture.paper(documents=False)
        document = self.fixture.document(paper, "main", ".pdf", "source")
        self.fixture.fragments(paper)
        self.build_successfully()
        self.verify_successfully()
        self.fixture.write("docs/" + document["path"], b"A changed served copy.\n")
        report = verify_site(self.fixture.root)
        self.assertTrue(any("original source bytes" in str(error) for error in report["errors"]))

    def test_document_without_identity_evidence_is_explicitly_unchecked(self):
        paper = self.fixture.paper()
        document = self.fixture.document(paper, "measurements", ".csv", "none")
        self.build_successfully()
        report = self.verify_successfully()
        identity = report["checks"]["document_identity"]["stellar-physics/modes/v1/measurements"]
        self.assertEqual(identity["identity"], "unchecked")
        self.assertEqual(identity["methods"], [])
        self.assertEqual(
            report["checks"]["document_sha256"][document["path"]],
            hashlib.sha256((self.fixture.root / "docs" / document["path"]).read_bytes()).hexdigest(),
        )

    def test_document_cannot_verify_its_identity_against_itself(self):
        paper = self.fixture.paper()
        self.build_successfully()
        document = paper["documents"][0]
        document.pop("sha256")
        document["source_path"] = "docs/" + document["path"]
        self.fixture.save()
        report = verify_site(self.fixture.root)
        self.assertTrue(any("distinct from the served file" in str(error) for error in report["errors"]))

    def test_missing_configured_optional_document_fails_build_and_verification(self):
        paper = self.fixture.paper()
        optional = self.fixture.document(paper, "notes", ".txt", "hash")
        (self.fixture.root / "docs" / optional["path"]).unlink()
        completed = self.fixture.build()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn(str(Path(optional["path"])), completed.stdout + completed.stderr)
        report = verify_site(self.fixture.root)
        self.assertTrue(any("Configured document does not exist" in str(error) for error in report["errors"]))

    def test_equal_versions_fail_instead_of_silently_overwriting(self):
        paper = self.fixture.paper(version="2")
        for duplicate_version in ["2", "2.0"]:
            with self.subTest(duplicate_version=duplicate_version):
                duplicate = deepcopy(paper)
                duplicate["version"] = duplicate_version
                self.fixture.catalog["papers"] = [paper, duplicate]
                completed = self.fixture.build()
                self.assertNotEqual(completed.returncode, 0)
                report = verify_site(self.fixture.root)
                self.assertGreater(report["error_count"], 0)
                self.assertEqual(report["errors"][0][0], "catalog")

    def test_missing_supplement_token_fails_instead_of_linking_another_paper(self):
        paper = self.fixture.paper()
        self.fixture.fragments(paper, '<p><a href="{{SUPP_PDF}}">Unconfigured supplement</a></p>')
        completed = self.fixture.build()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("supplement", (completed.stdout + completed.stderr).lower())

    def test_nonnumeric_versions_require_explicit_order(self):
        draft = self.fixture.paper(version="draft")
        final = self.fixture.paper(version="accepted")
        self.fixture.save()
        with self.assertRaises(ValueError):
            load_catalog(self.fixture.root)
        draft["version_order"] = 1
        final["version_order"] = 2
        self.fixture.catalog["papers"] = [final, draft]
        self.build_successfully()
        report = self.verify_successfully()
        self.assertEqual(report["checks"]["selected_versions"], {"stellar-physics/modes": "accepted"})

    def test_partial_audience_registration_is_rejected(self):
        paper = self.fixture.paper()
        paper["audiences"] = ["general", "expert"]
        self.fixture.save()
        report = verify_site(self.fixture.root)
        self.assertGreater(report["error_count"], 0)
        self.assertIn("audiences", str(report["errors"]))

    def test_distinct_active_papers_cannot_share_article_source_prefix(self):
        first = self.fixture.paper("modes")
        second = self.fixture.paper("vortices")
        second["content_prefix"] = first["content_prefix"]
        completed = self.fixture.build()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("content_prefix", completed.stdout + completed.stderr)

    def test_document_cannot_overwrite_a_generated_page(self):
        paper = self.fixture.paper()
        document = paper["documents"][0]
        document["path"] = "en/stellar-physics/modes/expert.html"
        self.fixture.write("docs/" + document["path"], (self.fixture.root / document["source_path"]).read_bytes())
        completed = self.fixture.build()
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("en/stellar-physics/modes/expert.html", completed.stdout + completed.stderr)

    def test_sitemap_rejects_a_download_added_to_the_canonical_page_set(self):
        paper = self.fixture.paper()
        self.build_successfully()
        path = self.fixture.root / "docs/sitemap-pages.xml"
        tree = ET.parse(path)
        ns = "{http://www.sitemaps.org/schemas/sitemap/0.9}"
        entry = ET.SubElement(tree.getroot(), ns + "url")
        ET.SubElement(entry, ns + "loc").text = self.fixture.catalog["public_base_url"] + paper["documents"][0]["path"]
        tree.write(path, encoding="utf-8", xml_declaration=True)
        report = verify_site(self.fixture.root)
        self.assertTrue(any("selected canonical HTML pages" in str(error) for error in report["errors"]))

    def test_indexnow_uses_configured_sitemap_and_dry_run_never_opens_network(self):
        self.fixture.paper()
        self.fixture.catalog["sitemap_filename"] = "custom-pages.xml"
        self.build_successfully()
        self.verify_successfully()
        # A conflicting legacy filename must not be read as a fallback.
        self.fixture.write("docs/sitemap.xml", "Not the configured sitemap.\n")
        key = "0123456789abcdef0123456789abcdef"
        base = self.fixture.catalog["public_base_url"]
        self.fixture.write("docs/" + key + ".txt", key + "\n")
        self.fixture.write("site-src/indexnow.json", json.dumps({
            "site_url": base, "key": key, "key_location": base + key + ".txt",
        }))
        with patch.object(submit_indexnow, "build_opener", side_effect=AssertionError("Network is forbidden")):
            payload, actual_base, _, sitemap_url = submit_indexnow.prepare(root=self.fixture.root)
            self.assertEqual(actual_base, base)
            self.assertEqual(sitemap_url, base + "custom-pages.xml")
            self.assertEqual(len(payload["urlList"]), 7)
            self.assertTrue(all(url.endswith(".html") for url in payload["urlList"]))
            capture = io.StringIO()
            with patch.object(submit_indexnow, "ROOT", self.fixture.root), redirect_stdout(capture):
                self.assertEqual(submit_indexnow.main(["--dry-run"]), 0)
            result = json.loads(capture.getvalue())
            self.assertFalse(result["submission_attempted"])
            self.assertEqual(result["network_requests"], 0)
        (self.fixture.root / "docs" / (key + ".txt")).unlink()
        with self.assertRaises(ValueError):
            submit_indexnow.prepare(root=self.fixture.root)


if __name__ == "__main__":
    unittest.main()

# Adding and publishing research papers

[Research index](README.md) · [Publication policy](docs/PUBLICATION_SCOPE.md) · [Catalog and generator reference](site-src/README.md)

This guide explains how to add research to this repository and publish its latest manuscript and three English reading guides. GitHub and GitHub Pages present the current manuscript of each paper at stable paths. Public descriptions focus on the research, available materials, and practical use.

## 1. Prepare the research materials

Organize supplied manuscripts, sources, data, and code under a stable `field/paper/materials/` directory, with the manuscript under `paper/`. Preserve any existing source paths already linked publicly. For example:

| Location | Contents |
| --- | --- |
| `stellar-physics/README.md` | A short field introduction and paper index. |
| `stellar-physics/compact-star-modes/README.md` | The research question, scope, current materials, citation, and reading links. |
| `stellar-physics/compact-star-modes/v1/README.md` | Instructions for this manuscript and its reproduction resources. |
| `stellar-physics/compact-star-modes/v1/paper/` | Supplied original files. |

These names describe a fictional example. Do not copy another paper's scientific statements, file counts, authorship, or publication status.

Keep supplied research files identifiable and preserve fixed tags and published assets unless the author withdraws a work. Replace the current contents of the stable paper directory when the author supplies an updated manuscript; do not create superseded-version directories. Public READMEs should describe the current research and resources; they do not need reviewer correspondence, resolved-comment checklists, or a chronology of earlier revisions. Retain scientific assumptions and limitations that readers need to interpret the work. Do not infer peer review, a DOI, or a license from publication on GitHub.

Maintain public documentation in English. Build and publishing commands belong in this guide, rather than the root README. Each paper retains its own contribution statements, citation metadata, rights notices, and third-party terms.

## 2. Register the field and manuscript

Edit [site-src/catalog.json](site-src/catalog.json). Its top-level `owner`, `repository`, and `public_base_url` identify the publication destination. GitHub Pages serves `docs/` on `main` at `https://gawakkyu0603-bit.github.io/physics/`. Keep `languages` set to `["en"]` and `sitemap_filename` set to the configured sitemap filename, `sitemap.xml`.

A field needs a unique slug and English name and summary:

```json
{
  "slug": "stellar-physics",
  "name": {"en": "Stellar physics"},
  "summary": {"en": "Research on stellar structure and oscillations."}
}
```

A paper can have a main manuscript without a supplement or a GitHub Release:

```json
{
  "field": "stellar-physics",
  "slug": "star-modes",
  "title": "Example stellar oscillations paper",
  "author": "Author name",
  "version": "1",
  "summary": {"en": "The research question and the actual scope of the results."},
  "source_path": "stellar-physics/compact-star-modes/v1/paper",
  "content_prefix": "star-modes-v1-",
  "languages": ["en"],
  "audiences": ["general", "student", "expert"],
  "documents": [
    {
      "id": "main",
      "label": "Paper PDF",
      "path": "downloads/star-modes-v1-main.pdf",
      "source_path": "stellar-physics/compact-star-modes/v1/paper/main.pdf"
    }
  ]
}
```

The paper's `source_path` names its original-source directory. A document's `source_path` names the particular original file; both are relative to the repository root. A document's `path` is relative to `docs/`. The builder copies declared source files to their published paths without changing their bytes. A document with no source path must already exist at its published path.

`documents` is an optional list. A supplement, dataset, code archive, or other downloadable file is included only when explicitly registered. Neither a supplement nor a PDF is required by the generator. Add a document with `id: "supplement"` only if that resource exists. Labels and optional `page_count` values belong to the individual document; omit page counts when they do not apply.

For independent identity checks, supply a document's actual 64-character `sha256`, its original `source_path`, or both. The verifier reports whether these independent comparisons were performed. A hash merely computed from a served file during verification is an inventory value, not an independent expected hash. Obtain an expected hash from the confirmed original, for example:

```sh
sha256sum stellar-physics/compact-star-modes/v1/paper/main.pdf
```

Optional metadata includes `subtitle`, `date`, `short_title`, `page_counts` for legacy entries, `audience_descriptions`, `reading_times`, `scope`, `hero_figure`, `status_label`, `publication_note`, and `downloads_intro`. See [the catalog reference](site-src/README.md#catalog-and-resources) for their behavior. Use only accurate paper-specific values. A missing publication-status or contribution statement does not imply that the paper is a preprint or that AI was involved.

A `release` tag is optional. Source links use an explicit `source_ref` when provided, otherwise the release tag if configured, otherwise `main`. Use an existing immutable tag or exact commit for archival citations. Do not configure a Release link before that Release exists.

## 3. Replace current manuscripts without changing URLs

Keep the [research index](README.md) concise, with the OSTQD series, independent letters, OpenRSI-Physics series and OpenPhysics-Bench in that order. Add paper links to the corresponding collection. Place numbered benchmark and Frontier entries in the [OpenPhysics-Bench index](OpenRSI-Physics/OpenPhysics-Bench.md). Sort the [OpenRSI-Physics table](OpenRSI-Physics/README.md) and its catalogue entries lexicographically by the digit string following PC-. Place distinct filings with the same PC number in filing order. Link the exact official issue and the corresponding paper, archive and extracted reproducibility files for each entry.

Keep one active catalogue entry per paper, identified by `field` and `slug`. Preserve its `source_path`, content prefix, PDF download path and HTML routes when replacing the original files. Update its document SHA-256, page count, scientific summary, guides and current reproduction instructions; remove superseded source files. The required internal `version` field can remain `1` for a current-only manuscript.

The catalogue loader still supports numerical or explicitly ordered revisions for compatibility with other collections. That capability is not a requirement to retain old manuscripts in this repository. For research continuations use distinct slugs and `series_order`, not revision numbers.

Pages URLs stay stable, for example `en/stellar-physics/star-modes/index.html`, and display the selected latest manuscript. Root and field pages provide compact research indexes. Paper-specific figures, download descriptions, and the three reading-level cards belong on the paper's landing page.

[site-src/generated-files.json](site-src/generated-files.json) records the generated pages, registered downloads, and sitemap, with their hashes. On a later build, an obsolete recorded output is removed only when its bytes still match that record. If an obsolete output has been changed outside the build, generation stops before publishing any replacement files and preserves the old output manifest. Untracked files and ownership-verification files remain outside this cleanup. Resolve reported stale-file conflicts before publishing; do not erase the output manifest to bypass them. Do not retain superseded research directories as public archives. Ordinary Git commit history is preserved; fixed citation assets, if explicitly requested, are managed separately.

## 4. Write three complete English introductions

With `content_prefix: "star-modes-v1-"`, provide:

- `site-src/content/star-modes-v1-general-en.html`
- `site-src/content/star-modes-v1-student-en.html`
- `site-src/content/star-modes-v1-expert-en.html`

Give distinct papers different content prefixes; keep an existing paper's prefix when replacing its manuscript. Every introduction begins with a TL;DR and explains the complete paper and any supplement, including definitions, assumptions, results, proposed tests, negative results, and open questions. Adjust the teaching depth for the reader while preserving the meaning and scope of the research.

| Audience | Treatment |
| --- | --- |
| General readers | Accessible scientific prose, concrete examples, clear definitions, and diagrams that explain the mechanism and its limits. Explain any required equation in words. |
| STEM students and graduates | Background, intermediate mathematical steps, worked examples, units, and connections to familiar physics. |
| Specialists | Definitions, conditions, derivations, quantitative comparisons, and links to the exact manuscript and source material. |

Use sufficient detail to bridge the reader's background to the paper's arguments. Do not impose an arbitrary word limit or substitute a topic list for an explanation. Prepare a source-to-guide map under the current paper's `reading-guides/COVERAGE.md` or directly in the shared coverage index and link it from [the coverage index](site-src/COVERAGE.md). Map each substantive main-paper and supplement topic to stable section IDs in all three guides. Keep this as a current content map rather than a review-response history.

An article fragment contains one `article`:

```html
<article lang="en">
  <header class="article-header">
    <h1>Understanding the example model</h1>
    <p class="lead">Connect the physical question to its mathematical model.</p>
  </header>
  <aside class="tldr" id="star-modes-student-tldr">
    <h2>TL;DR</h2>
    <p>State the question, result, assumptions, and remaining limitations.</p>
  </aside>
  <section id="star-modes-student-model">
    <h2>Understand the model</h2>
    <p>Develop the argument and identify the conditions under which it holds.</p>
    <p><a href="{{PAPER_PDF}}#page=2">Relevant page of the paper</a></p>
  </section>
</article>
```

The builder puts the TL;DR first, places the `h1` in the page header, and creates a contents list from `h2` headings. IDs must be unique within a page. Use `\(...\)` for inline mathematics and `<div class="equation">\[...\]</div>` for display equations. Escape HTML-sensitive characters where needed. KaTeX errors stop generation.

`{{PAPER_PDF}}` and `{{SUPP_PDF}}` refer to registered `main` and `supplement` documents. `{{DOCUMENT:data}}` refers to the document with ID `data`. `{{SOURCE_ROOT}}` requires a configured source directory. If a resource is absent, remove its reference from the article; the builder reports an explicit error for an unresolved resource token. Do not add a fictitious supplement to satisfy a template.

## 5. Prepare figures and other assets

Register a complete accessible SVG in `site-src/figures/<id>.svg` and a JSON sidecar with the same identifier, containing `title` and `description`. The generic renderer in [site-src/figures.py](site-src/figures.py) embeds the drawing. Use `hero_figure` for a paper's landing page or `<div data-figure="<id>"></div>` inside an article fragment. Use unique figure IDs and title IDs, readable labels, and captions that distinguish schematic illustrations, calculations, and observations. Do not repurpose a figure's scientific claims without checking them against the new manuscript.

Maintain shared CSS, JavaScript and fonts in `docs/assets/`. Keep paper-specific graphics in their own named SVGs; do not add paper-specific logic to the shared generator.

## 6. Build and verify

Run commands from the repository root. Install the locked Node dependencies and Python dependencies, preferably in a dedicated environment:

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r site-src/requirements.txt
npm ci
python3 tools/build_site.py
python3 tools/verify_site.py
python3 -m unittest discover -s tests -p 'test_site_publication.py'
```

The equivalent build and verification npm scripts are `npm run build` and `npm run verify`. Both Python entry points also accept `--root PATH` for an isolated repository fixture.

Require successful exits and `error_count: 0`. Checks cover the selected latest papers, expected HTML pages, links and anchors, opening TL;DRs, mathematics, figure labels, canonical and hreflang URLs, the configured sitemap, and declared document identity comparisons. The regression tests cover publication behavior across different papers and versions; they do not independently validate the scientific claims.

Review the generated site locally:

```sh
python3 -m http.server 8000 --directory docs
```

Inspect the shared entry, English index, field pages, paper landings, and all three guides on desktop and narrow screens. Confirm that collection pages remain general, paper-specific material is on the appropriate landing, and only the latest manuscript's resources are served. Compare text, equations, figures, and source links against the actual paper. Structural checks do not establish scientific correctness or readability.

Google and Bing ownership-verification files inside `docs/` are maintained separately. Preserve their exact supplied bytes. The builder does not recreate a removed IndexNow key or send search notifications.

## 7. Publish the materials

For each new paper or revision, link the public aiXiv record from the repository and paper indexes once it is live. Add the version-specific URL, PDF SHA-256 and matching OpenTimestamps file to the [timestamp index](timestamps/README.md). Reuse a matching receipt, keep earlier proofs, and timestamp distinct submission and repository PDFs separately. Check the published links and digests. Distinguish pending calendar receipts from verified Bitcoin attestations.

For every new paper and revision, use [Wayback Machine Save Page Now](https://web.archive.org/save/) after publication to preserve the public aiXiv record, the specific edition and the GitHub Pages article overview. Open each dated snapshot and check the title and, where applicable, the edition. Retain earlier captures and record the original URL, capture time (UTC) and replay URL. Mark pending requests, errors and incomplete replays separately. Never submit private workspace or sign-in URLs.

Review the actual diff before committing. Include the intended research files, catalog and article sources, updated public documentation, generated `docs/` files, build records, and output manifest. Avoid committing temporary execution environments or review correspondence as public explanatory documents. Use a branch and pull request when appropriate to the repository's workflow, and publish the agreed changes to `main`.

If a current materials directory has a `PUBLICATION_MANIFEST.json`, update its size and SHA-256 records to match that directory's current public files, excluding the manifest itself. Preserve independent source hashes and fixed manifests inside existing Release assets. Do not rebuild a fixed distribution merely because website descriptions changed.

For every new research paper and revision, follow the [signed release procedure](PAPER_RELEASES.md). Use a verified signed commit, a fresh signed paper tag, SHA-256 manifests and OpenTimestamps receipts. Stage the assets before publishing an immutable release, then verify GitHub's release attestation and each asset. Preserve all preceding tags and files.

Request [Software Heritage Save Code Now](https://archive.softwareheritage.org/save/) for the public Git origin after each publication or revision. Confirm the archived revision and paper directory, retain their SWHIDs and record outstanding requests separately.

Confirm that the `main` / `docs` Pages deployment succeeds and that the public URLs match the checked files. Publication is complete only after the repository and required live resources are available.

## 8. Sitemap and search registration

The current sitemap is [sitemap.xml](https://gawakkyu0603-bit.github.io/physics/sitemap.xml), generated from the canonical HTML pages of the latest registered manuscripts. It excludes ownership files, older manuscript outputs, and download files. Downloadable manuscripts remain discoverable through their paper pages. Use this stable filename for future publications.

After deploying a changed sitemap filename, use the new absolute URL in the site's Google Search Console sitemap form. Search Console receives a URL; the XML file itself is hosted by GitHub Pages. The current change replaces the previously failing filename at the author's request. Do not describe the Google-side error as resolved until Search Console reports successful retrieval. See Google's [sitemap guidance](https://developers.google.com/search/docs/crawling-indexing/sitemaps/build-sitemap) and [Sitemaps report help](https://support.google.com/webmasters/answer/7451001).

Service-issued ownership files go under `docs/`, so `docs/BingSiteAuth.xml` is served as `https://gawakkyu0603-bit.github.io/physics/BingSiteAuth.xml`. Use the exact filename and bytes issued for the correct site. Existing Google and Bing ownership registrations do not need to be repeated for an ordinary content update. No periodic monitoring or automatic resubmission is part of this publication workflow. The separate IndexNow script is manual and requires its configured verification file; it is not run by a site build.

## Public presentation

Use a research index organized by field, with a concise result/scope/materials entry for each work. Display the title, author, date where useful, scientific assumptions, and resource links. Keep internal version ordering in the catalog and exact citation paths; do not automatically display version badges, review correspondence, revision history, or generic review-related labels. Preserve substantive scientific limitations and the supplied manuscript. A withdrawn work must be removed from the active catalog, public research indexes, generated pages and downloads, and any author-designated repository archives, release assets and tags. Preserve search ownership files.

### Importing an approved research collection

For the current OSTQD series use `site-src/imports/ostqd-current-series.json` and `tools/import_current_series.py`. The manifest pins each approved ZIP by SHA-256. The importer validates all archives before replacing any paper, derives per-file hashes, retains originals except explicitly identified editorial headings, registers current PDFs at stable paths, regenerates original figures as accessible SVGs, and removes the staging ZIPs. The workflow commits only after the full import, site build and checks succeed. Do not keep superseded versions as separate public directories. Preserve existing source and Pages URLs and use `series_order` for scientific order. Internal catalogue fields are not public version badges. For future studies prepare a new approved single-paper or batch specification. The generic import dispatcher supports both; the current three-paper batch checks run when that approved batch is imported. No search notifications are sent automatically.

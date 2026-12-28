#!/usr/bin/env python3
"""Check current public presentation and approved single-paper inventories."""
import hashlib
import json
from pathlib import Path
import posixpath
import re

from bs4 import BeautifulSoup
from site_catalog import (generated_page_paths, load_catalog, paper_page_path,
                          series_groups, series_papers)

ROOT = Path(__file__).resolve().parents[1]
PATTERN = re.compile(
    r"\b(?:current version:|version\s+\d+|reviewer|referee|peer[- ]review|"
    r"revision history|review response|round[- ]\d+)\b", re.I)


def target(rel, link):
    return posixpath.normpath(posixpath.join(posixpath.dirname(rel), link['href']))


def label(paper):
    prefix = f"Paper {paper['series_order']} — " if paper.get('series') else ''
    return prefix + paper['title']


def check_index(catalog, rel, soup):
    """Check either the collection cards or an ordered list of linked papers."""
    lang = 'en' if rel == 'index.html' else rel.split('/')[0]
    if rel in ('index.html', f'{lang}/index.html'):
        if catalog.get('research_series'):
            groups = series_groups(catalog, lang)
            cards = soup.select('.series-grid a.series-entry[href]')
            assert len(cards) == len(groups) and not soup.select('.paper-index'), rel
            for card, group in zip(cards, groups):
                slug = group['slug']
                assert target(rel, card) == f'{lang}/{slug}/index.html', (rel, slug)
                heading, action = card.find('h2'), card.find('span')
                assert heading and heading.get_text(' ', strip=True) == group['title'], (rel, slug)
                count = len(series_papers(catalog, slug))
                text = 'View the paper' if count == 1 else f'Browse {count} papers'
                assert action and action.get_text(' ', strip=True).removesuffix(' →') == text, (rel, slug)
            return
        expected = [p for field in catalog['fields'] for p in series_papers(catalog, field['slug'])]
    else:
        slug = rel.split('/')[1]
        expected = series_papers(catalog, slug)
    headings = soup.select('.paper-index h3')
    links = soup.select('.paper-index h3 > a[href]')
    assert [h.get_text(' ', strip=True) for h in headings] == [label(p) for p in expected], rel
    assert [target(rel, a) for a in links] == [paper_page_path(p, lang) for p in expected], rel
    for link, paper in zip(links, expected):
        downloads = link.find_parent('li').select('p a[href]')
        assert [(a.get_text(strip=True), target(rel, a)) for a in downloads] == list(
            paper.get('index_downloads', {}).items()), (rel, paper['slug'])


def check_series(catalog, rel, soup, paper):
    members = [p for p in catalog['papers'] if p.get('series') == paper['series']]
    if len(members) < 2:
        return
    assert [x.get_text(' ', strip=True) for x in soup.select('.series-list li')] == [
        label(p) for p in members], rel
    links = soup.select('.series-list li > a[href]')
    lang = rel.split('/', 1)[0]
    targets = [paper_page_path(p, lang) for p in members]
    assert [target(rel, a) for a in links] == targets, rel
    current = paper_page_path(paper, lang)
    assert [(t, a['aria-current']) for t, a in zip(targets, links) if a.has_attr('aria-current')] == [
        (current, 'page' if rel == current else 'true')], rel


def check_inventories(root, papers):
    for manifest in sorted((root / 'site-src/imports').glob('*.json')):
        spec = json.loads(manifest.read_text())
        if 'archive' not in spec:
            continue
        if not any(all(str(p.get(k)) == str(v) for k, v in spec['paper'].items())
                   and spec['document'] in p.get('documents', []) for p in papers):
            continue
        dest = root / spec['destination']
        expected = {x['path']: x['sha256'] for x in spec['files']
                    if x['path'] not in spec.get('exclude', [])}
        for item in spec.get('editorial_replacements', []):
            assert item['path'] in expected
            expected[item['path']] = item['published_sha256']
        for name, sha in expected.items():
            assert hashlib.sha256((dest / name).read_bytes()).hexdigest() == sha, name
        assert {p.relative_to(dest).as_posix() for p in dest.rglob('*') if p.is_file()} == (
            set(expected) | {'README.md', 'SHA256SUMS'}), dest
        assert not (root / spec['archive']).exists()
        print(f"{spec['paper']['slug']}: {len(expected)} published files checked after import")


def main():
    catalog = load_catalog(ROOT)
    pages = generated_page_paths(catalog)
    series_pages = {paper_page_path(p, lang, name): p
                    for p in catalog['papers'] if p.get('series')
                    for lang in p['languages'] for name in ['index', *p['audiences']]}
    for rel in sorted(pages):
        soup = BeautifulSoup((ROOT / 'docs' / rel).read_text(encoding='utf-8'), 'html.parser')
        for node in soup.select('svg, .katex-mathml'):
            node.decompose()
        match = PATTERN.search(soup.get_text(' ', strip=True))
        assert not match, (rel, match.group())
        if rel.endswith('index.html') and rel.count('/') <= 2:
            check_index(catalog, rel, soup)
        if rel in series_pages:
            check_series(catalog, rel, soup, series_pages[rel])
    check_inventories(ROOT, catalog['papers'])
    print(f"Public presentation checked: {len(pages)} pages and scientific series order.")


if __name__ == '__main__':
    main()

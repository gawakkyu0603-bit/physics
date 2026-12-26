#!/usr/bin/env bash
set -euo pipefail
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1700000000}"
export FORCE_SOURCE_DATE=1
export TZ=UTC
export LC_ALL=C
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG_DIR="$(mktemp -d)"
LAST_LOG=""
cleanup() {
  local rc=$?
  if [[ $rc -ne 0 && -n "$LAST_LOG" && -f "$LAST_LOG" ]]; then
    echo "=== BUILD FAILED (exit $rc): tail of $LAST_LOG ===" >&2
    tail -n 40 "$LAST_LOG" >&2
  fi
  rm -rf "$LOG_DIR"
}
trap cleanup EXIT

cd "$SCRIPT_DIR/../paper"
LAST_LOG="$LOG_DIR/tex1.log"
pdflatex -interaction=nonstopmode -halt-on-error main.tex > "$LAST_LOG" 2>&1
LAST_LOG="$LOG_DIR/bib.log"
bibtex main > "$LAST_LOG" 2>&1
LAST_LOG="$LOG_DIR/tex2.log"
pdflatex -interaction=nonstopmode -halt-on-error main.tex > "$LAST_LOG" 2>&1
LAST_LOG="$LOG_DIR/tex3.log"
pdflatex -interaction=nonstopmode -halt-on-error main.tex > "$LAST_LOG" 2>&1
LAST_LOG="$LOG_DIR/tex4.log"
pdflatex -interaction=nonstopmode -halt-on-error main.tex > "$LAST_LOG" 2>&1

echo "=== BIBTEX LOG ==="
cat "$LOG_DIR/bib.log"
if grep -qiE "warning|error" "$LOG_DIR/bib.log"; then
  echo "BIB_ISSUES_FOUND" >&2
  exit 1
else
  echo "BIB_CLEAN"
fi
echo "=== WARNINGS / OVERFULL IN FINAL PASS ==="
if grep -E "Warning|Overfull|Underfull|Error|!" "$LOG_DIR/tex4.log"; then
  echo "WARNINGS_OR_OVERFULL_FOUND" >&2
  exit 1
else
  echo "ZERO_WARNINGS"
fi
echo "=== PAGE COUNT ==="
grep "Output written on main.pdf" "$LOG_DIR/tex4.log"
echo "=== BOUNDING-BOX OVER_535 CHECK ==="
pdftotext -bbox-layout main.pdf - | /usr/bin/python3 -B -W error -c '
import re, sys, xml.etree.ElementTree as ET
xml_txt = re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", "", sys.stdin.read())
root = ET.fromstring(xml_txt)
ns = {"x": "http://www.w3.org/1999/xhtml"}
over = 0
max_x = 0.0
for w in root.findall(".//x:word", ns):
    xmax = float(w.attrib["xMax"])
    if xmax > max_x:
        max_x = xmax
    if xmax > 535.0:
        over += 1
print(f"OVER_535 = {over} (max_xMax_pt = {max_x:.3f})")
if over > 0:
    raise SystemExit(1)
'
echo "=== BIBLIOGRAPHY BIJECTION CHECK ==="
/usr/bin/python3 -B -W error -c '
import pathlib, re
bib_txt = pathlib.Path("references.bib").read_text(encoding="utf-8")
defined = [
    k for t, k in re.findall(r"^@([A-Za-z]+)\s*\{\s*([^,\s]+)", bib_txt, re.M)
    if t.lower() not in ("comment", "preamble", "string")
]
bbl_txt = pathlib.Path("main.bbl").read_text(encoding="utf-8")
bbl_keys = re.findall(r"\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}", bbl_txt)
blg_txt = pathlib.Path("main.blg").read_text(encoding="utf-8")
m = re.search(r"You\x27ve used (\d+) entries,", blg_txt)
used = int(m.group(1)) if m else -1
exact = int(
    len(defined) == len(set(defined))
    and len(defined) == used
    and set(defined) == set(bbl_keys)
)
print(f"BIB_BIJECTION = {len(defined)}/{used} (exact={exact})")
if not exact:
    raise SystemExit(1)
'
echo "=== DETERMINISTIC PDF SHA-256 ==="
echo "PDF_SHA256 = $(sha256sum main.pdf | awk '{print $1}')"

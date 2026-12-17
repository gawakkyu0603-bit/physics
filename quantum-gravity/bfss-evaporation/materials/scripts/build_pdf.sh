#!/usr/bin/env bash
set -euo pipefail
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1700000000}"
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
  echo "BIB_ISSUES_FOUND"
else
  echo "BIB_CLEAN"
fi
echo "=== WARNINGS / OVERFULL IN FINAL PASS ==="
grep -E "Warning|Overfull|Underfull|Error|!" "$LOG_DIR/tex4.log" || echo "ZERO_WARNINGS"
echo "=== PAGE COUNT ==="
grep "Output written on main.pdf" "$LOG_DIR/tex4.log"

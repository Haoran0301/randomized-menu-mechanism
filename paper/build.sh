#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
tmp=$(mktemp -d "${TMPDIR:-.}/.texbuild.XXXXXX")
trap 'rm -rf "$tmp"' EXIT

echo "[1/3] Compiling LaTeX manuscript (pdflatex + bibtex)..."
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$tmp" main.tex > "$tmp/console.txt" || {
    tail -n 35 "$tmp/console.txt"
    exit 1
}
cp references.bib "$tmp/references.bib"
(cd "$tmp" && bibtex main > bibtex.txt) || {
    cat "$tmp/bibtex.txt"
    exit 1
}
cp "$tmp/main.bbl" main.bbl
for pass in 2 3 4; do
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory="$tmp" main.tex > "$tmp/console.txt" || {
        tail -n 35 "$tmp/console.txt"
        exit 1
    }
done

if grep -E 'LaTeX Warning|Overfull|undefined references' "$tmp/main.log"; then
    echo "[ERROR] LaTeX warnings or Overfull boxes detected in main.log!"
    exit 1
fi

cp "$tmp/main.pdf" main.pdf

echo "[2/3] Packaging arXiv-ready submission bundle (arxiv_submission.tar.gz)..."
tar --owner=0 --group=0 --numeric-owner -czf arxiv_submission.tar.gz \
  main.tex \
  main.bbl \
  references.bib \
  demand.tex \
  benchmark_demand.tex \
  benchmark_prices.tex \
  benchmark_gain.tex

grep 'Output written' "$tmp/main.log"
echo "[3/3] Done! Built main.pdf and arxiv_submission.tar.gz (zero LaTeX warnings, zero Overfull boxes)"

#!/bin/bash
# Build main.pdf, then build arxiv_submission.tar.gz and test that it compiles from the tarball alone.
set -euo pipefail
export PATH="$HOME/.TinyTeX/bin/x86_64-linux:$PATH"
cd "$(dirname "$0")"
rm -f main.aux main.bbl main.blg main.log main.out
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
bibtex main | tail -3
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null
echo "== warnings:"; grep -E "Warning|undefined|Overfull" main.log | grep -v "Font shape" | sort | uniq -c | head -30 || true
# arXiv package: tex + bbl + figures (+ class file, in case arXiv's TeX Live lacks aastex701)
FIGS=$(grep -oE '\\(includegraphics(\[[^]]*\])?|plotone|plottwo)\{[^}]+\}' main.tex | sed -E 's/.*\{([^}]+)\}/\1/' | sort -u)
rm -rf _arxiv && mkdir -p _arxiv/figures
cp main.tex main.bbl _arxiv/
cp "$HOME/.TinyTeX/texmf-dist/tex/latex/aastex/aastex701.cls" _arxiv/
for f in $FIGS; do cp "$f" "_arxiv/$f"; done
# arXiv must not try to run bibtex: keep refs only via .bbl
( cd _arxiv && tar czf ../arxiv_submission.tar.gz * )
rm -rf _arxiv_test && mkdir _arxiv_test && tar xzf arxiv_submission.tar.gz -C _arxiv_test
( cd _arxiv_test && pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null && pdflatex -interaction=nonstopmode -halt-on-error main.tex >/dev/null && echo "TARBALL TEST: compiled OK, $(pdfinfo main.pdf 2>/dev/null | grep Pages || echo pages?)" && echo "undefined refs in tarball build: $(grep -cE 'undefined' main.log || true)" )
tar tzf arxiv_submission.tar.gz

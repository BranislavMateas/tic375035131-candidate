#!/bin/bash
# Publish the local archive only after a clean build from its contents.
set -euo pipefail
export PATH="$HOME/.TinyTeX/bin/x86_64-linux:$PATH"
cd "$(dirname "$0")"
mkdir -p ../local
work=$(mktemp -d ../local/.arxiv-build.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/src/figures" "$work/test"

compile() {
    pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex > /dev/null ||
        { tail -40 main.log >&2; return 1; }
}
check_log() {
    if grep -Ei 'undefined (references|citations)|^!|Warning: .*undefined|multiply defined|Rerun to get' main.log; then
        return 1
    fi
    grep -E 'Warning|Overfull' main.log | sort | uniq -c || true
}

rm -f main.aux main.bbl main.blg main.log main.out
compile
bibtex main | tail -3
# The AAS style repeats the comma after titles of some @misc entries.
sed -i 's/},, /}, /g' main.bbl
# The style also puts a space before collaboration names.
sed -i 's/\\bibitem\[{ {/\\bibitem[{{/' main.bbl
compile
compile
compile
check_log

cp main.tex main.bbl "$work/src/"
cp "$(kpsewhich aastex701.cls)" "$work/src/"
grep -oE '\\(includegraphics(\[[^]]*\])?|plotone|plottwo)\{[^}]+\}' main.tex |
    sed -E 's/.*\{([^}]+)\}/\1/' | sort -u |
    while read -r figure; do cp "$figure" "$work/src/$figure"; done

tar --owner=0 --group=0 --numeric-owner -czf "$work/submission.tar.gz" -C "$work/src" aastex701.cls figures main.bbl main.tex
tar xzf "$work/submission.tar.gz" -C "$work/test"
(
    cd "$work/test"
    compile
    compile
    compile
    check_log
    pdfinfo main.pdf | grep Pages
)
pdftotext -layout main.pdf "$work/original.txt"
pdftotext -layout "$work/test/main.pdf" "$work/clean.txt"
cmp "$work/original.txt" "$work/clean.txt"
mv "$work/submission.tar.gz" ../local/arxiv_submission.tar.gz
echo "Verified ../local/arxiv_submission.tar.gz"

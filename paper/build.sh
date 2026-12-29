#!/bin/sh
set -eu
export SOURCE_DATE_EPOCH=1798416000 FORCE_SOURCE_DATE=1
cd "$(dirname "$0")"
run_tex() {
    pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex > main.build || { tail -30 main.build; exit 1; }
}
run_tex
bibtex main
run_tex
run_tex
for pass in 1 2 3; do
    grep -q 'Rerun to get' main.log || break
    run_tex
done
if grep -Ei 'undefined|multiply defined|LaTeX Error|Package .* Error|Rerun to get|Overfull' main.log || grep -Ei '^Warning--|error message' main.blg; then exit 1; fi
pages=$(pdfinfo main.pdf | awk '/^Pages:/{print $2}')
echo "$pages pages"
test "$pages" -le 75

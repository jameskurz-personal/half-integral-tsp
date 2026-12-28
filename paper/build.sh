#!/bin/sh
# Builds paper_final.pdf with tectonic. Fails on LaTeX errors, undefined references or citations,
# duplicate labels, hyperref warnings, overfull boxes above 10pt, em dashes or draft leftovers in the sources, and private paths.
cd "$(dirname "$0")" || exit 1
tectonic --keep-logs --keep-intermediates paper_final.tex >build.log 2>&1 || { tail -30 build.log; exit 1; }
rm -f paper_final.aux paper_final.out paper_final.xdv paper_final.toc
L=paper_final.log; bad=0
fail() { echo "FAIL: $1"; bad=1; }
grep -nE "undefined|multiply defined|^! " "$L" && fail "LaTeX errors, undefined references or duplicate labels"
grep -n "Package hyperref Warning" "$L" && fail "hyperref warnings"
big=$(grep -E "^Overfull .hbox" "$L" | sed -E 's/.*\(([0-9.]+)pt too wide.*/\1/' | awk '$1>10' | wc -l | tr -d ' ')
echo "overfull hboxes: $(grep -cE '^Overfull .hbox' "$L"), above 10pt: $big"
[ "$big" = 0 ] || { grep -E "^Overfull .hbox" "$L"; fail "overfull boxes"; }
dup=$(cat sections/*.tex | grep -o '\\label{[^}]*}' | sort | uniq -d); [ -z "$dup" ] || fail "duplicate labels: $dup"
grep -n -- '---' sections/*.tex paper_final.tex | grep -v '^paper_final.tex:[0-9]*:%' && fail "em dash"
grep -nE '/Users/|/home/|[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}\.[0-9]{1,3}|TODO|\?\?' sections/*.tex paper_final.tex scripts/* && fail "private path, address or leftover"
if command -v pdftotext >/dev/null; then
  pdftotext paper_final.pdf - | grep -n '??' && fail "unresolved reference in the PDF"
  echo "pages: $(pdfinfo paper_final.pdf | awk '/^Pages/{print $2}')"
fi
[ $bad = 0 ] && echo "clean build"
exit $bad

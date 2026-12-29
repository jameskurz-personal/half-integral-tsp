% Preserve the supplied bibliographic text and sort by citation key.
ENTRY {note} {} {}
FUNCTION {presort} { cite$ "l" change.case$ 'sort.key$ := }
FUNCTION {begin.bib} { "\begin{thebibliography}{99}" write$ newline$
 "\setlength{\itemsep}{0pt plus 1pt}" write$ newline$ }
FUNCTION {misc} { "\bibitem{" cite$ * "} " * note * write$ newline$ }
FUNCTION {end.bib} { "\end{thebibliography}" write$ newline$ }
READ
ITERATE {presort}
SORT
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}

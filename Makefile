.PHONY: all html pdf open open-pdf clean clean-pdf

all: html

html:
	./render.R

pdf:
	cd report && pdflatex -interaction=nonstopmode main.tex \
		&& bibtex main \
		&& pdflatex -interaction=nonstopmode main.tex \
		&& pdflatex -interaction=nonstopmode main.tex

open:
	open src/rapport/rapport.html

open-pdf:
	open report/main.pdf

clean:
	rm -f src/rapport/rapport.html src/rapport/*.knit.md

clean-pdf:
	rm -f report/*.aux report/*.bbl report/*.blg report/*.log report/*.out \
		report/*.toc report/*.lof report/*.lot report/*.fls report/*.fdb_latexmk \
		report/sections/*.aux report/frontmatter/*.aux


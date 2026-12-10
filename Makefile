.PHONY: overleaf-pull overleaf-push overleaf-status all assets pdf zip rebuild open open-pdf clean distclean

R_SRCS       := $(wildcard src/*.R) data/proschan1963.csv
TEX_SRCS     := report/main.tex report/preamble.tex report/references.bib \
                $(wildcard report/frontmatter/*.tex) \
                $(wildcard report/sections/*.tex)
ASSETS_STAMP := report/generated/.assets.stamp

all: pdf

# Step 1: Execute R code -> data/generated/, report/figures/, report/tables/, report/generated/metrics.tex
assets: $(ASSETS_STAMP)

$(ASSETS_STAMP): $(R_SRCS)
	Rscript src/export_report_assets.R
	@mkdir -p report/generated
	@touch $(ASSETS_STAMP)

# Step 2: Compile LaTeX PDF from generated assets + LaTeX sources
pdf: report/main.pdf

report/main.pdf: $(ASSETS_STAMP) $(TEX_SRCS)
	cd report && pdflatex -interaction=nonstopmode main.tex \
		&& bibtex main \
		&& pdflatex -interaction=nonstopmode main.tex \
		&& pdflatex -interaction=nonstopmode main.tex

# Package a self-contained Overleaf-ready archive of report/
zip: $(ASSETS_STAMP)
	rm -f report.zip
	cd report && zip -r ../report.zip \
		main.tex preamble.tex references.bib \
		assets frontmatter sections tables figures generated/metrics.tex \
		-x "*.DS_Store"

# Sync with the Overleaf project through its Git remote (clone in ~/Documents/overleaf-git)
overleaf-pull:
	scripts/overleaf.sh pull

overleaf-push:
	scripts/overleaf.sh push

overleaf-status:
	scripts/overleaf.sh status

# Force a complete end-to-end rebuild (R simulations + LaTeX)
rebuild:
	rm -f $(ASSETS_STAMP)
	$(MAKE) clean
	$(MAKE) pdf

open:
	open report/main.pdf

open-pdf: open

clean:
	rm -f report/*.aux report/*.bbl report/*.blg report/*.log report/*.out \
		report/*.toc report/*.lof report/*.lot report/*.fls report/*.fdb_latexmk \
		report/sections/*.aux report/frontmatter/*.aux

distclean: clean
	rm -f report/main.pdf report.zip $(ASSETS_STAMP)
	rm -rf data/generated report/generated report/tables
	rm -f report/figures/fig*.png

# Power Law Process & Reliability — BE Poisson Processes (5ModIA)

Code and reproducible LaTeX report for the 5ModIA project **Poisson Processes Applied to Actuarial Science and Reliability** (INSA Toulouse / ENSEEIHT).

The compiled report is located at [`report/main.pdf`](report/main.pdf). This README documents only the repository layout, setup, and build pipeline.

---

## Repository Structure

```text
.
├── Makefile                      # Incremental code-to-PDF build pipeline
├── BE_Poisson.Rproj              # RStudio project file
├── data/
│   ├── proschan1963.csv          # Raw Boeing 720 air-conditioning failure intervals
│   └── generated/                # (gitignored) Exported simulation CSVs & pipeline_results.rds
├── src/
│   ├── config.R                  # Central parameters, horizons, seeds, and Monte Carlo counts
│   ├── power_law.R               # Core PLP simulation, MLE, CIs, and Møller/Lilliefors GoF
│   ├── 01_convergences_mle.R     # MLE convergence, asymptotic normality, degeneracy, and bias
│   ├── 02_intervalles_confiance.R# Empirical coverage and width of exact/asymptotic CIs
│   ├── 03_test_adequation.R      # GoF empirical level and power against out-of-model alternatives
│   ├── 04_proschan.R             # Boeing 720 segmentation, GoF testing, and parameter estimation
│   └── export_report_assets.R    # End-to-end exporter: data, figures, LaTeX tables, and metrics
├── KScorrect/                    # Git submodule: forked KScorrect (branch `be`, adds `cache = TRUE`)
├── report/                       # Self-contained LaTeX project (ready to zip for Overleaf)
│   ├── main.tex                  # Master LaTeX entrypoint (metadata, document structure)
│   ├── preamble.tex              # Packages, typography, colors, theorem environments
│   ├── references.bib            # IEEE bibliography
│   ├── assets/                   # Institution logos (INSA, N7)
│   ├── figures/                  # Auto-generated English PNG plots (fig00..fig14)
│   ├── frontmatter/              # Title page and nomenclature (acronyms & symbols)
│   ├── sections/                 # Hand-edited report sections (01..07)
│   ├── tables/                   # Auto-generated booktabs tables (proschan_gof.tex, proschan_fit.tex)
│   ├── generated/                # Auto-generated LaTeX macros (metrics.tex) + Make stamp
│   └── main.pdf                  # Compiled report
└── references/                   # Source papers, lecture notes, and project brief
```

---

## Prerequisites & Setup

### 1. Clone with submodules

The repository uses a forked `KScorrect` submodule (branch `be`) that caches Lilliefors Monte Carlo null distributions (`cache = TRUE` in `KScorrect::LcKS()`).

```bash
git clone --recurse-submodules <repo-url>
# Or, if already cloned:
git submodule update --init --recursive
```

### 2. R environment

Install the required CRAN packages and the local `KScorrect` submodule:

```bash
Rscript -e 'install.packages(c("ggplot2", "patchwork", "rprojroot"))'
R CMD INSTALL KScorrect
```

### 3. LaTeX toolchain

A standard TeX Live distribution providing `pdflatex`, `bibtex`, and common packages (`amsmath`, `amsthm`, `booktabs`, `caption`, `cite`, `enumitem`, `fancyhdr`, `geometry`, `graphicx`, `hyperref`, `lmodern`, `microtype`, `titlesec`, `xcolor`).

---

## Code-to-PDF Build Pipeline

The report is built directly from the R code so that figures, tables, and numerical values cited in the prose stay synchronized with the simulations:

```text
src/*.R + data/proschan1963.csv
        │
        ▼  Rscript src/export_report_assets.R
        ├── data/generated/*.csv & pipeline_results.rds
        ├── report/figures/fig00..fig14.png
        ├── report/tables/proschan_{gof,fit}.tex
        └── report/generated/metrics.tex   (\Val... macros loaded by report/main.tex)
        │
        ▼  pdflatex -> bibtex -> pdflatex (x2)
report/main.pdf
```

### `Makefile` commands

| Command | Action |
| :--- | :--- |
| `make` (or `make pdf`) | Incremental build: re-runs R **only** if `src/*.R` or `data/proschan1963.csv` changed, then recompiles `report/main.pdf` if assets or `.tex`/`.bib` changed. |
| `make assets` | Runs `src/export_report_assets.R` when R sources or data changed (updates `report/generated/.assets.stamp`). |
| `make rebuild` | Forces a full end-to-end rebuild from scratch (all R simulations + clean LaTeX build, ~50 s). |
| `make zip` | Creates a self-contained `report.zip` archive ready to import directly into Overleaf. |
| `make open` | Opens `report/main.pdf`. |
| `make clean` | Removes LaTeX auxiliary files (`*.aux`, `*.log`, `*.bbl`, etc.). |
| `make distclean` | Runs `clean` and deletes all generated outputs (`report/main.pdf`, `report.zip`, `data/generated/`, `report/generated/`, `report/tables/`, `report/figures/fig*.png`). |

---

## Running Individual Analyses & Configuration

- **Central configuration**: edit [`src/config.R`](src/config.R) to adjust true parameters (`alpha_true`, `beta_true`), horizons (`T_values`), Monte Carlo counts (`M`, `B`), or seeds. Running `make` afterward automatically detects the change, regenerates all figures/tables/macros, and recompiles the PDF.
- **Standalone scripts**: each analysis script can be run independently from the repository root:
  ```bash
  Rscript src/01_convergences_mle.R
  Rscript src/02_intervalles_confiance.R
  Rscript src/03_test_adequation.R
  Rscript src/04_proschan.R
  ```

---

## Editing the Report

- **Edit manually**:
  - Metadata (title, authors, supervisor, date): [`report/main.tex`](report/main.tex)
  - Styling and layout: [`report/preamble.tex`](report/preamble.tex), [`report/frontmatter/`](report/frontmatter/)
  - Report prose and proofs: [`report/sections/01_introduction.tex`](report/sections/01_introduction.tex) through [`report/sections/07_appendices.tex`](report/sections/07_appendices.tex)
  - References: [`report/references.bib`](report/references.bib)
- **Do not edit manually** (overwritten by `src/export_report_assets.R`):
  - `report/figures/fig00..fig14.png`
  - `report/tables/proschan_gof.tex`, `report/tables/proschan_fit.tex`
  - `report/generated/metrics.tex`
  - `data/generated/`

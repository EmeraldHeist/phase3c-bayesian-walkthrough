# Phase 3C Bayesian walkthrough: files and how to re-render

This directory contains a meeting-ready Quarto walkthrough of the saved Phase 3C bortezomib–KEGG proteasome work. It is a teaching and review artifact, not a refit.

## Files

- `phase3c_bayesian_walkthrough.qmd`: source document.
- `phase3c_bayesian_walkthrough.html`: rendered self-contained meeting copy (GitHub shows it as source code; read it at https://emeraldheist.github.io/phase3c-bayesian-walkthrough/).
- `README.md`: the walkthrough itself as Markdown, shown on the repository front page (converted from the rendered page; code is collapsed).
- `figures/`: the five figures as PNG files, extracted from the rendered page.

## Render

From this directory:

```bash
quarto render phase3c_bayesian_walkthrough.qmd
```

The standard render only reads saved CSV and text artifacts. It does not load model objects, perform MCMC, make posterior draws, calculate LOO, or refit any model.

## Dependencies

- Quarto 1.10.18 or later
- R 4.5.2 or later
- R packages: `readr`, `dplyr`, `ggplot2`, `scales`, `knitr`

If any R package is absent, install it outside the analysis directories with:

```r
install.packages(c("readr", "dplyr", "ggplot2", "scales", "knitr"))
```

## Inputs read

- `/home/ubuntu/PROJECT_RECOVERY_AUDIT_2026_10_15/PHASE3C_CANCER_TYPE_20261015/PHASE3C_BORTEZOMIB_PILOT_20261015/INPUT_BORTEZOMIB_PROTEASOME.csv`
- V2 and V3 diagnostic and posterior-predictive CSVs under that pilot directory
- `/home/ubuntu/PROJECT_RECOVERY_AUDIT_2026_10_15/PHASE3C_CANCER_TYPE_20261015/FIT_V4/MODEL_COMPARISON_DIAGNOSTICS.csv`

The authoritative raw project source remains `/data/home/ubuntu/tpw_poc`. It is not modified by rendering this walkthrough.

## Reproducing summaries versus refitting

Rendering regenerates only plots and tables from saved artifacts. Reproducing any Bayesian fit would require a deliberate, opt-in run of the preserved source scripts and is outside this walkthrough's default workflow. Do not refit before completing the documented M1-H qualification plan.

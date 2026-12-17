# Phase 3C Bayesian walkthrough

This directory contains a meeting-ready Quarto walkthrough of the saved Phase 3C bortezomib–KEGG proteasome work. It is a teaching and review artifact, not a refit.

## Read it online

**Full walkthrough (rendered page): https://emeraldheist.github.io/phase3c-bayesian-walkthrough/**

GitHub shows `.html` files as source code, so use the link above to read the rendered page. A Markdown copy that GitHub displays directly is in [`phase3c_bayesian_walkthrough.md`](phase3c_bayesian_walkthrough.md). The figures from it are below.

## Figures

![Figure 1](figures/fig1.png)

*Figure 1: Number of unique NCI-60 cell lines per tissue group in the saved Phase 3C pilot input. These are cell-line counts, not independent pathway-response observations. The smallest group is especially important when interpreting cancer-type terms.*

![Figure 2](figures/fig2.png)

*Figure 2: Observed pathway-score distributions by dose and time. Points are individual rows; boxplots summarize observed values, not posterior estimates. The plot helps assess coverage and does not establish dose or time effects after adjustment for the hierarchy.*

![Figure 3](figures/fig3.png)

*Figure 3: Largest R-hat values in the saved V3 diagnostics. The dashed line is the project’s <1.01 qualification threshold. The tissue-intercept standard deviation was the maximum-R-hat parameter, so the concern is specifically about the tissue variance component.*

![Figure 4](figures/fig4.png)

*Figure 4: Saved posterior-predictive interval coverage for V2 and V3. Each point is an observed pathway score; vertical bars are saved 95% posterior predictive intervals. These diagnostics are descriptive only because V2 and V3 did not both meet the project’s qualification criteria.*

![Figure 5](figures/fig5.png)

*Figure 5: Maximum R-hat in the saved V4 short-run comparison. The dashed line is the stated qualification criterion, below 1.01. M1-H is the only candidate below the line, but proximity to the threshold and incomplete PPC qualification make it conditional.*

## Files

- `phase3c_bayesian_walkthrough.qmd`: source document.
- `phase3c_bayesian_walkthrough.html`: rendered self-contained meeting copy (open it through the link above, not on the GitHub file page).
- `phase3c_bayesian_walkthrough.md`: Markdown copy of the walkthrough that GitHub renders directly (converted from the rendered page; code is collapsed).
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

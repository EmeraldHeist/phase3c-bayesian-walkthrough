# Phase 3C walkthrough: bortezomib, proteasome response, and Bayesian model qualification

*DCDS NCI-60 hierarchical drug-response project. Meeting copy generated from saved project artifacts. Published October 22, 2026.*

> Markdown copy of the rendered walkthrough so GitHub shows it directly. Rendered page: https://emeraldheist.github.io/phase3c-bayesian-walkthrough/ · Source: [`phase3c_bayesian_walkthrough.qmd`](phase3c_bayesian_walkthrough.qmd). Code blocks are collapsed under "Code".

## Abstract

This walkthrough examines a bounded question within the DCDS NCI-60 project: **for bortezomib and the KEGG proteasome pathway score, what patterns are associated with dose, exposure time, cell line, and cancer type?** The saved Phase 3C input contains 343 observations from 60 cell lines in 9 tissue groups. Each outcome is an observed log2 fold-change pathway score, not a clinical endpoint and not a posterior estimate.

The project first tested whether its priors produced plausible simulated data. The original prior-predictive gate failed; a revised prior set passed. V2 then completed but had one divergent MCMC transition. V3 removed divergences, yet its tissue standard-deviation parameter had R-hat 1.0127, above the project threshold of 1.01. A **short-run V4 candidate comparison was executed**. The M1-H model, with cancer-type fixed effects, cell-line effects, and time-dependent residual variability, was the only candidate under the short-run R-hat threshold (1.0098), with zero divergences and zero treedepth hits. It remains a *conditional* candidate, not a confirmed biological result, because longer qualification sampling and complete condition-specific posterior-predictive checks are still required.

**Immediate next step:** qualify M1-H with longer sampling on frozen data and the documented priors, then inspect posterior predictions by dose, time, tissue, and cell line before interpreting cancer-type contrasts.

**Important: Bottom line for the meeting**

The evidence supports a model-development conclusion: M1-H is the most promising *short-run* candidate. It does **not** yet support a confirmatory claim that cancer types differ biologically in bortezomib-associated proteasome response.

## A 30-minute core path

| Time | Read/discuss | Decision it supports |
|---:|----|----|
| 0–5 min | Abstract, question, and data hierarchy | Are we asking the right scientific question? |
| 5–12 min | Bayesian concepts and model structure | Do the model components match the design? |
| 12–20 min | V2/V3 diagnostic story | Why were earlier fits not interpretable? |
| 20–27 min | V4 comparison | Why is M1-H conditional rather than accepted? |
| 27–30 min | Next-step table and questions | What must happen before inference? |

For a 60-minute meeting, add the code walkthrough, figures, and appendices.

## 1. Research context and questions

The broader project studies NCI-60 transcriptional drug-response data. Phase 3C narrows that broad work to a pathway-response analysis. It does not test clinical efficacy and should not be read as evidence that bortezomib succeeds or fails in patients.

### Phase 3C questions

1.  How do observed KEGG proteasome pathway scores vary across bortezomib dose and exposure time?
2.  How much variation remains among repeated observations from the same cell line?
3.  After accounting for dose, time, and cell-line structure, is there enough evidence to retain a cancer-type component?
4.  Which model structure is computationally qualified for a later biological interpretation?

The estimand is conditional: model terms describe differences in the observed pathway-score scale after the included covariates and grouping assumptions. They are not causal treatment effects and do not establish clinical response.

## 2. Data and study design

### What one row means

One row represents one observed bortezomib × KEGG proteasome pathway response for a cell line, at a dose and exposure time. The response, `pathway_score`, is a deterministic treatment-minus-control pathway summary on the log2 fold-change scale. It is not standardized for the fitted Phase 3C models, although the input also retains a derived `z_response` column.

| Field | Meaning |
|:---|:---|
| pathway_score | Observed KEGG proteasome pathway response, log2 fold-change scale. |
| dose_nM | Nominal bortezomib concentration; modeled categorically in these scripts. |
| time_hours | Exposure duration in hours; modeled categorically in these scripts. |
| cell_line | NCI-60 cell-line identifier; repeated observations from a line are not independent biological units. |
| tissue | Cancer/tissue group associated with the cell line. |
| n_genes | Gene-count field retained in the input; missing for this pathway input. |
| case_mean / case_sd | Derived within-case summary fields retained for provenance. |
| z_response | Derived standardized response; not the response used in the V2/V3/V4 formulas. |

Data dictionary for the saved pilot input. {.caption-top .table .table-sm .table-striped .small}

### Actual hierarchy

```mermaid
flowchart TD
  A[343 observed pathway-score rows] --> B[60 NCI-60 cell lines]
  B --> C[9 tissue / cancer-type groups]
  A --> D[Dose level]
  A --> E[Exposure time]
  A --> F[Observed KEGG proteasome score<br/>log2 fold-change]
  C --> G[Some groups are sparse]
  B --> H[Repeated rows within a line]
```

The nested model treats cell lines as belonging to tissues. The fixed-effect candidate instead represents tissue directly with a set of regularized coefficients. These are alternative modeling choices, not interchangeable labels.

### Group sizes and design imbalance

<details><summary>Code</summary>

``` r
ggplot(tissue_n, aes(x = reorder(tissue, cell_lines), y = cell_lines)) +
  geom_col(fill = "#2C7FB8") +
  geom_text(aes(label = cell_lines), hjust = -0.15, size = 3.5) +
  coord_flip(clip = "off") +
  scale_y_continuous(expand = expansion(mult = c(0, .12))) +
  labs(x = NULL, y = "Unique cell lines") +
  theme_minimal(base_size = 12)
```

</details>

![Figure 1](figures/fig1.png)

*Figure 1: Number of unique NCI-60 cell lines per tissue group in the saved Phase 3C pilot input. These are cell-line counts, not independent pathway-response observations. The smallest group is especially important when interpreting cancer-type terms.*


<details><summary>Code</summary>

``` r
ggplot(dat, aes(x = dose, y = pathway_score, colour = time)) +
  geom_boxplot(aes(group = interaction(dose, time)), colour = "grey45", outlier.shape = NA,
               position = position_dodge(width = .75)) +
  geom_point(position = position_jitterdodge(jitter.width = .08, dodge.width = .75),
             alpha = .40, size = 1.5) +
  labs(x = "Dose (nM, modeled as a factor)", y = "Pathway score (log2 fold change)",
       colour = "Time (hours)") +
  theme_minimal(base_size = 12)
```

</details>

![Figure 2](figures/fig2.png)

*Figure 2: Observed pathway-score distributions by dose and time. Points are individual rows; boxplots summarize observed values, not posterior estimates. The plot helps assess coverage and does not establish dose or time effects after adjustment for the hierarchy.*


## 3. Bayesian ideas used in this project

**Note: A compact translation**

Bayesian modeling combines three pieces:

- A **likelihood**: a probability model for the observed pathway scores given model parameters.
- **Priors**: assumptions about plausible parameter sizes before using these observed scores.
- A **posterior**: the updated distribution of parameters after combining the data and priors.

A **posterior prediction** asks, “If this model were adequate, what scores would it predict for observations like these?” Passing a computational check does not by itself prove the model is biologically valid.

### Hierarchy, partial pooling, and shrinkage

A **hierarchical model** recognizes that repeated rows from a cell line are related and that cell lines belong to tissues. **Partial pooling** means small groups are informed partly by their own data and partly by the overall pattern. This prevents very small groups from producing implausibly extreme estimates. The resulting pull toward typical values is called **shrinkage**.

In these scripts, a **fixed effect** is a separately estimated coefficient for each represented tissue level, while a **random effect** is a set of group deviations modeled as draws from a shared distribution. “Fixed” and “random” here describe parameterization, not whether a cancer type is scientifically fixed or random.

### Sampling diagnostics

The models use MCMC, a procedure that produces **posterior draws**. A **chain** is one independent sampling run; **warmup** is the adaptation period discarded before inference.

- **R-hat** compares chains. Values near 1 indicate chains look similar. This project used a qualification threshold below 1.01.
- **Effective sample size (ESS)** estimates how much independent information remains after autocorrelation. Larger is generally better.
- A **divergence** is an MCMC warning that the sampler struggled with posterior geometry. The project required zero divergences.
- A **treedepth hit** means the sampler reached its exploration limit. Persistent hits warrant investigation.
- A **credible interval** is a posterior interval: under the model and priors, it contains the parameter with the stated posterior probability. It is not the same object as a frequentist confidence interval.

**Prior-predictive checking** simulates data from priors before fitting observed data. **Posterior-predictive checking** compares fitted-model predictions with observed data. Both are model checks, not tests of clinical relevance.

## 4. Methods and readable code

### 4.1 Build and validate the analysis input

**Purpose.** Use the frozen authoritative matrix, then retain only bortezomib and KEGG proteasome rows. The scripts verify the expected row count before fitting.

<details><summary>Code</summary>

``` r
# Refactored, readable equivalent of the input step in scripts 06–10.
library(readr)
library(dplyr)

project_root <- "/data/home/ubuntu/tpw_poc"
analysis_data <- read_csv(
  file.path(project_root, "hierarchical_drug_response/data/PHASE1_DRUG_PATHWAY_RESPONSE_LONG.csv"),
  show_col_types = FALSE
) |>
  filter(drug == "bortezomib", pathway == "KEGG proteasome") |>
  mutate(
    tissue = factor(tissue), cell_line = factor(cell_line),
    dose = factor(dose_nM), time = factor(time_hours)
  )

stopifnot(nrow(analysis_data) == 343)
```

</details>

The saved pilot input confirms the required count: 343 rows, 60 cell lines, and 9 tissues. The original scripts are the scientific source of record; this is a readability refactor and was not used to refit anything.

### 4.2 The V2/V3 model in words

The fitted response model was a Student-t likelihood. Student-t residuals can be more tolerant of unusual observations than a Normal likelihood, depending on the estimated degrees of freedom.

`pathway_score ~ dose + time + dose:time + (1 | tissue) + (1 | tissue:cell_line)`

In plain language: estimate dose, time, and dose-by-time patterns; allow tissues to differ in their baseline; and allow cell lines within tissues to differ in their baseline. The `dose:time` term permits the dose pattern to vary by exposure time.

<details><summary>Code</summary>

``` r
# Exact structural formula used by V2 and V3; brms code was not run for this report.
formula_v2_v3 <- brms::bf(
  pathway_score ~ dose + time + dose:time +
    (1 | tissue) + (1 | tissue:cell_line)
)

# Revised V2/V3 priors on the observed log2-response scale.
priors_v2_v3 <- c(
  brms::prior_string(sprintf("normal(%s, 0.5)", mean(analysis_data$pathway_score)), class = "Intercept"),
  brms::prior(normal(0, 0.2), class = "b"),
  brms::prior(normal(0, 0.2), class = "sd"),
  brms::prior(exponential(5), class = "sigma"),
  brms::prior(gamma(10, 1), class = "nu")
)
```

</details>

### 4.3 Prior-predictive gate

The first pilot used broader priors and failed the locally defined gate: 30.86% of simulated values exceeded absolute magnitude 2 log2 units, while the frozen criterion was below 5%. This is not a universal Bayesian rule. It is a project-specific plausibility screen tied to the observed response scale.

The revised V2 prior specification used intercept SD 0.5, coefficient and group-SD scales of 0.2, residual Exponential(rate 5), and `nu` Gamma(10, 1). Its saved report says 0.899% of simulated values exceeded the ±2 range, so the revised prior-predictive gate passed. This passed gate authorized fitting; it did not validate the final model.

### 4.4 V4 candidates

<details><summary>Code</summary>

``` r
# Readable equivalent of the V4 candidate formulas. Do not run brm() in the default workflow.
v4_formulas <- list(
  M0 = brms::bf(pathway_score ~ dose * time + (1 | cell_line)),
  M1 = brms::bf(pathway_score ~ dose * time + tissue + (1 | cell_line)),
  M1H = brms::bf(pathway_score ~ dose * time + tissue + (1 | cell_line), sigma ~ 1 + time),
  M2 = brms::bf(pathway_score ~ dose * time + (1 | tissue) + (1 | tissue:cell_line))
)
```

</details>

| Candidate | Structure | Scientific/computational role |
|----|----|----|
| M0 | Cell-line-only random intercepts | Baseline without cancer-type term |
| M1 | Regularized tissue fixed effects + cell-line random intercepts | Retains cancer-type contrasts directly |
| M1-H | M1 plus `sigma ~ 1 + time` | Allows residual spread to differ by time |
| M2 | Tissue and nested cell-line random intercepts | Partial pooling of tissue variation |

**Warning: Important implementation detail**

The later V4 M1-H refit in `10_fit_v4_m1h_m2.R` changes the residual-scale prior parameterization from the first V4 script. The saved comparison table is the current artifact, but it is a short-run comparison, not a final qualified analysis. This report does not treat the earlier saved M1-H PPC CSV as a completed PPC for the later refit.

## 5. Challenges and model revisions

| Stage | What completed | Key diagnostics | Decision |
|----|----|----|----|
| Initial pilot | Prior-predictive simulation | 30.86% outside ±2 log2 units; gate required \<5% | Do not fit observed data |
| Revised priors | Prior-predictive simulation | 0.899% outside ±2; gate passed | Proceed to observed-data fit |
| V2 | Hierarchical observed-data fit | Max R-hat 1.005329; 1 divergence; 0 treedepth hits | Failed zero-divergence rule |
| V3 | Higher-`adapt_delta` refit | 0 divergences; 0 treedepth hits; max R-hat 1.012701 for `sd_tissue__Intercept` | Failed R-hat rule |
| V4 | Short-run M0/M1/M1-H/M2 comparison | M1-H max R-hat 1.009813; 0 divergences; 0 treedepth hits; min bulk ESS 396.7 | Conditional candidate only |

Increasing `adapt_delta` can reduce divergences because it asks the sampler to take more cautious trajectories. It does not guarantee that a weakly informed parameter becomes identifiable. The V3 pattern is consistent with weak identification of the tissue variance relative to cell-line variation, but that is an interpretation of the evidence rather than a proven diagnosis.

### V3 diagnostic focus

<details><summary>Code</summary>

``` r
v3_diag |> arrange(desc(rhat)) |> slice_head(n = 10) |> 
  ggplot(aes(x = reorder(variable, rhat), y = rhat, fill = variable == "sd_tissue__Intercept")) +
  geom_col(show.legend = FALSE) +
  geom_hline(yintercept = 1.01, linetype = 2, colour = "#B2182B") +
  coord_flip() +
  scale_fill_manual(values = c(`TRUE` = "#B2182B", `FALSE` = "#4D9221")) +
  labs(x = NULL, y = "R-hat") +
  theme_minimal(base_size = 12)
```

</details>

![Figure 3](figures/fig3.png)

*Figure 3: Largest R-hat values in the saved V3 diagnostics. The dashed line is the project’s &lt;1.01 qualification threshold. The tissue-intercept standard deviation was the maximum-R-hat parameter, so the concern is specifically about the tissue variance component.*


## 6. Saved results and visuals

### V2 and V3 posterior-predictive summaries

The saved V2/V3 PPC tables contain observed scores and posterior predictive interval summaries. They help describe whether predictions cover individual observations. They do not replace the required condition-specific PPC review, and the V3 fit itself failed the R-hat qualification rule.

<details><summary>Code</summary>

``` r
ppc_plot_data <- bind_rows(
  mutate(v2_ppc, version = "V2"),
  mutate(v3_ppc, version = "V3")
) |> mutate(row = row_number())

ggplot(ppc_plot_data, aes(x = row, y = observed)) +
  geom_linerange(aes(ymin = lower, ymax = upper), alpha = .25, colour = "#2C7FB8") +
  geom_point(size = .65, alpha = .65) +
  facet_wrap(~version, ncol = 1) +
  labs(x = "Input-row order", y = "Pathway score (log2 fold change)") +
  theme_minimal(base_size = 12)
```

</details>

![Figure 4](figures/fig4.png)

*Figure 4: Saved posterior-predictive interval coverage for V2 and V3. Each point is an observed pathway score; vertical bars are saved 95% posterior predictive intervals. These diagnostics are descriptive only because V2 and V3 did not both meet the project’s qualification criteria.*


### V4 short-run diagnostics

<details><summary>Code</summary>

``` r
ggplot(v4, aes(x = reorder(model_label, max_rhat), y = max_rhat, fill = model_label == "M1-H")) +
  geom_col(show.legend = FALSE) +
  geom_hline(yintercept = 1.01, linetype = 2, colour = "#B2182B") +
  geom_text(aes(label = sprintf("%.4f", max_rhat)), vjust = -0.35, size = 3.5) +
  scale_fill_manual(values = c(`TRUE` = "#4D9221", `FALSE` = "#999999")) +
  scale_y_continuous(limits = c(1.000, max(v4$max_rhat) + .003)) +
  labs(x = "Candidate model", y = "Maximum R-hat") +
  theme_minimal(base_size = 12)
```

</details>

![Figure 5](figures/fig5.png)

*Figure 5: Maximum R-hat in the saved V4 short-run comparison. The dashed line is the stated qualification criterion, below 1.01. M1-H is the only candidate below the line, but proximity to the threshold and incomplete PPC qualification make it conditional.*


| Model | Maximum R-hat | Minimum bulk ESS | Minimum tail ESS | Divergences | Treedepth hits |
|:---|:---|:---|:---|---:|---:|
| M0 | 1.0137 | 332.8 | 563.5 | 0 | 0 |
| M1 | 1.0128 | 443.0 | 789.7 | 0 | 0 |
| M1-H | 1.0098 | 396.7 | 709.1 | 0 | 0 |
| M2 | 1.0159 | 318.7 | 779.4 | 0 | 0 |

Saved V4 short-run diagnostic comparison. The table reports sampler diagnostics, not held-out predictive performance or biological effect size. {.caption-top .table .table-sm .table-striped .small}

## 7. What the project currently supports

### Supported

- The Phase 3C pilot input is a defined dataset of 343 observed rows, 60 cell lines, and 9 tissues.
- The initial prior set was implausibly broad under the project’s stated prior-predictive criterion; the revised prior set passed that criterion.
- V2 and V3 were completed but did not pass all prespecified diagnostic criteria.
- V4 short runs were executed. M1-H had the best sampler qualification among the four saved candidates.

### Not established

- A confirmatory cancer-type-associated difference in bortezomib-related proteasome response.
- A final qualified M1-H posterior or cancer-type contrast.
- Completed condition-specific V4 posterior-predictive adequacy.
- Held-out predictive performance or clinical efficacy.

### Why M1-H is conditional

M1-H is below the stated R-hat cutoff by a narrow margin (1.0098 versus \<1.01), has zero recorded divergences, and has no recorded treedepth hits. Its minimum bulk ESS is 396.7, and the project decision explicitly requires longer sampling and complete condition-specific PPCs. A narrow diagnostic pass should be treated as a candidate for qualification, not strong evidence that the model is adequate.

## 8. Prioritized next steps

| Priority | Task | Scientific reason | Required input | Expected output / acceptance criterion | Decision enabled |
|---:|----|----|----|----|----|
| 1 | Run a longer M1-H qualification fit | Short-run result is conditional | Frozen Phase 3C input and documented M1-H priors | R-hat \<1.01, zero divergences, no persistent treedepth saturation, adequate ESS | Whether M1-H is sampler-qualified |
| 2 | Create PPCs by dose, time, tissue, and cell line | Global summaries can hide condition-specific misfit | Qualified M1-H fit | Readable condition-specific PPC evidence judged adequate | Whether fitted predictions resemble observed patterns |
| 3 | Review sparse groups, especially prostate | Small group sizes make separate contrasts unstable | Cell-line/tissue counts and qualified posterior | Explicit sensitivity/interpretation decision | Whether tissue contrasts are defensible |
| 4 | Interpret tissue contrasts only after 1–3 | Prevents diagnostic success from being mistaken for biology | Qualified model and PPCs | Estimates with intervals and stated estimand | Limited biological interpretation |
| Optional | Extend to other drugs/pathways | Broader scope needs qualified base workflow | Approved Phase 3C workflow | New preregistered/qualified analyses | Expansion decision |

**Tip: Questions for the meeting**

1.  Does the pathway-score estimand answer the biological question we care about?
2.  Are the revised prior scales plausible on the observed log2-response scale?
3.  Is treating dose and time as categorical appropriate for this dataset?
4.  Is a cancer-type fixed-effect model more useful here than a weakly identified tissue random-effect model?
5.  What PPC patterns would make us reject M1-H even if its sampler diagnostics pass?

## Appendix A. Glossary

| Term | Plain-language meaning |
|----|----|
| Prior | Assumption about plausible parameter values before seeing the current outcome data. |
| Likelihood | Model for how observed scores arise given parameter values. |
| Posterior | Updated uncertainty about parameters after combining priors and data. |
| Partial pooling | Sharing information across related groups while retaining group differences. |
| Shrinkage | Pulling weakly informed group estimates toward an overall pattern. |
| MCMC draw | One sampled value from an approximation to the posterior distribution. |
| R-hat | Cross-chain convergence diagnostic; near 1 is desirable. |
| ESS | Approximate number of independent draws after accounting for autocorrelation. |
| Divergence | Sampler warning that can indicate difficult posterior geometry. |
| PPC | Comparison of model-generated predictions with observed data. |
| Weak identification | Several parameter values or variance decompositions fit nearly similarly, leaving a component uncertain. |

## Appendix B. Provenance and scope

This document reads saved CSV/text artifacts only during rendering. It does not load fitted `.rds` objects, sample posterior draws, calculate LOO, perform MCMC, or refit models.

| Artifact | Project source |
|----|----|
| Authoritative response matrix | `/data/home/ubuntu/tpw_poc/hierarchical_drug_response/data/PHASE1_DRUG_PATHWAY_RESPONSE_LONG.csv` |
| Saved Phase 3C pilot input | `PHASE3C_BORTEZOMIB_PILOT_20261015/INPUT_BORTEZOMIB_PROTEASOME.csv` |
| Initial/revised prior documentation | `PILOT_STATUS.md`; `PRIOR_REVISION_v2/PRIOR_PREDICTIVE_REPORT_V2.md` |
| V2 evidence | `FIT_V2/PILOT_FINAL_STATUS.md`; `MCMC_DIAGNOSTICS_V2.csv`; `POSTERIOR_PREDICTIVE_CHECK_V2.csv` |
| V3 evidence | `FIT_V3/PILOT_DIAGNOSTIC_REPORT_V3.md`; `MCMC_DIAGNOSTICS_V3.csv`; `POSTERIOR_PREDICTIVE_CHECK_V3.csv` |
| V4 evidence | `FIT_V4/MODEL_COMPARISON_DIAGNOSTICS.csv`; `PHASE3C_V4_FINAL_DECISION.md` |

The original fitting scripts remain preserved in the recovery directory: `06_fit_phase3c_bortezomib_proteasome.R`, `07_fit_bortezomib_proteasome_v2.R`, `08_refit_bortezomib_proteasome_v3.R`, `09_fit_v4_candidates.R`, and `10_fit_v4_m1h_m2.R`.

## Appendix C. Method references

These references explain the Bayesian workflow terms used here. They support the general diagnostics discussion, not the project-specific results, which are supported by the saved artifacts listed above.

- [Stan Reference Manual](https://mc-stan.org/docs/reference-manual/): the underlying modeling and sampling framework used by `brms`/Stan workflows.
- Vehtari, Gelman, Simpson, Carpenter, and Bürkner, [Rank-normalization, folding, and localization: An improved R-hat for assessing convergence of MCMC](https://doi.org/10.1214/20-BA1221): R-hat and effective-sample-size diagnostics.
- Gabry et al., [Visualization in Bayesian workflow](https://doi.org/10.1111/rssa.12378): prior- and posterior-predictive checks as components of iterative model criticism.

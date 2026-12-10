# Stool antigen immunoassays for *Campylobacter* — diagnostic test accuracy meta-analysis

Analysis code and extracted data for a systematic review and bivariate meta-analysis of the
diagnostic accuracy of stool antigen immunoassays for *Campylobacter* spp., stratified by platform
(lateral flow immunoassay vs microplate enzyme immunoassay) and by reference standard (culture vs
PCR).

24 studies, 68 test × reference 2×2 estimates, 13 677 stool specimens.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23921980.svg)](https://doi.org/10.5281/zenodo.23921980)

Archived on Zenodo: **https://doi.org/10.5281/zenodo.23921980** (concept DOI — always resolves
to the latest version).

This repository holds what is needed to **reproduce the calculations**. The figures, the summary
tables and their interpretation are published with the article and are not duplicated here.

> **Status:** manuscript under preparation. This repository will be tagged at submission and the
> article citation added here.

## Contents

```
data/
  DATA_METAANALYSIS.xlsx   extraction workbook (sheet MetaDTA = one row per study × index test × reference)
  patch_datos.csv          documented correction layer applied on top of the workbook (see below)
R/
  01_prep_datos.R          builds the analysis datasets: eligibility, deduplication, comparison labels
  02_analisis_bivariado.R  Reitsma bivariate models, summary points, SROC, prediction regions
  03_extensiones.R         heterogeneity, QUADAS-2, meta-regression, subgroups, sensitivity, leave-one-out, Deeks
  03b_i2_zhou.R            Zhou & Dendukuri I² recomputed from the fitted bivariate model
  04_bayesiano_jags.R      Bayesian bivariate binomial-normal model (Chu & Cole) in JAGS
  05_subgrupos_marca.R     brand-level subgroups, brand-effect test, study characteristics table
  06_bayes_priors.R        prior sensitivity (three specifications)
  08_grade_dta.R           GRADE-DTA certainty: inputs, restricted analyses, absolute effects, ratings
run_all.sh                 runs the eight scripts in order
sessionInfo.txt            R, JAGS and package versions used for the published run
```

## Running it

Requires R ≥ 4.4 with `readxl`, `dplyr`, `stringr`, `tidyr`, `mada`, `metafor`, `mixmeta`,
`writexl` and `ellipse`, plus [JAGS](https://mcmc-jags.sourceforge.io/) ≥ 4.3 with `rjags` and
`coda` for the Bayesian step. Exact versions are in `sessionInfo.txt`.

```bash
bash run_all.sh
```

Every result table is written to `salidas/` (not tracked): pooled estimates, heterogeneity,
meta-regression, subgroups, sensitivity scenarios, leave-one-out, Deeks regression and the Bayesian
posteriors. `01_prep_datos.R` looks for the workbook in `data/`; override with the `CAMPY_DATA`
environment variable.

The scripts are commented in Spanish and so are the column names of the output tables; the figures
and tables as published are in English.

## Analysis decisions worth knowing before you read the code

**Search and its update.** The protocol search (PROSPERO CRD420251160098) closed in December 2025.
Because manuscript preparation ran long, the search was updated in **PubMed only** to October 2026;
the two eligible reports it identified are included and the update is shown as a separate branch of
the PRISMA flow diagram. The update was not replicated in the other four databases, which is a
limitation of the search process.

**Deduplication.** A study that evaluated several brands on the same platform against the same
reference standard contributes one entry to each pooled comparison, chosen by a fixed market-share
ranking declared in `01_prep_datos.R` — not by its results. The full non-deduplicated set is kept
and used for the brand-level analysis and as a sensitivity scenario.

**Four pooled comparisons.** Platform × reference standard: LFA vs culture (k = 11), microplate EIA
vs culture (k = 11), LFA vs PCR (k = 6), microplate EIA vs PCR (k = 4) — 32 estimates from 17
studies. Composite reference standards, filtration/enrichment culture, rapid membrane EIA and
chemiluminescent assays are described narratively and never pooled.

**Correction layer.** `patch_datos.csv` carries corrections and additions applied on top of the
extraction workbook, each with its reason in the `notes` field, rather than editing the workbook in
place. It covers a recalculated 2×2 table for one study whose original extraction did not match its
declared reference standard, two entries added from the same study, the two reports added by the
search update, and one study reconstructed from its abstract that is flagged
`solo_sensibilidad = 1` and therefore enters only the sensitivity analysis. One of the added
reports publishes a single 2×2 table for two kits of the same platform evaluated on the same
specimens; it is entered once, as a combined entry, not as two brands. `01_prep_datos.R` reads the
file from `data/` and stops if it is missing. Up to v1.0.0 the script looked for it in the
repository root and, not finding it there, carried on silently without the corrections, so
`run_all.sh` returned k = 10, 10, 5 and 4 instead of the published 11, 11, 6 and 4; this is fixed
in v1.1.0.

**Study labels.** Four surnames were mistranscribed in the extraction workbook and are corrected
in `norm_autor()` (`01_prep_datos.R`) when the study label is built, so that figures and tables
match the manuscript's reference list: Bao 2026 (entered as Lin), Regnath 2014 (as Regth),
Gómez-Camarasa 2014 and Dey 2012 (as Kanti Dey). In two rows the `author` field already carries the
publication year and the `year` column disagrees with it (Gómez-Camarasa, 2014 vs 2013; Giltner,
2013 vs 2012); the year in `author` is the published one, so the label keeps it instead of
appending `year`. The workbook itself is left unmodified.

**QUADAS-2 harmonisation.** The extraction workbook rated the same sampling design inconsistently
across studies. `01_prep_datos.R` applies a single rule: non-consecutive, non-random sampling
(`preselected = 1`) is rated **high risk** in the patient-selection domain, which QUADAS-2 is
explicit about. The rule and the entries it affects are documented in the script.

**Continuity correction.** `reitsma()` is used with its default `correction = 0.5` and
`correction.control = "all"`: when any cell of any study in a comparison is zero, 0.5 is added to
all four cells of **every** study in that comparison — not only to the zero. This is active in three
of the four comparisons.

**Heterogeneity.** The `i2` component of `summary.reitsma()` in mada 0.5.12 computes the
between-study term from the fixed-effect standard errors rather than from the between-study
covariance matrix, and uses TP+FP / TN+FN as group sizes rather than TP+FN / FP+TN. `03b_i2_zhou.R`
recomputes the Zhou & Dendukuri statistic from `Psi` and the diseased / non-diseased group sizes;
both versions are reported side by side.

**Multiplicity.** Meta-regression is univariable, one moderator per model, with Benjamini-Hochberg
control applied within each comparison. Moderators that induce the same partition of studies are
grouped and a single representative is reported; the grouping is in the `grupo_colineal` column and
the size of each correction family in `n_familia_BH`.

**Certainty of evidence (GRADE-DTA).** As declared in the PROSPERO record, `08_grade_dta.R` rates
sensitivity and specificity separately for each comparison, starting at high. Risk of bias uses the
QUADAS-2 ratings and three restricted refits (without high-risk entries, prospective design only,
low-risk reference standard only); indirectness uses the applicability ratings; inconsistency uses
the marginal Zhou & Dendukuri I² and the 95% prediction interval; imprecision follows GRADE
guidance 37 (partially contextualised) against decision thresholds of 0.80 for sensitivity and
0.90 for specificity, with 0.95 for specificity as an alternative; publication bias uses the Deeks
test where k ≥ 10. The rules are coded at the top of the script, and absolute effects are given per
1000 patients tested at prevalences of 2%, 5% and 10%.

## Citation

See `CITATION.cff`. Cite the concept DOI 10.5281/zenodo.23921980, which resolves to the latest
archived version. Each release also has a version DOI of its own, listed on the Zenodo record
(v1.0.0: 10.5281/zenodo.23921981).

## License

Code: MIT (`LICENSE`). Data: CC BY 4.0 — reuse freely with attribution to the authors and to the
primary studies, which remain the copyright of their respective publishers.

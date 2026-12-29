# Analysis pipeline (primary implementation)

Produces the tables, figures and estimates used in the manuscript from the de-identified
dataset `Data/deidentified/pacd_iv_analysis_dataset.csv` (see `DATA_DICTIONARY.md` there).
The step-by-step reproduction guide, including the map from manuscript tables to output
files, is in the `README.md` at the project root.

```bash
cd Code/pipeline
python3 -m pip install -r requirements.txt
python3 run_all.py
```

Runtime is about 30 s on a laptop (1000 bootstrap resamples, repeated 10-fold cross-validation).
All random processes use fixed seeds (`SEED = 2026`).

## Outputs (`output/`)

| File | Content |
|---|---|
| `table1_baseline.csv` | Baseline characteristics by PACD status, with standardised mean differences |
| `table2_logistic_models.csv` | Model 1 (biometry) and Model 2 (biometry + iris volume): ORs per SD and per unit |
| `table4_ordinal.csv` | Proportional-odds model for non-PACS < PACS < PAC/PACG |
| `table5_IV_by_AD_tertile.csv` | Exploratory: iris-volume OR within anterior-chamber-depth tertiles |
| `dca.csv` | Net benefit by threshold (apparent and cross-validated) |
| `vif.csv` | Variance inflation factors |
| `results.json` | Every estimate used in the text (discrimination, bootstrap validation, calibration, NRI/IDI, sensitivity analyses, PO test, non-linearity, interaction) |
| `results_summary.md` | Human-readable digest of `results.json` |
| `figures/` | `fig1_flow`, `fig2_roc`, `fig3_calibration`, `fig4_dca`, `fig5_interaction`, `figS1_bootstrap_delta_auc`, `figS2_AD_spline` as PDF (vector) and 600-dpi PNG |

## Methods implemented

* Logistic regression by maximum likelihood (statsmodels); continuous predictors standardised to z-scores. Convergence of every fit, including bootstrap and cross-validation refits, is recorded in `results.json` (`convergence`).
* Association of iris volume: Wald and likelihood-ratio tests.
* Discrimination: AUC with DeLong 95% CI per model; ΔAUC with (i) bootstrap percentile CI that refits both models in every resample, (ii) Harrell optimism correction, (iii) repeated stratified 10-fold cross-validation. The paired DeLong test is reported only as a secondary statistic because it is anti-conservative/ill-behaved for nested models fitted on the same data (Demler 2012).
* Calibration: bootstrap-validated calibration slope and intercept, Brier score, cross-validated calibration plots.
* Continuous NRI and IDI with bootstrap CIs (reported with the known caveats).
* Decision curve analysis on cross-validated predictions, thresholds 1–50%, clinically plausible range 5–40% highlighted.
* Pre-analysis data-quality exclusions are read from the `data_quality_exclusion` column of the dataset (see the data dictionary).
* Sensitivity analyses: exclusion of PAC/PACG (pre-specified); post hoc: addition of central corneal thickness and refraction, exclusion of eyes with axial length > 26 mm, alternative baselines (anterior chamber volume; AOD750, TISA750 or TIA750 added to the biometric model).
* Proportional-odds ordinal regression; the proportional-odds assumption is checked by the Brant test (Wald test built from the separate binary logits) and by an approximate likelihood-ratio test against a cumulative logit model with category-specific coefficients, fitted by maximum likelihood from the proportional-odds solution. `results.json` records both log-likelihoods, the largest gradient component at the optimum and the smallest fitted middle-category probability; a slightly negative value of the latter is the known boundary problem of the category-specific model and the reason the test is called approximate.
* Model-specification checks (post hoc): natural cubic splines for each continuous predictor; interactions of iris volume with every other covariate; iris volume × anterior chamber depth interaction with ACD modelled by a spline; stratified estimates by ACD tertile.

## Cross-check

`../matlab_IVPNi/main_analysis.m` (MATLAB R2025b, Statistics and Machine Learning Toolbox) is an independent implementation of Table 1, both logistic models, the DeLong test, bootstrap optimism correction, NRI/IDI, the sensitivity analysis excluding PAC/PACG and the ordinal regression; point estimates agree with this pipeline to the reported precision, while bootstrap limits and the ordinal standard errors differ slightly (see the root `README.md`). It does not cover cross-validation, calibration, decision curves, splines, interactions or the other sensitivity analyses.

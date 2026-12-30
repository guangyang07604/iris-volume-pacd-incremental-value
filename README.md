# Incremental value of iris volume for primary angle closure disease

Analysis code, reproducibility materials and manuscript source for:

> **Limited Incremental Value of Iris Volume for Discriminating Primary Angle Closure Disease Beyond Standard Ocular Biometry: A Community-Based Cross-Sectional Study**
> Mufeng Chen, Yi Wang, Mengyang Li, Fei Xiang, Zhi Li, Na Jiang, Rui Li, Sijian Wang, Zehua Wang, Zuxiang Li, Xi Cao, Ruiqi Pang, Zhu Zeng, Zhetong Wang, Liqin Song, Quansheng Ren, Shuning Li. Manuscript in preparation (Bioengineering, MDPI).

中文复现指南见 [README.zh-CN.md](README.zh-CN.md).

The study asks whether iris volume (IV) measured by swept-source anterior segment OCT (CASIA2) adds discriminative value for primary angle closure disease (PACD) once standard ocular biometry (anterior chamber depth, lens thickness, axial length), pupil diameter, age and sex are already in the model. In 784 community participants (219 with PACD), IV was associated with PACD after adjustment but improved the AUC only from 0.890 to 0.893, with no material change in calibration or net benefit.

## Repository contents

```text
README.md                 This file
README.zh-CN.md           Chinese reproduction guide
LICENSE                   MIT licence (code)
MANIFEST.sha256           SHA-256 checksums of the key files
Data/deidentified/
  DATA_DICTIONARY.md             Variable definitions and exclusion rules
  pacd_iv_analysis_dataset.csv   De-identified analysis dataset (804 rows x 23 columns) -- NOT in this repository, see "Data availability"
Code/
  pipeline/               Main analysis (Python)
    run_all.py                   Complete pipeline: tables, figures, results.json
    check_manuscript_numbers.py  Checks 91 numeric statements in main.tex against results.json
    requirements.txt             Pinned package versions
    output/                      Archived outputs of the pipeline (overwritten when re-run)
  matlab_IVPNi/           Independent MATLAB re-implementation of the principal analyses
    main_analysis.m
    functions/
    results/                     Archived MATLAB outputs
  deidentify/
    make_deidentified_dataset.py Builds the de-identified dataset from the raw file (raw file not distributed)
manuscript/
  main.tex, references.bib       Manuscript source (MDPI template)
  figures/                       Figures used by the manuscript
  supplementary/                 Supplementary material (generator script, .tex, .pdf) and STROBE / TRIPOD+AI checklists
  Definitions/                   MDPI template files
  build/main.pdf                 Compiled manuscript
```

## Data availability

The de-identified participant-level dataset (`Data/deidentified/pacd_iv_analysis_dataset.csv`) is **not** included in this repository. It will be deposited here upon approval by the ethics committee for data sharing; until then it is available from the corresponding author on reasonable request. All variables are documented in `Data/deidentified/DATA_DICTIONARY.md`. The raw file containing identifiable information is never distributed; the analysis does not need it.

Without the dataset, `run_all.py` and `main_analysis.m` stop with a file-not-found error. Everything else (archived outputs, the number check against the archived `results.json`, manuscript compilation) works without it.

## Requirements

| Component | Needed for | Tested with |
|---|---|---|
| Python 3.11 to 3.14 with the packages in `Code/pipeline/requirements.txt` | Main analysis (required) | Python 3.14.5; numpy 2.4.6, pandas 3.0.3, scipy 1.17.1, statsmodels 0.14.6, scikit-learn 1.8.0, patsy 1.0.2, matplotlib 3.10.9 |
| MATLAB with the Statistics and Machine Learning Toolbox | Cross-check (optional) | R2025b |
| A LaTeX distribution with `latexmk` | Rebuilding the PDFs (optional) | MacTeX |

All steps were run end to end on a fresh copy under macOS 15.6 (Apple Silicon). On Windows only the installability of the pinned packages under Python 3.11 to 3.14 was confirmed; the pipeline itself was not run there.

## Reproducing the main analysis

From the repository root, with the dataset in place:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r Code/pipeline/requirements.txt
cd Code/pipeline
python run_all.py
python check_manuscript_numbers.py
cd ../..
shasum -a 256 -c MANIFEST.sha256
```

On Windows use `py -m venv .venv`, `.venv\Scripts\activate` and `set PYTHONUTF8=1` before running the scripts (Command Prompt, not PowerShell); `shasum` is not available there.

What to expect:

1. `run_all.py` prints `[0] n=784, events=219` first and `DONE in <seconds> s` last (about 30 s) and overwrites `Code/pipeline/output/`.
2. `check_manuscript_numbers.py` prints `91/91 numeric statements in main.tex match results.json` and `undefined cross-references: none`. This is the primary criterion for a successful reproduction and is independent of the operating system. The script checks that each statement occurs somewhere in `main.tex`; it does not check position and does not cover every number.
3. `shasum -a 256 -c MANIFEST.sha256` reports `OK` for all 57 entries. This byte-level check is only expected to pass in the tested environment; on another system or with other package versions, figure and text files may differ in bytes without any change in results, so rely on step 2 in that case. `results_summary.md` and the MATLAB `console_log.txt` are excluded from the manifest because they record run times.

All random procedures use fixed seeds (`SEED = 2026` in Python, `rng(2026)` in MATLAB), so repeated runs give identical results.

## Where each result in the manuscript comes from

Paths are relative to `Code/pipeline/output/`; `results.json` holds every estimate, and the entries below name its keys.

| Manuscript | Output file or `results.json` key |
|---|---|
| Figure 1 (participant flow), Section 3.1 | `figures/fig1_flow`; `flow` |
| Table 1 | `table1_baseline.csv` |
| Table 2, Section 3.2 | `table2_logistic_models.csv`; `models`; `vif` |
| Sample size (Section 2.4) | `sample_size_riley` |
| Figure 2, Section 3.3 | `figures/fig2_roc`; `discrimination_apparent` |
| Table 3 | `discrimination_apparent`, `internal_validation`, `cross_validation`, `dca` |
| Figure 3, Section 3.4 | `figures/fig3_calibration`; `internal_validation.calibration` |
| Section 3.5 (NRI, IDI) | `internal_validation.NRI`, `internal_validation.IDI` |
| Figure 4, Section 3.6 | `figures/fig4_dca`; `dca.csv`; `dca` |
| Table 4, Section 3.7 | `sensitivity`; `AUC_AOD750_alone` |
| Table 5, Section 3.8 | `table4_ordinal.csv`; `ordinal` |
| Table 6, Section 3.9 | `specification`; `nonlinearity_LRT` |
| Figure 5 and the tertile analysis in Section 3.9 | `figures/fig5_interaction`; `table5_IV_by_AD_tertile.csv` |
| Figure S1 | `figures/figS1_bootstrap_delta_auc`; `boot_delta_auc.npy` |
| Figure S2 | `figures/figS2_AD_spline` |
| Table S1 | `standardisation` |
| Table S2 | `ordinal.separate_logits` |
| Table S3 | `models.model1`, `models.model2` |

Two notes. The table numbers in the output file names are historical: `table4_ordinal.csv` is Table 5 of the manuscript and `table5_IV_by_AD_tertile.csv` belongs to Section 3.9 and Figure 5b. A few numbers are not stored in `results.json` (for example the 95% CI of the IV odds ratio in the interaction model of Section 3.9, 1.26 to 2.32, which is computed from the fitted model); `results_summary.md` is a prose summary of the main results.

## Rebuilding the manuscript

```bash
cd manuscript/supplementary
python make_supplementary.py
latexmk -pdf -outdir=build supplementary.tex
cp build/supplementary.pdf .
cd ..
latexmk -pdf -outdir=build main.tex
```

This produces `manuscript/build/main.pdf` (18 pages) and `manuscript/supplementary/supplementary.pdf`. A reading copy without line numbers: `latexmk -pdf -outdir=build -jobname=main_reading_copy -usepretex='\def\readingcopy{}' main.tex`. The manuscript uses the figures in `manuscript/figures/`, which `run_all.py` does not update automatically; they are currently identical to `Code/pipeline/output/figures/`.

## MATLAB cross-check

Open `Code/matlab_IVPNi/main_analysis.m` in MATLAB and run it, or from the repository root:

```bash
matlab -batch "cd('Code/matlab_IVPNi'); main_analysis"
```

Outputs are written to `Code/matlab_IVPNi/results/`; `console_log.txt` is appended on every run. The script starts with `clear`.

**Re-implemented in MATLAB:** sample selection; Table 1 means, SDs and p-values (not the SMDs); coefficients of Models 1 and 2; AUCs; the paired DeLong test; the bootstrap for the AUC difference; NRI and IDI; the AUC comparison after excluding PAC and PACG; and the ordinal regression.

| Quantity | Agreement with Python |
|---|---|
| Sample, Table 1, logistic coefficients and SEs, AUCs, DeLong test, NRI and IDI point estimates | Identical to within 1e-10 |
| Bootstrap CI for the AUC difference, optimism correction | Different random streams; identical to 4 decimal places |
| Bootstrap CIs for NRI and IDI | Different random streams; small differences (NRI CI 0.030 to 0.481 versus 0.033 to 0.465), within Monte Carlo error |
| Ordinal regression odds ratios | Identical to 2 decimal places |
| Ordinal regression p-values and CIs | Small differences (p for IV 0.067 versus 0.069): MATLAB uses the expected information matrix for the SEs, Python the observed one; conclusions unchanged |

The manuscript reports the Python results.

**Not re-implemented:** cross-validation, calibration, Brier scores, decision curves, VIFs, likelihood-ratio tests and AIC, the sample-size calculation, the other sensitivity analyses, the proportional-odds tests, splines, interactions, the tertile analysis, and the figures.

**Limits of independence:** the model fitting is genuinely independent (`fitglm` and `mnrfit` versus statsmodels). The DeLong, bootstrap and NRI/IDI routines were translated from the same algorithms, so an error shared at the algorithmic level would not be detected by this comparison.

## Regenerating the de-identified dataset

Only for holders of the raw file. Place `keep_eye.csv` in `Data/`, run `python Code/deidentify/make_deidentified_dataset.py` from the repository root, and confirm that `shasum -a 256 -c MANIFEST.sha256` reports `OK` for `Data/deidentified/pacd_iv_analysis_dataset.csv`. The script reports 804 rows, 23 columns and 8 data-quality exclusions (ambiguous diagnosis 3, contradictory pseudophakia coding 3, implausible lens thickness 1, IOP recorded as 0 mmHg 1); it removes names, identification numbers, fellow-eye measurements and free-text diagnoses, adds the exclusion reason and shuffles the rows. Remove the raw file afterwards.

## Analysis summary

804 participants with one study eye each; 8 excluded for data-quality reasons and 12 for missing values; 784 analysed (565 open angle, 198 PACS, 14 PAC, 7 PACG). Binary logistic regression (maximum likelihood) comparing a baseline model (sex, age, ACD, LT, AL, PD) with the same model plus IV: likelihood-ratio test, AUC with DeLong CIs, bootstrap CI for the AUC difference with both models refitted in each resample, Harrell optimism correction, repeated stratified cross-validation, calibration slope and intercept, Brier score, continuous NRI and IDI, decision curve analysis, Riley sample-size criteria, VIFs, sensitivity analyses, a proportional-odds model for three-level severity with Brant and approximate likelihood-ratio tests of the proportional-odds assumption, natural cubic splines and interaction terms. See `Code/pipeline/README.md` for implementation details.

## Licence and citation

The code in this repository is released under the MIT Licence (see `LICENSE`). The manuscript text and figures are copyright of the authors; the published article will carry the journal's licence. Releases are archived at Zenodo; the concept DOI https://doi.org/10.5281/zenodo.25762289 always resolves to the latest version (v1.0.0: https://doi.org/10.5281/zenodo.25762290). A citation to the published article will be added here upon publication.

# Iris volume and primary angle closure disease: project archive

Manuscript: *Limited Incremental Value of Iris Volume for Discriminating Primary Angle Closure Disease Beyond Standard Ocular Biometry: A Community-Based Cross-Sectional Study* (target journal: Bioengineering, MDPI).

## Layout

| Path | Content | Status | May be shared? |
|---|---|---|---|
| `Data/keep_eye.csv`, `Data/keep_eye.xlsx` | Raw one-eye-per-participant dataset (identical content in two formats; 804 rows, 87 columns) | Source of truth | **No. Contains national ID numbers and names.** Keep private, never upload |
| `Data/deidentified/pacd_iv_analysis_dataset.csv` | De-identified analysis dataset (804 rows, 23 columns; shuffled row order; no identifiers, dates or fellow-eye data; `data_quality_exclusion` column) | Current | Yes, once ethics approval for data sharing is granted |
| `Data/deidentified/DATA_DICTIONARY.md` | Variable definitions and exclusion rules | Current (device details marked TBC) | Yes |
| `Code/deidentify/make_deidentified_dataset.py` | Builds the de-identified dataset from the raw file (deterministic; reproduces the stored file byte for byte) | Current | Yes (the script only; it needs the private raw file to run) |
| `Code/pipeline/` | Primary analysis: `run_all.py`, `requirements.txt`, `README.md`, `output/` (tables, `results.json`, figures) | Current, deterministic | Yes |
| `Code/matlab_IVPNi/` | Independent MATLAB cross-check reading the de-identified dataset; `results/` from the final sample | Current | Yes |
| `Code/python_replication/` | Step scripts and results from the first draft (n = 791, raw file paths) | **Legacy, not used** | No (superseded) |
| `manuscript/` | `main.tex`, `references.bib`, `figures/` (Figures 1-5, S1-S2), `supplementary/` (generator script, tex, pdf), `build/main.pdf`; `archive/` holds earlier versions | Current | Submission files |
| `mdpi_bioengineering_submission/` | Copy of the first draft | **Stale, do not submit** | No |
| `Review/` | Review reports, progress log, checklist for the clinical co-authors | Working documents | Internal |
| `Log/` | Planning notes, source thesis, earlier code archive | Background | Internal (thesis is unpublished) |
| `Ref/` | Two unrelated background papers | Background | No (third-party copyright) |
| `评审意见.pdf` | External pre-submission review of the first draft | Background | Internal |

## Reproducing the results

```bash
cd Code/pipeline
python3 -m pip install -r requirements.txt
python3 run_all.py          # about 20 s; writes output/ and figures
cd ../../manuscript/supplementary
python3 make_supplementary.py && latexmk -pdf -outdir=build supplementary.tex && cp build/supplementary.pdf .
cd ..
latexmk -pdf -outdir=build main.tex
# reading copy without line numbers:
latexmk -pdf -outdir=build -jobname=main_reading_copy -usepretex='\def\readingcopy{}' main.tex
```

The MATLAB cross-check is run with `main_analysis` from `Code/matlab_IVPNi/` (Statistics and Machine Learning Toolbox).

## Analysis sample

804 participants (one eye each) → 8 excluded for data quality → 12 excluded for missing predictors → 784 analysed (565 open angle, 198 PACS, 14 PAC, 7 PACG).

## Not yet done

* Nothing has been pushed or deposited externally yet. The local git repository tracks the reproducible compendium only (code, manuscript sources, figures, data dictionary); see `.gitignore`. Patient-level data (raw and de-identified), internal review documents, background material and earlier drafts are deliberately left untracked. Add the de-identified dataset only after ethics approval for data sharing.
* Clinical metadata placeholders in the manuscript (see `Review/给王大夫的确认清单.md`).
* STROBE and TRIPOD+AI checklists; cover letter; public deposit of code and de-identified data (DOI).

Integrity checksums (SHA-256 fingerprints) of the key data, code and manuscript source files are in `MANIFEST.sha256`; run `shasum -a 256 -c MANIFEST.sha256` to check that none of them has changed. Compiled PDFs are not listed because their bytes change with every rebuild.

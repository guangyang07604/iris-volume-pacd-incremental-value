#!/usr/bin/env python3
"""
Consistency check: 91 numeric statements from the analysis are rebuilt from
output/results.json with the manuscript's formatting and searched for anywhere in
manuscript/main.tex. Run after run_all.py and after any edit of the text. It does not
check where a string occurs and does not cover every number, so a pass is not a full
audit of the manuscript.

    python3 check_manuscript_numbers.py        (exit code 1 if anything is missing)
"""
import json, math, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "output", "results.json")))
tex = open(os.path.join(HERE, "..", "..", "manuscript", "main.tex"), encoding="utf-8").read()
T = re.sub(r"\s+", " ", tex)
fl, da, iv, cv = R["flow"], R["discrimination_apparent"], R["internal_validation"], R["cross_validation"]
dca, S, sp, cal = R["dca"]["cross_validated"], R["sensitivity"], R["specification"], R["internal_validation"]["calibration"]
O = {r["term"]: r for r in R["ordinal"]["table"]}
M1 = {r["term"]: r for r in R["models"]["model1"]}; M2 = {r["term"]: r for r in R["models"]["model2"]}; MU = {r["term"]: r for r in R["models"]["model2_per_unit"]}
SM = {m["name"].split()[0]: m for m in sp["models"]}; st = {s["tertile"]: s for s in sp["stratified_by_AD_tertile"]}; t1 = {r["variable"]: r for r in R["table1"]}
def orci(r, d=2): return f"{r['OR']:.{d}f} ({r['OR_low']:.{d}f}--{r['OR_high']:.{d}f})"
def dfmt(x): return f"{x:.4f}" if x >= 0 else f"$-{abs(x):.4f}$"
def srow(k, pd=3):
    v = S[k]; return f"{v['n']} ({v['events']}) & {v['AUC1']:.3f} & {v['AUC2']:.3f} & {dfmt(v['delta'])} & {v['IV_OR']:.2f} ({v['IV_OR_ci'][0]:.2f}--{v['IV_OR_ci'][1]:.2f}), {v['IV_p']:.{pd}f}"
def pm(x): return x.replace("±", "$\\pm$")
checks = [
 f"{fl['analysed']} adults", f"{fl['nonPACS']} open-angle, {fl['PACS']} primary angle closure suspect, {fl['PAC_PACG']} primary angle closure or glaucoma",
 f"Of {fl['subjects_loaded']} participants with one study eye each, {fl['excluded_quality']} were excluded", f"and {fl['excluded_missing']} for missing", f"{fl['study_eye_OD']} right eyes, {fl['study_eye_OS']} left eyes",
 f"giving {fl['events']} participants ({100*fl['prevalence']:.1f}\\%)", f"The ratio of PACD to open-angle eyes ({fl['events']}:{fl['nonPACS']})", f"{fl['PACS']} had PACS, {fl['PAC']} PAC and {fl['PACG']} PACG",
 f"aged {fl['age_range'][0]:.0f}--{fl['age_range'][1]:.0f} years (median {fl['age_median']:.0f} years; {fl['age_ge50_pct']:.1f}\\%", f"({int(fl['EPV_model2'])} events per parameter)",
 f"minimum of {math.ceil(R['sample_size_riley']['n_min'])} participants", f"proportion with PACD ({100*fl['prevalence']:.1f}\\%)",
 orci(M1['Sex']) + f", {M1['Sex']['p']:.2f}", orci(M1['Age_z']) + f", {M1['Age_z']['p']:.2f}", orci(M1['AD_z']), orci(M1['LT_z']) + f", {M1['LT_z']['p']:.3f}", orci(M1['AL_z']) + f", {M1['AL_z']['p']:.3f}", orci(M1['PD_z']) + f", {M1['PD_z']['p']:.3f}",
 orci(M2['Sex']) + f", {M2['Sex']['p']:.2f}", orci(M2['Age_z']) + f", {M2['Age_z']['p']:.2f}", orci(M2['AD_z']), orci(M2['LT_z']) + f", {M2['LT_z']['p']:.3f}", orci(M2['AL_z']) + f", {M2['AL_z']['p']:.3f}", orci(M2['PD_z']) + f", {M2['PD_z']['p']:.3f}", orci(M2['IV_z']) + f", {M2['IV_z']['p']:.3f}",
 f"{MU['IV']['OR']:.2f} per mm$^{{3}}$ (95\\% CI {MU['IV']['OR_low']:.2f}--{MU['IV']['OR_high']:.2f})", f"{MU['AD']['OR']:.4f} per mm (95\\% CI {MU['AD']['OR_low']:.4f}--{MU['AD']['OR_high']:.4f})",
 f"$\\chi^{{2}} = {R['models']['LRT_IV']['chi2']:.2f}$, $p = {R['models']['LRT_IV']['p']:.3f}$", f"from {R['models']['AIC']['M1']:.1f} to {R['models']['AIC']['M2']:.1f}",
 f"{da['AUC1']:.3f} (95\\% CI {da['AUC1_ci'][0]:.3f}--{da['AUC1_ci'][1]:.3f})", f"{da['AUC2']:.3f} ({da['AUC2_ci'][0]:.3f}--{da['AUC2_ci'][1]:.3f})", f"apparent $\\Delta$AUC of {da['delta']:.4f}",
 f"${iv['delta_boot_ci'][0]:.4f}$ to {iv['delta_boot_ci'][1]:.4f}",
 f"optimism-corrected AUCs were {iv['AUC1_corrected']:.3f} and {iv['AUC2_corrected']:.3f} (corrected $\\Delta$AUC {iv['delta_corrected']:.4f})",
 f"cross-validated AUCs were {cv['AUC1']:.3f} and {cv['AUC2']:.3f} ($\\Delta$AUC {cv['delta']:.4f}, SD across repetitions {cv['delta_sd_across_repeats']:.4f})",
 f"$z = {da['delong_z']:.2f}$, $p = {da['delong_p']:.2f}$", f"${da['delta_delong_ci'][0]:.4f}$ to {da['delta_delong_ci'][1]:.4f}",
 f"IV alone had an AUC of {da['AUC_IV_alone']:.3f} and ACD alone {da['AUC_AD_alone']:.3f}", f"ACD alone achieved an AUC of {da['AUC_AD_alone']:.3f}",
 f"{cal['M1']['slope_validated']:.2f} (2.5th--97.5th percentiles {cal['M1']['slope_ci'][0]:.2f}--{cal['M1']['slope_ci'][1]:.2f})", f"{cal['M2']['slope_validated']:.2f} ({cal['M2']['slope_ci'][0]:.2f}--{cal['M2']['slope_ci'][1]:.2f})",
 f"& {cal['M1']['intercept_validated']:.2f} (${cal['M1']['intercept_ci'][0]:.2f}$ to {cal['M1']['intercept_ci'][1]:.2f}) & {cal['M2']['intercept_validated']:.2f} (${cal['M2']['intercept_ci'][0]:.2f}$ to {cal['M2']['intercept_ci'][1]:.2f})",
 f"({cal['M1']['brier_corrected']:.3f} and {cal['M2']['brier_corrected']:.3f})", f"({cal['brier_null']:.3f})",
 f"{iv['NRI']['point']:.3f} (95\\% CI {iv['NRI']['ci'][0]:.3f}--{iv['NRI']['ci'][1]:.3f})", f"non-event component {iv['NRI']['nonevents']:.3f}", f"event component {iv['NRI']['events']:.3f}",
 f"{iv['IDI']['point']:.4f} (95\\% CI $-0.0000$ to {iv['IDI']['ci'][1]:.4f})",
 f"was {dca['mean_gain_5_40']:.4f} and the maximum {dca['max_gain_5_40']:.4f}", f"{dca['max_gain']:.4f} at a threshold of {100*dca['at_threshold']:.0f}\\%", f"(minimum ${dca['min_gain']:.4f}$)",
 srow('exclude_PAC_PACG'), srow('exclude_high_myopia_AL_gt_26'), srow('add_CCT_SE'), srow('baseline_ACV_instead_of_AD_LT', 2), srow('baseline_plus_AOD750', 2), srow('baseline_plus_TISA750', 2), srow('baseline_plus_TIA750', 3),
 f"AUC of {R['AUC_AOD750_alone']:.3f}",
 f"Iris volume & {O['IV_z']['OR']:.2f} & {O['IV_z']['OR_low']:.2f}--{O['IV_z']['OR_high']:.2f} & {O['IV_z']['p']:.3f}", f"Lens thickness & {O['LT_z']['OR']:.2f} & {O['LT_z']['OR_low']:.2f}--{O['LT_z']['OR_high']:.2f} & {O['LT_z']['p']:.3f}",
 f"Axial length & {O['AL_z']['OR']:.2f} & {O['AL_z']['OR_low']:.2f}--{O['AL_z']['OR_high']:.2f} & {O['AL_z']['p']:.3f}", f"Pupil diameter & {O['PD_z']['OR']:.2f} & {O['PD_z']['OR_low']:.2f}--{O['PD_z']['OR_high']:.2f} & {O['PD_z']['p']:.3f}",
 f"Age & {O['Age_z']['OR']:.2f} & {O['Age_z']['OR_low']:.2f}--{O['Age_z']['OR_high']:.2f} & {O['Age_z']['p']:.2f}", f"{O['Sex']['OR']:.2f} & {O['Sex']['OR_low']:.2f}--{O['Sex']['OR_high']:.2f} & {O['Sex']['p']:.2f}",
 f"$\\chi^{{2}} = {R['ordinal']['PO_test_brant']['chi2']:.1f}$, 7 df, $p = {R['ordinal']['PO_test_brant']['p']:.3f}$", f"$\\chi^{{2}} = {R['ordinal']['PO_test_LRT']['chi2']:.1f}$, 7 df, $p = {R['ordinal']['PO_test_LRT']['p']:.3f}$",
 f"ACD ($p = {R['ordinal']['PO_test_brant']['per_variable']['AD_z']['p']:.3f}$) and age ($p = {R['ordinal']['PO_test_brant']['per_variable']['Age_z']['p']:.3f}$) rather than to IV ($p = {R['ordinal']['PO_test_brant']['per_variable']['IV_z']['p']:.2f}$)",
 f"$\\chi^{{2}} = {R['nonlinearity_LRT']['AD']['chi2']:.1f}$, 2 df",
 f"& 6 & {SM['M1']['AIC']:.1f} & {SM['M1']['AUC']:.3f} & {sp['cv_auc']['M1']:.3f}", f"& 7 & {SM['M2']['AIC']:.1f} & {SM['M2']['AUC']:.3f} & {sp['cv_auc']['M2']:.3f}", f"& 8 & {SM['M3']['AIC']:.1f} & {SM['M3']['AUC']:.3f} & {sp['cv_auc']['M3']:.3f}",
 f"& 8 & {SM['B0']['AIC']:.1f} & {SM['B0']['AUC']:.3f} & {sp['cv_auc']['B0']:.3f}", f"& 9 & {SM['B1']['AIC']:.1f} & {SM['B1']['AUC']:.3f} & {sp['cv_auc']['B1']:.3f}", f"& 10 & {SM['B2']['AIC']:.1f} & {SM['B2']['AUC']:.3f} & {sp['cv_auc']['B2']:.3f}",
 f"by {sp['delong']['B0_vs_B2']['delta']:.4f} apparent AUC (bootstrap 95\\% CI {sp['B2_vs_B0_delta_boot_ci'][0]:.4f}--{sp['B2_vs_B0_delta_boot_ci'][1]:.4f}; DeLong $p = {sp['delong']['B0_vs_B2']['p']:.3f}$)",
 f"and by {sp['cv_auc']['B2'] - sp['cv_auc']['B0']:.4f} in cross-validation ({sp['cv_auc']['B2']:.3f} versus {sp['cv_auc']['B0']:.3f})",
 f"{st['shallow']['events']} of {st['shallow']['n']} with PACD; OR {st['shallow']['IV_OR']:.2f}, 95\\% CI {st['shallow']['OR_low']:.2f}--{st['shallow']['OR_high']:.2f}",
 f"{st['middle']['events']} of {st['middle']['n']}; OR {st['middle']['IV_OR']:.2f}, 95\\% CI {st['middle']['OR_low']:.2f}--{st['middle']['OR_high']:.2f}",
 f"only {st['deep']['events']} of {st['deep']['n']} participants had PACD (OR {st['deep']['IV_OR']:.2f}, 95\\% CI {st['deep']['OR_low']:.2f}--{st['deep']['OR_high']:.2f}",
 f"LRT $p = {sp['LRT']['M2_vs_M3']['p']:.3f}$", f"including pupil diameter, $p = {sp['IV_interactions_linear_LRT']['PD_z']['LRT_p']:.2f}$",
 f"all others $p \\geq {math.floor(100 * min(v['LRT_p'] for k, v in sp['IV_interactions_linear_LRT'].items() if k != 'AD_z')) / 100:.2f}$",
 f"(apparent $\\Delta$AUC {sp['delong']['B0_vs_B1']['delta']:.4f}; cross-validated {sp['cv_auc']['B1'] - sp['cv_auc']['B0']:.4f};",
 f"Age (years) & {pm(t1['Age (years)']['nonPACS'])} & {pm(t1['Age (years)']['PACD'])}", f"{pm(t1['Iris volume (mm3)']['nonPACS'])} & {pm(t1['Iris volume (mm3)']['PACD'])}",
 f"{pm(t1['Anterior chamber depth (mm)']['nonPACS'])} & {pm(t1['Anterior chamber depth (mm)']['PACD'])}", f"{pm(t1['Lens thickness (mm)']['nonPACS'])} & {pm(t1['Lens thickness (mm)']['PACD'])}",
 f"{pm(t1['Axial length (mm)']['nonPACS'])} & {pm(t1['Axial length (mm)']['PACD'])}", f"{pm(t1['Pupil diameter (mm)']['nonPACS'])} & {pm(t1['Pupil diameter (mm)']['PACD'])}", f"{t1['Male sex, n (%)']['nonPACS']} & {t1['Male sex, n (%)']['PACD']}",
]
missing = [c for c in checks if re.sub(r"\s+", " ", c) not in T]
print(f"{len(checks) - len(missing)}/{len(checks)} numeric statements in main.tex match results.json")
for m in missing: print("  NOT FOUND:", m)
labels, refs = set(re.findall(r"\\label\{([^}]+)\}", tex)), set(re.findall(r"\\ref\{([^}]+)\}", tex))
print("undefined cross-references:", sorted(refs - labels) or "none")
sys.exit(1 if missing or (refs - labels) else 0)

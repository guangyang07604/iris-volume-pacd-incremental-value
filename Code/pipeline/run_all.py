#!/usr/bin/env python3
"""
Unified, reproducible analysis pipeline for:
  "Limited incremental value of iris volume for discriminating primary angle
   closure disease beyond standard ocular biometry" (Bioengineering, MDPI).

Input : ../../Data/deidentified/pacd_iv_analysis_dataset.csv  (one row per participant)
Output: ./output/*.csv, ./output/results.json, ./output/results_summary.md, ./output/figures/*
Run   : python3 run_all.py            (from Code/pipeline)
Requirements: see requirements.txt (exact versions; Python 3.11 to 3.14)
"""
import os, json, warnings, sys, time
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.miscmodels.ordinal_model import OrderedModel
from sklearn.model_selection import RepeatedStratifiedKFold
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "Data", "deidentified", "pacd_iv_analysis_dataset.csv")
OUT = os.path.join(HERE, "output"); FIG = os.path.join(OUT, "figures")
os.makedirs(FIG, exist_ok=True)
SEED = 2026; B_MAIN = 1000; B_SPLINE = 500; CV_REPEATS = 20
rng = np.random.default_rng(SEED)
R = {}  # results dictionary -> results.json

def log(*a):
    print(*a); sys.stdout.flush()

# ------------------------------------------------------------------ 0. data
raw0 = pd.read_csv(DATA)
n_subjects = len(raw0)
raw0["data_quality_exclusion"] = raw0["data_quality_exclusion"].fillna("")
qflag = raw0["data_quality_exclusion"] != ""
quality_reasons = {}
for r in raw0.loc[qflag, "data_quality_exclusion"]:
    for k in r.split(";"):
        quality_reasons[k] = quality_reasons.get(k, 0) + 1
raw = raw0.loc[~qflag].copy().reset_index(drop=True)
core = ["IV_mm3", "AD_mm", "LT_mm", "AL_mm", "PD_mm", "age_years", "sex", "group3"]
miss = raw[core].isna().any(axis=1)
D = raw.loc[~miss].copy().reset_index(drop=True)
D["Sex"] = (D["sex"] == "male").astype(float)          # male = 1, female = 0
D["PACD"] = (D["group3"] >= 2).astype(float)
ren = {"IV_mm3": "IV", "AD_mm": "AD", "LT_mm": "LT", "AL_mm": "AL", "PD_mm": "PD", "age_years": "Age"}
D = D.rename(columns=ren)
CONT = ["IV", "AD", "LT", "AL", "PD", "Age"]
STD = {v: (D[v].mean(), D[v].std(ddof=1)) for v in CONT}
for v in CONT:
    D[v + "_z"] = (D[v] - STD[v][0]) / STD[v][1]
y = D["PACD"].values
R["flow"] = dict(subjects_loaded=int(n_subjects), excluded_quality=int(qflag.sum()), quality_reasons=quality_reasons,
                 after_quality=int(len(raw)), excluded_missing=int(miss.sum()),
                 excluded_missing_by_group={int(k): int(v) for k, v in raw.loc[miss, "group3"].value_counts().items()},
                 analysed=int(len(D)), nonPACS=int((D.group3 == 1).sum()), PACS=int((D.group3 == 2).sum()),
                 PAC_PACG=int((D.group3 == 3).sum()), PAC=int((D.diagnosis4 == 3).sum()), PACG=int((D.diagnosis4 == 4).sum()),
                 study_eye_OD=int((D.eye == "OD").sum()), study_eye_OS=int((D.eye == "OS").sum()),
                 events=int(y.sum()), prevalence=float(y.mean()), EPV_model2=float(y.sum() / 7),
                 age_range=(float(D.Age.min()), float(D.Age.max())), age_ge50_pct=float(100 * (D.Age >= 50).mean()), age_median=float(D.Age.median()),
                 AL_range=(float(D.AL.min()), float(D.AL.max())), AL_gt26_n=int((D.AL > 26).sum()),
                 study_eye_OD_all=int((raw.eye == "OD").sum()), study_eye_OS_all=int((raw.eye == "OS").sum()))
R["standardisation"] = {v: dict(mean=float(m), sd=float(s)) for v, (m, s) in STD.items()}
log(f"[0] n={len(D)}, events={int(y.sum())}")

# ------------------------------------------------------------------ helpers
NONCONVERGED = []          # formulas of any maximum-likelihood fit that did not converge
BOOT_NONCONV = [0]         # number of non-converged refits inside the main bootstrap
def fit(formula, data):
    r = smf.logit(formula, data).fit(disp=0, maxiter=500)
    if not r.mle_retvals.get("converged", True):
        NONCONVERGED.append(formula)
    return r

def auc_components(yv, s):
    pos, neg = s[yv == 1], s[yv == 0]
    d = pos[:, None] - neg[None, :]
    psi = (d > 0).astype(float) + 0.5 * (d == 0)
    return psi.mean(), psi.mean(axis=1), psi.mean(axis=0)

def auc(yv, s):
    return auc_components(yv, s)[0]

def delong_single(yv, s):
    a, v10, v01 = auc_components(yv, s)
    se = np.sqrt(v10.var(ddof=1) / len(v10) + v01.var(ddof=1) / len(v01))
    return a, se, (a - 1.96 * se, a + 1.96 * se)

def delong_paired(yv, s1, s2):
    a1, v10_1, v01_1 = auc_components(yv, s1); a2, v10_2, v01_2 = auc_components(yv, s2)
    S10 = np.cov(np.vstack([v10_1, v10_2])); S01 = np.cov(np.vstack([v01_1, v01_2]))
    S = S10 / len(v10_1) + S01 / len(v01_1)
    d = a2 - a1; se = np.sqrt(max(S[0, 0] + S[1, 1] - 2 * S[0, 1], 1e-16)); z = d / se
    return dict(auc1=a1, auc2=a2, delta=d, se=se, z=z, p=2 * stats.norm.sf(abs(z)), ci=(d - 1.96 * se, d + 1.96 * se))

def lp_of(p):
    p = np.clip(p, 1e-9, 1 - 1e-9); return np.log(p / (1 - p))

def calib_slope(yv, p):
    lp = lp_of(p); return sm.Logit(yv, sm.add_constant(lp)).fit(disp=0).params[1]

def calib_intercept(yv, p):
    lp = lp_of(p); return sm.Logit(yv, np.ones((len(yv), 1)), offset=lp).fit(disp=0).params[0]

def brier(yv, p):
    return float(np.mean((yv - p) ** 2))

def nri_idi(yv, p_old, p_new):
    e = yv == 1; d = p_new - p_old
    up_e, dn_e = np.mean(d[e] > 0), np.mean(d[e] < 0); up_n, dn_n = np.mean(d[~e] > 0), np.mean(d[~e] < 0)
    return dict(nri=(up_e - dn_e) + (dn_n - up_n), nri_events=up_e - dn_e, nri_nonevents=dn_n - up_n,
                idi=np.mean(d[e]) - np.mean(d[~e]))

def net_benefit(yv, p, pt):
    pred = p >= pt; n = len(yv)
    return (np.sum(pred & (yv == 1)) - np.sum(pred & (yv == 0)) * pt / (1 - pt)) / n

def or_table(res, label):
    ci = res.conf_int()
    return pd.DataFrame({"model": label, "term": res.params.index, "beta": res.params.values, "se": res.bse.values,
                         "OR": np.exp(res.params.values), "OR_low": np.exp(ci[0].values), "OR_high": np.exp(ci[1].values),
                         "p": res.pvalues.values})

def cv_pooled_predictions(formula, data, repeats=CV_REPEATS, seed=SEED):
    """Return array (repeats, n) of out-of-fold predictions from repeated 10-fold CV."""
    yv = data["PACD"].values; P = np.zeros((repeats, len(data)))
    rskf = RepeatedStratifiedKFold(n_splits=10, n_repeats=repeats, random_state=seed)
    for i, (tr, te) in enumerate(rskf.split(data, yv)):
        r = i // 10
        m = fit(formula, data.iloc[tr]); P[r, te] = m.predict(data.iloc[te]).values
    return P

# ------------------------------------------------------------------ 1. Table 1
rows = []
g0, g1 = D.PACD == 0, D.PACD == 1
for v, lab in [("Age", "Age (years)"), ("IV", "Iris volume (mm3)"), ("AD", "Anterior chamber depth (mm)"),
               ("LT", "Lens thickness (mm)"), ("AL", "Axial length (mm)"), ("PD", "Pupil diameter (mm)")]:
    a, b = D.loc[g1, v], D.loc[g0, v]
    t, p = stats.ttest_ind(b, a, equal_var=False)
    smd = (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)
    rows.append(dict(variable=lab, nonPACS=f"{b.mean():.2f} ± {b.std(ddof=1):.2f}", PACD=f"{a.mean():.2f} ± {a.std(ddof=1):.2f}",
                     SMD=round(smd, 2), p=p))
m0, m1 = int(D.loc[g0, "Sex"].sum()), int(D.loc[g1, "Sex"].sum())
chi2, p_sex, _, _ = stats.chi2_contingency([[m0, int(g0.sum()) - m0], [m1, int(g1.sum()) - m1]], correction=False)
rows.append(dict(variable="Male sex, n (%)", nonPACS=f"{m0} ({100 * m0 / g0.sum():.1f})", PACD=f"{m1} ({100 * m1 / g1.sum():.1f})",
                 SMD=np.nan, p=p_sex))
tab1 = pd.DataFrame(rows); tab1.to_csv(os.path.join(OUT, "table1_baseline.csv"), index=False)
R["table1"] = tab1.to_dict(orient="records")
log("[1] Table 1 done")

# ------------------------------------------------------------------ 2. main models
F1 = "PACD ~ Sex + AD_z + LT_z + AL_z + PD_z + Age_z"
F2 = F1 + " + IV_z"
M1, M2 = fit(F1, D), fit(F2, D)
p1, p2 = M1.predict(D).values, M2.predict(D).values
lrt = 2 * (M2.llf - M1.llf)
Mu = fit("PACD ~ Sex + AD + LT + AL + PD + Age + IV", D)  # per-unit ORs
tab2 = pd.concat([or_table(M1, "Model 1"), or_table(M2, "Model 2"), or_table(Mu, "Model 2 (per unit)")])
tab2.to_csv(os.path.join(OUT, "table2_logistic_models.csv"), index=False)
R["models"] = dict(model1=or_table(M1, "M1").to_dict(orient="records"), model2=or_table(M2, "M2").to_dict(orient="records"),
                   model2_per_unit=or_table(Mu, "M2u").to_dict(orient="records"),
                   LRT_IV=dict(chi2=float(lrt), df=1, p=float(stats.chi2.sf(lrt, 1))),
                   AIC=dict(M1=float(M1.aic), M2=float(M2.aic)), BIC=dict(M1=float(M1.bic), M2=float(M2.bic)),
                   nagelkerke_R2=dict(M1=float(M1.prsquared), M2=float(M2.prsquared)))
ll0 = len(y) * (y.mean() * np.log(y.mean()) + (1 - y.mean()) * np.log(1 - y.mean()))
R2cs = 1 - np.exp(2 * (ll0 - M2.llf) / len(y)); maxR2 = 1 - np.exp(2 * ll0 / len(y)); kpar = 7
n1 = kpar / ((0.9 - 1) * np.log(1 - R2cs / 0.9)); Sd = R2cs / (R2cs + 0.05 * maxR2); n2 = kpar / ((Sd - 1) * np.log(1 - R2cs / Sd)); n3 = (1.96 / 0.05) ** 2 * y.mean() * (1 - y.mean())
R["sample_size_riley"] = dict(R2_CS=float(R2cs), max_R2_CS=float(maxR2), n_criterion1=float(n1), n_criterion2=float(n2), n_criterion3=float(n3), n_min=float(max(n1, n2, n3)))
log(f"[2] LRT for IV: chi2={lrt:.3f} p={stats.chi2.sf(lrt, 1):.4f}; Riley min n = {max(n1, n2, n3):.0f}")

# ------------------------------------------------------------------ 3. discrimination (apparent)
a1, se1, ci1 = delong_single(y, p1); a2, se2, ci2 = delong_single(y, p2)
dl = delong_paired(y, p1, p2)
R["discrimination_apparent"] = dict(AUC1=a1, AUC1_ci=ci1, AUC2=a2, AUC2_ci=ci2, delta=dl["delta"], delta_delong_ci=dl["ci"],
                                    delong_z=dl["z"], delong_p=dl["p"],
                                    AUC_IV_alone=float(auc(y, -D.IV.values)), AUC_AD_alone=float(auc(y, -D.AD.values)))
log(f"[3] AUC1={a1:.4f} ({ci1[0]:.3f}-{ci1[1]:.3f}) AUC2={a2:.4f} ({ci2[0]:.3f}-{ci2[1]:.3f}) delta={dl['delta']:.4f}")

# ------------------------------------------------------------------ 4. bootstrap internal validation (Harrell)
X1 = sm.add_constant(D[["Sex", "AD_z", "LT_z", "AL_z", "PD_z", "Age_z"]].values)
X2 = sm.add_constant(D[["Sex", "AD_z", "LT_z", "AL_z", "PD_z", "Age_z", "IV_z"]].values)
def fitX(X, yv):
    r = sm.Logit(yv, X).fit(disp=0, maxiter=300)
    BOOT_NONCONV[0] += int(not r.mle_retvals.get("converged", True))
    return r.params
def prX(X, b): return 1 / (1 + np.exp(-(X @ b)))
opt = {k: [] for k in ["auc1", "auc2", "delta", "brier1", "brier2"]}
val = {k: [] for k in ["slope1", "slope2", "int1", "int2"]}
boot = {k: [] for k in ["delta", "nri", "idi", "auc1", "auc2"]}
nfail = 0
for b in range(B_MAIN):
    idx = rng.integers(0, len(y), len(y)); yb = y[idx]
    if yb.min() == yb.max(): nfail += 1; continue
    try:
        b1, b2 = fitX(X1[idx], yb), fitX(X2[idx], yb)
    except Exception:
        nfail += 1; continue
    pb1, pb2 = prX(X1[idx], b1), prX(X2[idx], b2); po1, po2 = prX(X1, b1), prX(X2, b2)
    ab1, ab2, ao1, ao2 = auc(yb, pb1), auc(yb, pb2), auc(y, po1), auc(y, po2)
    opt["auc1"].append(ab1 - ao1); opt["auc2"].append(ab2 - ao2); opt["delta"].append((ab2 - ab1) - (ao2 - ao1))
    opt["brier1"].append(brier(yb, pb1) - brier(y, po1)); opt["brier2"].append(brier(yb, pb2) - brier(y, po2))
    val["slope1"].append(calib_slope(y, po1)); val["slope2"].append(calib_slope(y, po2))
    val["int1"].append(calib_intercept(y, po1)); val["int2"].append(calib_intercept(y, po2))
    m = nri_idi(yb, pb1, pb2)
    boot["delta"].append(ab2 - ab1); boot["nri"].append(m["nri"]); boot["idi"].append(m["idi"]); boot["auc1"].append(ab1); boot["auc2"].append(ab2)
o = {k: float(np.mean(v)) for k, v in opt.items()}
pct = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
nri_pt = nri_idi(y, p1, p2)
R["internal_validation"] = dict(B=B_MAIN, failed=nfail,
    AUC1_corrected=a1 - o["auc1"], AUC2_corrected=a2 - o["auc2"], delta_corrected=dl["delta"] - o["delta"], delta_optimism=o["delta"],
    delta_boot_ci=pct(boot["delta"]), prob_delta_le_0=float(np.mean(np.array(boot["delta"]) <= 0)),
    calibration=dict(M1=dict(slope_apparent=float(calib_slope(y, p1)), slope_validated=float(np.mean(val["slope1"])), slope_ci=pct(val["slope1"]),
                             intercept_validated=float(np.mean(val["int1"])), intercept_ci=pct(val["int1"]),
                             brier_apparent=brier(y, p1), brier_corrected=brier(y, p1) - o["brier1"]),
                     M2=dict(slope_apparent=float(calib_slope(y, p2)), slope_validated=float(np.mean(val["slope2"])), slope_ci=pct(val["slope2"]),
                             intercept_validated=float(np.mean(val["int2"])), intercept_ci=pct(val["int2"]),
                             brier_apparent=brier(y, p2), brier_corrected=brier(y, p2) - o["brier2"]),
                     brier_null=brier(y, np.full_like(p1, y.mean()))),
    NRI=dict(point=nri_pt["nri"], events=nri_pt["nri_events"], nonevents=nri_pt["nri_nonevents"], ci=pct(boot["nri"])),
    IDI=dict(point=nri_pt["idi"], ci=pct(boot["idi"])))
np.save(os.path.join(OUT, "boot_delta_auc.npy"), np.array(boot["delta"]))
log(f"[4] corrected AUC1={a1 - o['auc1']:.4f} AUC2={a2 - o['auc2']:.4f}; delta boot CI={pct(boot['delta'])}; slope2={np.mean(val['slope2']):.3f}")

# ------------------------------------------------------------------ 5. repeated cross-validation
P1cv, P2cv = cv_pooled_predictions(F1, D), cv_pooled_predictions(F2, D)
cv_auc1 = np.array([auc(y, P1cv[r]) for r in range(CV_REPEATS)]); cv_auc2 = np.array([auc(y, P2cv[r]) for r in range(CV_REPEATS)])
R["cross_validation"] = dict(repeats=CV_REPEATS, folds=10, AUC1=float(cv_auc1.mean()), AUC2=float(cv_auc2.mean()),
                             delta=float((cv_auc2 - cv_auc1).mean()), delta_sd_across_repeats=float((cv_auc2 - cv_auc1).std(ddof=1)),
                             brier1=float(np.mean([brier(y, P1cv[r]) for r in range(CV_REPEATS)])),
                             brier2=float(np.mean([brier(y, P2cv[r]) for r in range(CV_REPEATS)])),
                             slope1=float(np.mean([calib_slope(y, P1cv[r]) for r in range(CV_REPEATS)])),
                             slope2=float(np.mean([calib_slope(y, P2cv[r]) for r in range(CV_REPEATS)])))
log(f"[5] CV AUC1={cv_auc1.mean():.4f} AUC2={cv_auc2.mean():.4f}")

# ------------------------------------------------------------------ 6. decision curve analysis (apparent + cross-validated)
thr = np.arange(0.01, 0.505, 0.01)
nb_all = y.mean() - (1 - y.mean()) * thr / (1 - thr)
nb1_app = np.array([net_benefit(y, p1, t) for t in thr]); nb2_app = np.array([net_benefit(y, p2, t) for t in thr])
nb1_cv = np.mean([[net_benefit(y, P1cv[r], t) for t in thr] for r in range(CV_REPEATS)], axis=0)
nb2_cv = np.mean([[net_benefit(y, P2cv[r], t) for t in thr] for r in range(CV_REPEATS)], axis=0)
dca = pd.DataFrame(dict(threshold=thr, NB_model1_apparent=nb1_app, NB_model2_apparent=nb2_app, NB_model1_cv=nb1_cv, NB_model2_cv=nb2_cv,
                        NB_treat_all=nb_all, NB_treat_none=0.0))
dca.to_csv(os.path.join(OUT, "dca.csv"), index=False)
sel = (thr >= 0.049) & (thr <= 0.401)
def dca_summary(n1, n2):
    g = n2 - n1
    return dict(max_gain=float(g.max()), at_threshold=float(thr[g.argmax()]), min_gain=float(g.min()), at_threshold_min=float(thr[g.argmin()]),
                mean_gain_1_50=float(g.mean()), mean_gain_5_40=float(g[sel].mean()), max_gain_5_40=float(g[sel].max()),
                thresholds_treat_all_ge_model2=[float(t) for t, a, m in zip(thr, nb_all, n2) if a >= m])
R["dca"] = dict(apparent=dca_summary(nb1_app, nb2_app), cross_validated=dca_summary(nb1_cv, nb2_cv))
log(f"[6] DCA (CV) max gain {R['dca']['cross_validated']['max_gain']:.4f} at {R['dca']['cross_validated']['at_threshold']:.2f}")

# ------------------------------------------------------------------ 7. VIF
Xv = D[["Sex", "IV_z", "AD_z", "LT_z", "AL_z", "PD_z", "Age_z"]]
vif = {}
for c in Xv.columns:
    others = sm.add_constant(Xv.drop(columns=c).values); r2 = sm.OLS(Xv[c].values, others).fit().rsquared; vif[c] = float(1 / (1 - r2))
R["vif"] = vif; pd.Series(vif, name="VIF").to_csv(os.path.join(OUT, "vif.csv"))

# ------------------------------------------------------------------ 8. sensitivity analyses
sens = {}
def compare(formula1, formula2, data, label):
    m1, m2 = fit(formula1, data), fit(formula2, data); yy = data["PACD"].values
    q1, q2 = m1.predict(data).values, m2.predict(data).values; d = delong_paired(yy, q1, q2); l = 2 * (m2.llf - m1.llf)
    ivterm = [t for t in m2.params.index if t.startswith("IV")][0]; ci = np.exp(m2.conf_int().loc[ivterm])
    out = dict(n=int(len(data)), events=int(yy.sum()), AUC1=d["auc1"], AUC2=d["auc2"], delta=d["delta"], delong_p=d["p"],
               LRT_p=float(stats.chi2.sf(l, 1)), IV_OR=float(np.exp(m2.params[ivterm])), IV_OR_ci=(float(ci[0]), float(ci[1])), IV_p=float(m2.pvalues[ivterm]))
    sens[label] = out; log(f"[8] {label}: AUC {d['auc1']:.4f}->{d['auc2']:.4f} IV OR {out['IV_OR']:.3f} p={out['IV_p']:.3f}")
    return out
compare(F1, F2, D[D.group3 < 3], "exclude_PAC_PACG")
compare(F1, F2, D[D.AL <= 26], "exclude_high_myopia_AL_gt_26")
Dc = D.dropna(subset=["CCT_um", "SE_D"]).copy()
for v in ["CCT_um", "SE_D"]:
    Dc[v + "_z"] = (Dc[v] - Dc[v].mean()) / Dc[v].std(ddof=1)
compare(F1 + " + CCT_um_z + SE_D_z", F2 + " + CCT_um_z + SE_D_z", Dc, "add_CCT_SE")
Da = D.dropna(subset=["ACV_mm3"]).copy(); Da["ACV_z"] = (Da.ACV_mm3 - Da.ACV_mm3.mean()) / Da.ACV_mm3.std(ddof=1)
compare("PACD ~ Sex + ACV_z + AL_z + PD_z + Age_z", "PACD ~ Sex + ACV_z + AL_z + PD_z + Age_z + IV_z", Da, "baseline_ACV_instead_of_AD_LT")
D["AOD_z"] = (D.AOD750_mm - D.AOD750_mm.mean()) / D.AOD750_mm.std(ddof=1)
compare(F1 + " + AOD_z", F2 + " + AOD_z", D, "baseline_plus_AOD750")
D["TISA_z"] = (D.TISA750_mm2 - D.TISA750_mm2.mean()) / D.TISA750_mm2.std(ddof=1)
compare(F1 + " + TISA_z", F2 + " + TISA_z", D, "baseline_plus_TISA750")
D["TIA_z"] = (D.TIA750_deg - D.TIA750_deg.mean()) / D.TIA750_deg.std(ddof=1)
compare(F1 + " + TIA_z", F2 + " + TIA_z", D, "baseline_plus_TIA750")
R["sensitivity"] = sens
R["AUC_AOD750_alone"] = float(auc(y, -D.AOD750_mm.values))

# ------------------------------------------------------------------ 9. ordinal regression
Xo = D[["IV_z", "AD_z", "LT_z", "AL_z", "PD_z", "Age_z", "Sex"]]
om = OrderedModel(D["group3"].astype(int), Xo, distr="logit").fit(method="bfgs", disp=0, maxiter=3000)
ci = om.conf_int()
ordtab = pd.DataFrame({"term": Xo.columns, "beta": [om.params[c] for c in Xo.columns], "OR": [np.exp(om.params[c]) for c in Xo.columns],
                       "OR_low": [np.exp(ci.loc[c, 0]) for c in Xo.columns], "OR_high": [np.exp(ci.loc[c, 1]) for c in Xo.columns],
                       "p": [om.pvalues[c] for c in Xo.columns]})
ordtab.to_csv(os.path.join(OUT, "table4_ordinal.csv"), index=False)
# proportional-odds assumption: (a) Brant (1990) Wald test built from the separate binary logits (Y >= 2 and Y >= 3), covariance
# between the two fits as in Brant's eq. (3); (b) approximate LRT against the cumulative logit model with category-specific
# coefficients (Peterson & Harrell 1990), fitted by maximum likelihood from the proportional-odds solution. The multinomial logit is
# not nested in the proportional-odds model, so it is not used for this test.
from scipy import optimize
from scipy.special import expit
D["ge2"], D["ge3"] = (D.group3 >= 2).astype(int), (D.group3 >= 3).astype(int)
c2, c3 = fit("ge2 ~ " + " + ".join(Xo.columns), D), fit("ge3 ~ " + " + ".join(Xo.columns), D)
po_k = Xo.shape[1]; po_Xc = sm.add_constant(Xo).values; po_pi2, po_pi3 = c2.predict(D).values, c3.predict(D).values
def po_XWX(w): return po_Xc.T @ (po_Xc * w[:, None])
po_V22, po_V33 = np.linalg.inv(po_XWX(po_pi2 * (1 - po_pi2))), np.linalg.inv(po_XWX(po_pi3 * (1 - po_pi3))); po_V23 = po_V22 @ po_XWX(po_pi3 - po_pi2 * po_pi3) @ po_V33
po_keep = np.r_[np.arange(1, po_k + 1), np.arange(po_k + 2, 2 * po_k + 2)]                  # drop the two intercepts
po_Vb = np.block([[po_V22, po_V23], [po_V23.T, po_V33]])[np.ix_(po_keep, po_keep)]; po_b = np.r_[c2.params.values[1:], c3.params.values[1:]]
po_D = np.hstack([np.eye(po_k), -np.eye(po_k)]); po_d = po_D @ po_b; po_brant = float(po_d @ np.linalg.solve(po_D @ po_Vb @ po_D.T, po_d))
po_brant_var = {c: dict(chi2=float((po_D[j] @ po_b) ** 2 / (po_D[j] @ po_Vb @ po_D[j])), p=float(stats.chi2.sf((po_D[j] @ po_b) ** 2 / (po_D[j] @ po_Vb @ po_D[j]), 1))) for j, c in enumerate(Xo.columns)}
po_y = D["group3"].astype(int).values; po_X = Xo.values; po_thr = om.model.transform_threshold_params(om.params.values)
def po_llf(th, free):
    a1, a2, b1 = th[0], th[1], th[2:2 + po_k]; b2 = th[2 + po_k:2 + 2 * po_k] if free else b1
    F1, F2 = expit(a1 - po_X @ b1), expit(a2 - po_X @ b2)
    p = np.where(po_y == 1, F1, np.where(po_y == 2, F2 - F1, 1 - F2))
    return -np.inf if np.any(p <= 0) else float(np.sum(np.log(p)))
po_th0 = np.r_[po_thr[1], po_thr[2], om.params.values[:po_k]]
assert abs(po_llf(po_th0, False) - om.llf) < 1e-8                                            # own likelihood reproduces the statsmodels PO fit
po_nll = lambda th: 1e10 if not np.isfinite(po_llf(th, True)) else -po_llf(th, True)
po_res = optimize.minimize(po_nll, np.r_[po_th0, om.params.values[:po_k]], method="BFGS", options=dict(gtol=1e-8, maxiter=10000))
po_res = optimize.minimize(po_nll, po_res.x, method="Nelder-Mead", options=dict(maxiter=200000, maxfev=200000, xatol=1e-10, fatol=1e-12))
po_gmax = float(np.abs(optimize.approx_fprime(po_res.x, po_nll, 1e-6)).max()); po_llf_cs = -float(po_res.fun); lr_po = 2 * (po_llf_cs - om.llf)
po_min_mid = float((expit(po_res.x[1] - po_X @ po_res.x[2 + po_k:]) - expit(po_res.x[0] - po_X @ po_res.x[2:2 + po_k])).min())
ORD_CONV = dict(proportional_odds=bool(om.mle_retvals.get("converged", True)), category_specific_cumulative=bool(po_res.success and po_gmax < 1e-3))
R["ordinal"] = dict(table=ordtab.to_dict(orient="records"),
                    PO_test_brant=dict(chi2=po_brant, df=int(po_k), p=float(stats.chi2.sf(po_brant, po_k)), per_variable=po_brant_var),
                    PO_test_LRT=dict(chi2=float(lr_po), df=int(po_k), p=float(stats.chi2.sf(lr_po, po_k)), llf_PO=float(om.llf), llf_category_specific=po_llf_cs,
                                     min_fitted_middle_probability=po_min_mid, gradient_max_abs=po_gmax),
                    separate_logits={c: dict(beta_ge2=float(c2.params[c]), p_ge2=float(c2.pvalues[c]), beta_ge3=float(c3.params[c]), p_ge3=float(c3.pvalues[c])) for c in Xo.columns})
log(f"[9] ordinal IV OR={np.exp(om.params['IV_z']):.3f} p={om.pvalues['IV_z']:.3f}; PO assumption: Brant p={R['ordinal']['PO_test_brant']['p']:.3f}, approximate LRT p={R['ordinal']['PO_test_LRT']['p']:.3f}")

# ------------------------------------------------------------------ 10. model specification: non-linearity and IV x AD interaction (post hoc)
spec = {}
for v in CONT:
    fs = F2.replace(f"{v}_z", f"cr({v}_z, df=4)"); ms = fit(fs, D); l = 2 * (ms.llf - M2.llf); df_ = ms.df_model - M2.df_model
    spec[v] = dict(chi2=float(l), df=int(df_), p=float(stats.chi2.sf(l, df_)))
R["nonlinearity_LRT"] = spec
FB0 = "PACD ~ Sex + cr(AD_z, df=4) + LT_z + AL_z + PD_z + Age_z"; FB1 = FB0 + " + IV_z"; FB2 = FB1 + " + IV_z:AD_z"; FM3 = F2 + " + IV_z:AD_z"
B0, B1, B2, M3 = fit(FB0, D), fit(FB1, D), fit(FB2, D), fit(FM3, D)
def mdesc(m, name):
    d = dict(name=name, df=int(m.df_model), llf=float(m.llf), AIC=float(m.aic), AUC=float(auc(y, m.predict(D).values)))
    if "IV_z" in m.params: d["IV_OR"] = float(np.exp(m.params["IV_z"])); d["IV_p"] = float(m.pvalues["IV_z"])
    if "IV_z:AD_z" in m.params: d["interaction_beta"] = float(m.params["IV_z:AD_z"]); d["interaction_p"] = float(m.pvalues["IV_z:AD_z"])
    return d
specmodels = [mdesc(M1, "M1 linear baseline"), mdesc(M2, "M2 linear + IV"), mdesc(M3, "M3 linear + IV + IVxAD"),
              mdesc(B0, "B0 spline(AD) baseline"), mdesc(B1, "B1 spline + IV"), mdesc(B2, "B2 spline + IV + IVxAD")]
def LRT(a, b): l = 2 * (b.llf - a.llf); d = b.df_model - a.df_model; return dict(chi2=float(l), df=int(d), p=float(stats.chi2.sf(l, d)))
R["specification"] = dict(models=specmodels, LRT=dict(M1_vs_B0=LRT(M1, B0), B0_vs_B1=LRT(B0, B1), B1_vs_B2=LRT(B1, B2), M2_vs_M3=LRT(M2, M3), B0_vs_B2=LRT(B0, B2)),
                          delong=dict(B0_vs_B1=delong_paired(y, B0.predict(D).values, B1.predict(D).values),
                                      B0_vs_B2=delong_paired(y, B0.predict(D).values, B2.predict(D).values),
                                      M1_vs_M3=delong_paired(y, p1, M3.predict(D).values)))
# bootstrap CI for B2 vs B0 apparent delta (refit both models per resample)
bd = []
for b in range(B_SPLINE):
    idx = rng.integers(0, len(y), len(y)); Db = D.iloc[idx]
    try:
        a_, c_ = fit(FB0, Db), fit(FB2, Db); bd.append(auc(y[idx], c_.predict(Db).values) - auc(y[idx], a_.predict(Db).values))
    except Exception:
        pass
R["specification"]["B2_vs_B0_delta_boot_ci"] = pct(bd)
# cross-validated AUC for specification models
cvspec = {}
for name, f in [("M1", F1), ("M2", F2), ("M3", FM3), ("B0", FB0), ("B1", FB1), ("B2", FB2)]:
    P = cv_pooled_predictions(f, D, repeats=CV_REPEATS, seed=SEED); cvspec[name] = float(np.mean([auc(y, P[r]) for r in range(CV_REPEATS)]))
R["specification"]["cv_auc"] = cvspec
# all pairwise interactions of IV with the other covariates (linear model), LRT
inter = {}
for t in ["AD_z", "LT_z", "AL_z", "PD_z", "Age_z", "Sex"]:
    mi = fit(F2 + f" + IV_z:{t}", D); l = 2 * (mi.llf - M2.llf)
    inter[t] = dict(coef=float(mi.params[f"IV_z:{t}"]), LRT_chi2=float(l), LRT_p=float(stats.chi2.sf(l, 1)))
R["specification"]["IV_interactions_linear_LRT"] = inter
# stratified IV effect by AD tertile
D["AD_tertile"] = pd.qcut(D.AD, 3, labels=["shallow", "middle", "deep"])
strat = []
for t in ["shallow", "middle", "deep"]:
    S = D[D.AD_tertile == t]; m = fit(F2, S); ci_ = np.exp(m.conf_int().loc["IV_z"])
    strat.append(dict(tertile=t, AD_min=float(S.AD.min()), AD_max=float(S.AD.max()), n=int(len(S)), events=int(S.PACD.sum()),
                      IV_OR=float(np.exp(m.params["IV_z"])), OR_low=float(ci_[0]), OR_high=float(ci_[1]), p=float(m.pvalues["IV_z"])))
R["specification"]["stratified_by_AD_tertile"] = strat
pd.DataFrame(strat).to_csv(os.path.join(OUT, "table5_IV_by_AD_tertile.csv"), index=False)
log(f"[10] spline LRT AD p={spec['AD']['p']:.5f}; B2 vs B0 delta={R['specification']['delong']['B0_vs_B2']['delta']:.4f} boot CI={pct(bd)}; CV B2-B0={cvspec['B2'] - cvspec['B0']:+.4f}")

# ------------------------------------------------------------------ 11. figures (consistent style, vector + 600 dpi)
plt.rcParams.update({"font.size": 9, "axes.labelsize": 10, "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.dpi": 120, "savefig.dpi": 600, "pdf.fonttype": 42})
C1, C2 = "#0072B2", "#D55E00"
def save(fig, name):
    # fixed metadata so that repeated runs give byte-identical files
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(os.path.join(FIG, name + ".png"), bbox_inches="tight", metadata={"Software": None}); plt.close(fig)

def roc_points(yv, s):
    order = np.argsort(-s); ys = yv[order]; tp = np.cumsum(ys == 1) / (yv == 1).sum(); fp = np.cumsum(ys == 0) / (yv == 0).sum()
    return np.r_[0, fp], np.r_[0, tp]
fig, ax = plt.subplots(figsize=(4.2, 4.2))
for s, c, lab in [(p1, C1, f"Model 1 (biometry): AUC {a1:.3f} ({ci1[0]:.3f}–{ci1[1]:.3f})"), (p2, C2, f"Model 2 (biometry + IV): AUC {a2:.3f} ({ci2[0]:.3f}–{ci2[1]:.3f})")]:
    fx, ty = roc_points(y, s); ax.plot(fx, ty, color=c, lw=1.6, label=lab)
ax.plot([0, 1], [0, 1], ls="--", color="grey", lw=0.8); ax.set_xlabel("1 − Specificity"); ax.set_ylabel("Sensitivity"); ax.legend(loc="lower right", frameon=False)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal"); save(fig, "fig2_roc")

from statsmodels.nonparametric.smoothers_lowess import lowess
fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.0), sharey=True)
for ax, P, c, lab, key in [(axes[0], P1cv, C1, "Model 1 (biometry)", "M1"), (axes[1], P2cv, C2, "Model 2 (biometry + IV)", "M2")]:
    pcv = P.mean(axis=0)  # average out-of-fold prediction across repeats
    lo = lowess(y, pcv, frac=0.6, it=0, return_sorted=True); ax.plot(lo[:, 0], lo[:, 1], color=c, lw=1.8, label="Cross-validated (loess)")
    bins = pd.qcut(pcv, 10, labels=False, duplicates="drop"); gm = pd.DataFrame({"p": pcv, "y": y, "b": bins}).groupby("b").mean()
    ax.scatter(gm.p, gm.y, color=c, s=22, zorder=3, label="Deciles of predicted risk")
    ax.plot([0, 1], [0, 1], ls="--", color="grey", lw=0.8, label="Perfect calibration")
    cal = R["internal_validation"]["calibration"][key]
    ax.text(0.03, 0.97, f"{lab}\nvalidated slope {cal['slope_validated']:.2f}\nintercept {cal['intercept_validated']:+.2f}\nBrier {cal['brier_corrected']:.3f}",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xlabel("Predicted probability of PACD"); ax.set_aspect("equal")
    # histogram of predictions at bottom (scaled to 12% of the axis height)
    cnt, edges = np.histogram(pcv, bins=30, range=(0, 1))
    ax.bar(edges[:-1], cnt / cnt.max() * 0.12, width=np.diff(edges), align="edge", bottom=0, color=c, alpha=0.25, linewidth=0)
axes[0].set_ylabel("Observed proportion with PACD"); axes[1].legend(loc="lower right", frameon=False)
axes[0].set_title("(a)", loc="left", fontsize=10); axes[1].set_title("(b)", loc="left", fontsize=10); save(fig, "fig3_calibration")

fig, ax = plt.subplots(figsize=(5.4, 4.0))
ax.axvspan(5, 40, color="0.93", zorder=0)
ax.plot(thr * 100, nb1_cv, color=C1, lw=1.7, label="Model 1 (biometry), cross-validated")
ax.plot(thr * 100, nb2_cv, color=C2, lw=1.7, label="Model 2 (biometry + IV), cross-validated")
ax.plot(thr * 100, nb_all, color="k", ls="--", lw=1, label="Treat all"); ax.plot(thr * 100, np.zeros_like(thr), color="grey", ls=":", lw=1, label="Treat none")
ax.set_ylim(-0.02, 0.30); ax.set_xlim(1, 50); ax.set_xlabel("Threshold probability (%)"); ax.set_ylabel("Net benefit"); ax.legend(frameon=False, loc="upper right")
save(fig, "fig4_dca")

fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9))
ivg = np.linspace(D.IV.quantile(0.02), D.IV.quantile(0.98), 80)
for q, lab, c in [(0.10, "ACD 10th percentile", "#b2182b"), (0.50, "ACD median", "#4d4d4d"), (0.90, "ACD 90th percentile", "#2166ac")]:
    ad = D.AD.quantile(q); G = pd.DataFrame({"IV_z": (ivg - STD["IV"][0]) / STD["IV"][1]}); G["AD_z"] = (ad - STD["AD"][0]) / STD["AD"][1]
    for v in ["LT", "AL", "PD", "Age"]: G[v + "_z"] = 0.0
    G["Sex"] = D.Sex.mean(); axes[0].plot(ivg, B2.predict(G), color=c, lw=1.8, label=f"{lab} ({ad:.2f} mm)")
axes[0].set_xlabel("Iris volume (mm³)"); axes[0].set_ylabel("Predicted probability of PACD"); axes[0].legend(frameon=False); axes[0].set_ylim(0, 1)
axes[0].set_title("(a)", loc="left", fontsize=10)
ypos = [3, 2, 1]
for s_, yv_ in zip(strat, ypos):
    axes[1].errorbar(s_["IV_OR"], yv_, xerr=[[s_["IV_OR"] - s_["OR_low"]], [s_["OR_high"] - s_["IV_OR"]]], fmt="o", color="k", capsize=3, ms=4)
    axes[1].text(0.32, yv_ + 0.27, f"{s_['tertile'].capitalize()} ACD {s_['AD_min']:.2f}–{s_['AD_max']:.2f} mm: n = {s_['n']}, PACD = {s_['events']}; OR {s_['IV_OR']:.2f} ({s_['OR_low']:.2f}–{s_['OR_high']:.2f})", fontsize=7.5)
axes[1].axvline(1, ls="--", color="grey", lw=0.8); axes[1].set_xscale("log"); axes[1].set_xlim(0.3, 14); axes[1].set_ylim(0.4, 3.8); axes[1].set_yticks([])
axes[1].set_xlabel("Odds ratio of PACD per 1 SD of iris volume"); axes[1].set_title("(b)", loc="left", fontsize=10); save(fig, "fig5_interaction")

fig, ax = plt.subplots(figsize=(4.8, 3.4)); bdv = np.array(boot["delta"]); lo_, hi_ = pct(bdv)
ax.hist(bdv, bins=40, color="0.6", edgecolor="white"); ax.axvline(0, color="k", ls="--", lw=1); ax.axvline(lo_, color=C2, ls=":", lw=1.2); ax.axvline(hi_, color=C2, ls=":", lw=1.2)
ax.set_xlabel("Bootstrap ΔAUC (Model 2 − Model 1)"); ax.set_ylabel("Frequency"); save(fig, "figS1_bootstrap_delta_auc")

# spline partial effect of AD (log-odds), for the supplement
fig, ax = plt.subplots(figsize=(4.6, 3.4))
adg = np.linspace(D.AD.quantile(0.01), D.AD.quantile(0.99), 100); G = pd.DataFrame({"AD_z": (adg - STD["AD"][0]) / STD["AD"][1]})
for v in ["IV", "LT", "AL", "PD", "Age"]: G[v + "_z"] = 0.0
G["Sex"] = D.Sex.mean(); Gl = G.copy()
ax.plot(adg, lp_of(B1.predict(G).values), color=C2, lw=1.8, label="Natural cubic spline (3 df)"); ax.plot(adg, lp_of(M2.predict(Gl).values), color=C1, lw=1.4, ls="--", label="Linear")
ax.set_xlabel("Anterior chamber depth (mm)"); ax.set_ylabel("Log-odds of PACD (other covariates at mean)"); ax.legend(frameon=False); save(fig, "figS2_AD_spline")

# flow diagram (numbers before study-eye selection to be confirmed by the clinical team)
fig, ax = plt.subplots(figsize=(7.2, 6.4)); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
def box(xc, yc, text, w=0.92, h=0.11):
    ax.add_patch(plt.Rectangle((xc - w / 2, yc - h / 2), w, h, fill=False, lw=1)); ax.text(xc, yc, text, ha="center", va="center", fontsize=8.5, linespacing=1.4)
fl = R["flow"]; qr = fl["quality_reasons"]
box(0.5, 0.93, "Community participants with complete ophthalmic examination\n(slit lamp, IOP, gonioscopy, optical biometry, SS-ASOCT)\nn = [TBC] participants, [TBC] eyes", h=0.12)
box(0.5, 0.765, "Eyes ineligible as study eye (pseudophakia, prior intraocular surgery,\nlaser peripheral iridotomy): n = [TBC] eyes", h=0.09)
box(0.5, 0.615, f"One study eye per participant (more advanced diagnosis; right eye if equal)\nn = {fl['subjects_loaded']} participants / {fl['subjects_loaded']} eyes", h=0.09)
box(0.5, 0.45, f"Excluded for data quality (n = {fl['excluded_quality']}):\nambiguous diagnosis {qr.get('ambiguous_diagnosis', 0)}; contradictory pseudophakia coding {qr.get('inconsistent_pseudophakia_coding', 0)};\nimplausible lens thickness {qr.get('implausible_lens_thickness', 0)}; IOP recorded as 0 mmHg {qr.get('implausible_IOP', 0)}", h=0.12)
box(0.5, 0.29, f"Excluded for missing iris volume, anterior chamber depth,\nlens thickness or axial length: n = {fl['excluded_missing']}", h=0.09)
box(0.5, 0.12, f"Analysed: n = {fl['analysed']} ({fl['study_eye_OD']} right eyes, {fl['study_eye_OS']} left eyes)\nopen angle (non-PACS) {fl['nonPACS']} | PACS {fl['PACS']} | PAC {fl['PAC']} | PACG {fl['PACG']}", h=0.10)
for y0, y1 in [(0.87, 0.81), (0.72, 0.66), (0.57, 0.51), (0.39, 0.335), (0.245, 0.17)]:
    ax.annotate("", xy=(0.5, y1), xytext=(0.5, y0), arrowprops=dict(arrowstyle="->", lw=1))
save(fig, "fig1_flow")
log("[11] figures saved")

# ------------------------------------------------------------------ 12. save
def conv(o):
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.ndarray,)): return o.tolist()
    if isinstance(o, tuple): return list(o)
    raise TypeError(str(type(o)))
R["convergence"] = dict(named_fits_not_converged=len(NONCONVERGED), formulas_not_converged=sorted(set(NONCONVERGED)),
                        bootstrap_refits_not_converged=int(BOOT_NONCONV[0]), bootstrap_refits_total=int(2 * (B_MAIN - nfail)), **ORD_CONV)
assert all(m.mle_retvals.get("converged", True) for m in [M1, M2, Mu, B0, B1, B2, M3]), "a reported model did not converge"
with open(os.path.join(OUT, "results.json"), "w") as f:
    json.dump(R, f, indent=2, default=conv)
iv = R["internal_validation"]; cv = R["cross_validation"]; m2iv = [r for r in R["models"]["model2"] if r["term"] == "IV_z"][0]
md = f"""# Key results for the manuscript (auto-generated by run_all.py)

- Flow: {fl['subjects_loaded']} loaded -> quality exclusions {fl['excluded_quality']} {fl['quality_reasons']} -> {fl['after_quality']} -> missing {fl['excluded_missing']} {fl['excluded_missing_by_group']} -> analysed {fl['analysed']} ({fl['study_eye_OD']} OD / {fl['study_eye_OS']} OS)
- Sample: {fl['analysed']} participants/eyes ({fl['nonPACS']} non-PACS, {fl['PACS']} PACS, {fl['PAC']} PAC, {fl['PACG']} PACG); events = {fl['events']} ({100 * fl['prevalence']:.1f}%); EPV (Model 2) = {fl['EPV_model2']:.1f}; age {fl['age_range']} median {fl['age_median']:.0f}, {fl['age_ge50_pct']:.1f}% >= 50 y; AL range {fl['AL_range']}, AL > 26 mm n = {fl['AL_gt26_n']}
- Riley minimum sample size (Model 2): {json.dumps({k: round(v, 3) for k, v in R['sample_size_riley'].items()})}
- IV in Model 2: OR per SD {m2iv['OR']:.3f} ({m2iv['OR_low']:.3f}–{m2iv['OR_high']:.3f}), p = {m2iv['p']:.3f}; LRT chi2 = {R['models']['LRT_IV']['chi2']:.2f}, p = {R['models']['LRT_IV']['p']:.3f}; AIC {R['models']['AIC']['M1']:.1f} -> {R['models']['AIC']['M2']:.1f}
- Apparent AUC: M1 {a1:.3f} ({ci1[0]:.3f}–{ci1[1]:.3f}); M2 {a2:.3f} ({ci2[0]:.3f}–{ci2[1]:.3f}); ΔAUC {dl['delta']:.4f}, DeLong CI {dl['ci'][0]:.4f} to {dl['ci'][1]:.4f} (z = {dl['z']:.2f}, p = {dl['p']:.3f}; secondary)
- Bootstrap ({B_MAIN}): ΔAUC percentile CI {iv['delta_boot_ci'][0]:.4f} to {iv['delta_boot_ci'][1]:.4f}; optimism-corrected AUC M1 {iv['AUC1_corrected']:.3f}, M2 {iv['AUC2_corrected']:.3f}, corrected ΔAUC {iv['delta_corrected']:.4f}
- Repeated 10-fold CV ({CV_REPEATS}x): AUC M1 {cv['AUC1']:.3f}, M2 {cv['AUC2']:.3f}, ΔAUC {cv['delta']:.4f}
- Calibration (bootstrap-validated): slope M1 {iv['calibration']['M1']['slope_validated']:.2f}, M2 {iv['calibration']['M2']['slope_validated']:.2f}; intercept M1 {iv['calibration']['M1']['intercept_validated']:+.3f}, M2 {iv['calibration']['M2']['intercept_validated']:+.3f}; Brier corrected M1 {iv['calibration']['M1']['brier_corrected']:.3f}, M2 {iv['calibration']['M2']['brier_corrected']:.3f} (null {iv['calibration']['brier_null']:.3f})
- NRI {iv['NRI']['point']:.3f} ({iv['NRI']['ci'][0]:.3f} to {iv['NRI']['ci'][1]:.3f}); events {iv['NRI']['events']:.3f}, non-events {iv['NRI']['nonevents']:.3f}; IDI {iv['IDI']['point']:.4f} ({iv['IDI']['ci'][0]:.4f} to {iv['IDI']['ci'][1]:.4f})
- DCA (cross-validated): max gain {R['dca']['cross_validated']['max_gain']:.4f} at {R['dca']['cross_validated']['at_threshold']:.2f}; mean gain 5–40% {R['dca']['cross_validated']['mean_gain_5_40']:.4f}; mean 1–50% {R['dca']['cross_validated']['mean_gain_1_50']:.4f}; treat-all >= M2 at thresholds {R['dca']['cross_validated']['thresholds_treat_all_ge_model2']}
- DCA (apparent): max gain {R['dca']['apparent']['max_gain']:.4f} at {R['dca']['apparent']['at_threshold']:.2f}; mean 5–40% {R['dca']['apparent']['mean_gain_5_40']:.4f}
- VIF: {', '.join(f'{k} {v:.2f}' for k, v in vif.items())}
- Sensitivity: {json.dumps({k: {kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in v.items()} for k, v in sens.items()}, indent=1)}
- Ordinal PO model IV OR {np.exp(om.params['IV_z']):.3f} ({np.exp(ci.loc['IV_z', 0]):.3f}–{np.exp(ci.loc['IV_z', 1]):.3f}), p = {om.pvalues['IV_z']:.3f}; PO assumption: Brant chi2 = {R['ordinal']['PO_test_brant']['chi2']:.2f}, p = {R['ordinal']['PO_test_brant']['p']:.3f}; approximate LRT vs category-specific cumulative logit chi2 = {R['ordinal']['PO_test_LRT']['chi2']:.2f}, p = {R['ordinal']['PO_test_LRT']['p']:.3f}
- Non-linearity LRT (in Model 2): {', '.join(f'{k} p={v["p"]:.3f}' for k, v in spec.items())}
- Specification models: {json.dumps(specmodels, indent=1)}
- LRTs: {json.dumps(R['specification']['LRT'], indent=1)}
- DeLong B0 vs B2: Δ {R['specification']['delong']['B0_vs_B2']['delta']:.4f}, p = {R['specification']['delong']['B0_vs_B2']['p']:.3f}; bootstrap CI {pct(bd)[0]:.4f} to {pct(bd)[1]:.4f}; CV AUC ({CV_REPEATS}x10-fold) {json.dumps(cvspec)}
- IV interactions (linear model, LRT): {json.dumps({k: round(v['LRT_p'], 3) for k, v in inter.items()})}
- IV by AD tertile: {json.dumps(strat, indent=1)}
- Convergence: {json.dumps(R['convergence'])}
- Runtime: {time.time() - t0:.0f} s
"""
open(os.path.join(OUT, "results_summary.md"), "w").write(md)
log(f"DONE in {time.time() - t0:.0f} s")

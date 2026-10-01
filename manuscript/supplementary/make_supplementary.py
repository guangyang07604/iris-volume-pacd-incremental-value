#!/usr/bin/env python3
"""Generate supplementary.tex from the pipeline results (run after Code/pipeline/run_all.py).
Usage (from this folder):  python3 make_supplementary.py && latexmk -pdf -outdir=build supplementary.tex && cp build/supplementary.pdf ."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "..", "..", "Code", "pipeline", "output", "results.json")))
st, sl, fl, iv = R["standardisation"], R["ordinal"]["separate_logits"], R["flow"], R["internal_validation"]
names = {"IV": "Iris volume (mm$^3$)", "AD": "Anterior chamber depth (mm)", "LT": "Lens thickness (mm)", "AL": "Axial length (mm)", "PD": "Pupil diameter (mm)", "Age": "Age (years)"}
lab = {"IV_z": "Iris volume", "AD_z": "Anterior chamber depth", "LT_z": "Lens thickness", "AL_z": "Axial length", "PD_z": "Pupil diameter", "Age_z": "Age", "Sex": "Sex (male vs.\\ female)"}
rows1 = "\n".join(f"{names[k]} & {v['mean']:.2f} & {v['sd']:.3f} \\\\" for k, v in st.items())
rows2 = "\n".join(f"{lab[k]} & {v['beta_ge2']:+.3f} & {v['p_ge2']:.3f} & {v['beta_ge3']:+.3f} & {v['p_ge3']:.3f} \\\\" for k, v in sl.items())
lo, hi = iv["delta_boot_ci"]
def sgn(x): return f"{x:.4f}" if x >= 0 else f"$-${abs(x):.4f}"
tex = r"""\documentclass[11pt,a4paper]{article}
\usepackage[margin=2.2cm]{geometry}\usepackage{graphicx,booktabs,amsmath}\usepackage[T1]{fontenc}\usepackage{helvet}\renewcommand{\familydefault}{\sfdefault}
\usepackage{caption}\captionsetup{font=small,labelfont=bf}
\renewcommand{\thefigure}{S\arabic{figure}}\renewcommand{\thetable}{S\arabic{table}}
\begin{document}
\begin{center}{\Large\bfseries Supplementary Materials}\\[6pt]
{\large Limited Incremental Value of Iris Volume for Discriminating Primary Angle Closure Disease Beyond Standard Ocular Biometry: A Community-Based Cross-Sectional Study}\\[4pt]
Mufeng Chen, Yi Wang, Shuning Li, Quansheng Ren\end{center}
\vspace{6pt}
\noindent Contents: Figure S1 (bootstrap distribution of $\Delta$AUC), Figure S2 (functional form of anterior chamber depth), Table S1 (standardisation constants), Table S2 (separate cumulative logit models). Analysis code (Python pipeline with MATLAB cross-check), the de-identified analysis dataset with its data dictionary, and the STROBE and TRIPOD+AI checklists are provided as separate files.

\begin{figure}[htbp]\centering\includegraphics[width=0.6\textwidth]{../figures/figS1_bootstrap_delta_auc.pdf}
\caption{Distribution of the apparent change in AUC (Model 2 minus Model 1) across """ + str(iv["B"]) + r""" bootstrap resamples in which both models were refitted. Dotted lines mark the 2.5th and 97.5th percentiles (""" + sgn(lo) + " and " + sgn(hi) + r"""); the dashed line marks zero.}\end{figure}

\begin{figure}[htbp]\centering\includegraphics[width=0.6\textwidth]{../figures/figS2_AD_spline.pdf}
\caption{Log-odds of PACD as a function of anterior chamber depth in the model containing iris volume, with anterior chamber depth modelled by a natural cubic spline (4 degrees of freedom) or linearly; other covariates held at their means. Likelihood-ratio test for non-linearity: $\chi^2 = """ + f"{R['nonlinearity_LRT']['AD']['chi2']:.1f}" + r"""$, 2 df, $p < 0.001$.}\end{figure}

\begin{table}[htbp]\centering\caption{Means and standard deviations of the analysis sample (n = """ + str(fl["analysed"]) + r""") used to standardise continuous predictors.}
\begin{tabular}{lcc}\toprule Variable & Mean & SD \\ \midrule
""" + rows1 + r"""
\bottomrule\end{tabular}\end{table}

\begin{table}[htbp]\centering\caption{Separate cumulative logit models for the three-level severity outcome (coefficients per standard deviation; sex coded male = 1). Model A contrasts PACS or worse with open angle; Model B contrasts PAC/PACG with the rest. Under the proportional-odds assumption the two coefficients of each predictor are equal; the likelihood-ratio test against a multinomial model did not reject the assumption ($\chi^2 = """ + f"{R['ordinal']['PO_test']['chi2']:.2f}" + r"""$, 7 df, $p = """ + f"{R['ordinal']['PO_test']['p']:.2f}" + r"""$). Model B is based on """ + str(fl["PAC_PACG"]) + r""" events.}
\begin{tabular}{lcccc}\toprule Predictor & Model A $\beta$ & $p$ & Model B $\beta$ & $p$ \\ \midrule
""" + rows2 + r"""
\bottomrule\end{tabular}\end{table}
\end{document}
"""
open(os.path.join(HERE, "supplementary.tex"), "w").write(tex)
print("supplementary.tex written")

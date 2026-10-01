#!/usr/bin/env python3
"""
Build the de-identified analysis dataset from the raw (identifiable) study file.

Input  (PRIVATE, never shared): ../../Data/keep_eye.csv
Output (shareable after ethics approval): ../../Data/deidentified/pacd_iv_analysis_dataset.csv

What is removed: national ID number, name, all fellow-eye measurements, free-text
diagnosis strings, systemic measurements, and the original row order.
What is added: `data_quality_exclusion`, the pre-analysis exclusion reason(s).

Run from this folder:  python3 make_deidentified_dataset.py
The output is deterministic (fixed shuffle seed).
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "..", "Data", "keep_eye.csv")
OUT = os.path.join(HERE, "..", "..", "Data", "deidentified", "pacd_iv_analysis_dataset.csv")
SHUFFLE_SEED = 20260930

df = pd.read_csv(RAW, dtype=str)
df.columns = [c.strip() for c in df.columns]


def s(col):
    return df[col].str.strip()


def num(col):
    return pd.to_numeric(s(col).replace({"": np.nan, " ": np.nan}), errors="coerce")


eye = s("眼别")  # 1 = right eye (OD), 2 = left eye (OS): the study eye


def kept(od_col, os_col):
    """Value of the study eye from a pair of right-eye / left-eye columns."""
    return np.where(eye == "1", num(od_col), num(os_col))


LT = num("晶状体厚度")
IOP = pd.Series(kept("右眼眼压", "左眼眼压"))
SE = pd.Series(kept("右眼SE", "左眼SE"))
AL = num("AL")

# Pre-analysis data-quality exclusions (decided 2026-09-30; see the manuscript, Section 2.1)
flags = pd.DataFrame({
    "ambiguous_diagnosis": df["OD诊断"].str.contains(r"\?", na=False) | df["OS诊断"].str.contains(r"\?", na=False),
    "inconsistent_pseudophakia_coding": (s("IOL") == "0") & (s("人工晶体") == "1"),
    "implausible_lens_thickness": LT < 3.0,
    "implausible_IOP": IOP <= 0,
})

out = pd.DataFrame({
    "subject_id": np.arange(1, len(df) + 1),
    "eye": np.where(eye == "1", "OD", "OS"),
    "sex": np.where(s("性别") == "1", "male", np.where(s("性别") == "2", "female", None)),
    "age_years": num("年龄"),
    "group3": num("group3").astype("Int64"),
    "diagnosis4": num("房角诊断").astype("Int64"),
    "PACD": num("PACD").astype("Int64"),
    "IV_mm3": num("IrisVolume"),
    "ACV_mm3": num("AC"),
    "PD_mm": num("PupilD"),
    "AOD750_mm": num("AOD750"),
    "TISA750_mm2": num("TISA750"),
    "TIA750_deg": num("TIA750"),
    "AD_mm": num("前房深度"),
    "LT_mm": LT,
    "AL_mm": AL,
    "PD_biometer_mm": kept("右眼Pupill", "左眼Pupill"),
    "CCT_um": kept("右眼CCT", "左眼CCT"),
    "IOP_mmHg": IOP.values,
    "SE_D": SE.values,
    "cataract_flag": num("白内障").astype("Int64"),
    "fellow_eye_pseudophakic": (s("人工晶体") == "1").astype(int),
})
out["data_quality_exclusion"] = [";".join(c for c in flags.columns if flags.iloc[i][c]) for i in range(len(df))]

# Shuffle rows so that the order cannot be linked back to the raw file, then renumber
out = out.sample(frac=1, random_state=SHUFFLE_SEED).reset_index(drop=True)
out["subject_id"] = np.arange(1, len(out) + 1)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
out.to_csv(OUT, index=False)
print(f"Wrote {len(out)} rows x {out.shape[1]} columns to {os.path.relpath(OUT, HERE)}")
print("Data-quality exclusions:", {c: int(flags[c].sum()) for c in flags.columns}, "| any:", int((out.data_quality_exclusion != '').sum()))

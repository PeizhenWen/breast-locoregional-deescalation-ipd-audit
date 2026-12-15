#!/usr/bin/env python3
"""
Module 4: Dual-Cohort Real-World Generalizability (TEF% Attrition Waterfalls) & Outcome Benchmarks
  - SCAN-B (Staaf et al. 2022, Mendeley v4): 9,206 assay entries -> 7,868 unique patients ->
    6,660 official non-redundant Follow-up Cohort unique patients (primary) + sensitivity on 7,868 unique patients.
  - METABRIC (cBioPortal brca_metabric): 2,509 unique patients -> 1,980 complete vital-status competing-risk cohort
    and 1,955 documented breast surgery cohort (785 BCS / 1,170 Mastectomy).
  - Applies 5 randomized trial eligibility rule sets (SOUND, INSEMA, Z0011/SENOMAC, PRIME II, IMPORT LOW/UK PBI)
    PLUS single-arm LUMINA strictly labeled as an External Non-Randomized Eligibility Comparator.
  - Computes real-world 5-yr & 8/10-yr KM survival, early (0-5 yr) vs late (5-10 yr) piecewise recurrence hazards,
    and exports clean METABRIC analytic table for R cmprsk Aalen-Johansen 20-yr competing-risk modeling.
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def km_at(durations, events, t_yr: float) -> tuple[float | None, float | None, float | None]:
    """Return KM survival %, lower 95% CI %, upper 95% CI % at time t_yr."""
    mask = pd.notna(durations) & pd.notna(events) & (durations >= 0)
    d = np.asarray(durations[mask], dtype=float)
    e = np.asarray(events[mask], dtype=int)
    if len(d) < 10 or np.max(d) < t_yr * 0.8:
        return None, None, None
    kmf = KaplanMeierFitter()
    kmf.fit(d, event_observed=e)
    t_eval = min(t_yr, float(np.max(d)))
    s = float(kmf.survival_function_at_times(t_eval).iloc[0])
    ci = kmf.confidence_interval_survival_function_
    idx = ci.index.searchsorted(t_eval, side="right") - 1
    idx = max(0, min(len(ci) - 1, idx))
    lo = float(ci.iloc[idx, 0])
    hi = float(ci.iloc[idx, 1])
    return round(s * 100.0, 2), round(lo * 100.0, 2), round(hi * 100.0, 2)


def piecewise_rate(durations_yr, events, t0: float, t1: float) -> dict:
    """Exact person-year incidence rate (per 100 person-years) in interval (t0, t1]."""
    mask = pd.notna(durations_yr) & pd.notna(events) & (durations_yr > t0)
    d = np.asarray(durations_yr[mask], dtype=float)
    e = np.asarray(events[mask], dtype=int)
    at_risk = len(d)
    if at_risk == 0:
        return {"at_risk": 0, "events": 0, "py": 0.0, "rate_pct_yr": None, "ci_lo": None, "ci_hi": None}
    ev_in = int(np.sum((e == 1) & (d <= t1)))
    py = float(np.sum(np.minimum(d, t1) - t0))
    if py <= 0:
        return {"at_risk": at_risk, "events": ev_in, "py": 0.0, "rate_pct_yr": None, "ci_lo": None, "ci_hi": None}
    rate = 100.0 * ev_in / py
    # Exact Poisson 95% CI
    from scipy.stats import chi2
    lo = 0.0 if ev_in == 0 else 100.0 * 0.5 * chi2.ppf(0.025, 2 * ev_in) / py
    hi = 100.0 * 0.5 * chi2.ppf(0.975, 2 * (ev_in + 1)) / py
    return {
        "at_risk": int(at_risk),
        "events": int(ev_in),
        "py": round(py, 1),
        "rate_pct_yr": round(rate, 3),
        "ci_lo": round(lo, 3),
        "ci_hi": round(hi, 3),
    }


def cascade(df: pd.DataFrame, steps: list[tuple[str, pd.Series]]) -> dict:
    """Run sequential eligibility attrition cascade, returning exact counts and % of initial denominator."""
    n0 = len(df)
    cur = pd.Series(True, index=df.index)
    flow = [{"step": "Initial cohort", "n": int(n0), "pct": 100.0}]
    for label, cond in steps:
        cur = cur & cond.fillna(False)
        n_c = int(cur.sum())
        flow.append({"step": label, "n": n_c, "pct": round(100.0 * n_c / n0, 2) if n0 > 0 else 0.0})
    return {"final_n": flow[-1]["n"], "final_pct": flow[-1]["pct"], "mask": cur, "steps": flow}


def analyze_scanb() -> tuple[dict, pd.DataFrame]:
    sb_raw = pd.read_excel(RAW_DIR / "validation" / "scanb_staaf2022_clinical_MOESM2_ESM.xlsx", sheet_name="SCANB.9206")
    age_col = [c for c in sb_raw.columns if c.startswith("Age")][0]
    sb_raw = sb_raw.rename(columns={age_col: "AgeBin"})
    # Note on AgeBin: Staaf 2022 encodes 5-year range by upper bound: 35=(31-35), 55=(51-55), 60=(56-60), 65=(61-65), 70=(66-70)
    # Therefore: AgeBin >= 70 guarantees Age >= 66 yr (strict >=65 proxy); AgeBin >= 65 covers Age >= 61 yr (inclusive sensitivity)
    # AgeBin >= 60 guarantees Age >= 56 yr (strict >=55 LUMINA proxy); AgeBin >= 55 guarantees Age >= 51 yr (strict >=50 IMPORT LOW proxy)

    n_rows_total = len(sb_raw)
    n_unique_patients = int(sb_raw["Patient"].nunique())

    # Primary: official non-redundant Follow-up Cohort (1 row = 1 unique patient, N=6,660)
    fu = sb_raw[sb_raw["Follow.up.cohort"] == True].copy()
    assert len(fu) == 6660 and fu["Patient"].nunique() == 6660

    # Sensitivity: all 7,868 deduplicated unique patients (prefer Follow.up.cohort==True, then BiopsyType=='OP')
    sb_dedup = sb_raw.sort_values(by=["Follow.up.cohort", "BiopsyType"], ascending=[False, False]).drop_duplicates(subset=["Patient"], keep="first").copy()
    assert len(sb_dedup) == n_unique_patients

    def run_cascades(d: pd.DataFrame) -> tuple[dict, dict]:
        inv = (d["pT"].fillna("") != "Tis")
        res = {}
        masks = {}

        # 1. SOUND (No axillary surgery): Invasive, pT1 (<=20 mm), pN0
        c = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Tumor size <=20 mm (T1)", d["Size.mm"] <= 20.0),
            ("Node-negative (pN0 proxy for cN0 US-)", d["LN"] == 0),
        ])
        res["SOUND"] = {k: v for k, v in c.items() if k != "mask"}
        masks["SOUND"] = c["mask"]

        # 2. INSEMA (No axillary surgery): Invasive, T1-T2 (<=50 mm), pN0, (and ER+/HER2-/G1-2 subgroup)
        c = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Tumor size <=50 mm (T1-T2)", d["Size.mm"] <= 50.0),
            ("Node-negative (pN0 proxy for cN0)", d["LN"] == 0),
        ])
        res["INSEMA_broad"] = {k: v for k, v in c.items() if k != "mask"}
        masks["INSEMA_broad"] = c["mask"]

        # INSEMA low-risk profile matching actual trial enrollment (90% T1, ER+/HER2-, G1-2)
        c_lr = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Tumor size <=50 mm (T1-T2)", d["Size.mm"] <= 50.0),
            ("Node-negative (pN0 proxy)", d["LN"] == 0),
            ("ER-positive & HER2-negative", (d["ER"] == "Positive") & (d["HER2"] == "Negative")),
            ("Grade 1-2", d["NHG"].isin([1, 2])),
        ])
        res["INSEMA_lowrisk"] = {k: v for k, v in c_lr.items() if k != "mask"}
        masks["INSEMA_lowrisk"] = c_lr["mask"]

        # 3. ACOSOG Z0011 / SENOMAC (Omit completion ALND): Invasive, T1-T2 (<=50 mm), 1-3 LN+ proxy (SENOMAC allows T3)
        c_z = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Tumor size <=50 mm (T1-T2)", d["Size.mm"] <= 50.0),
            ("Limited nodal positivity (1-3 LN+ proxy)", d["LN.spec"] == "1to3"),
        ])
        res["Z0011_SENOMAC"] = {k: v for k, v in c_z.items() if k != "mask"}
        masks["Z0011_SENOMAC"] = c_z["mask"]

        c_sen = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("T1-T3 invasive (all non-T4)", d["pT"].isin(["T1mi", "T1a", "T1b", "T1c", "T2", "T3"])),
            ("Limited nodal positivity (1-3 LN+ proxy)", d["LN.spec"] == "1to3"),
        ])
        res["SENOMAC_T1to3"] = {k: v for k, v in c_sen.items() if k != "mask"}
        masks["SENOMAC_T1to3"] = c_sen["mask"]

        # 4. PRIME II (Randomized RT Omission): Age >=65 (strict AgeBin>=70 [>=66 yr] primary; AgeBin>=65 [>=61 yr] sensitivity), T<=30 mm, N0, ER+
        c_p2 = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Age >=66 yr (strict >=65 bin: 66-70+)", d["AgeBin"] >= 70),
            ("Tumor size <=30 mm", d["Size.mm"] <= 30.0),
            ("Node-negative (N0)", d["LN"] == 0),
            ("ER-positive", d["ER"] == "Positive"),
        ])
        res["PRIME_II_strict66"] = {k: v for k, v in c_p2.items() if k != "mask"}
        masks["PRIME_II_strict66"] = c_p2["mask"]

        c_p2_inc = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Age bin >=65 (61-65+ inclusive)", d["AgeBin"] >= 65),
            ("Tumor size <=30 mm", d["Size.mm"] <= 30.0),
            ("Node-negative (N0)", d["LN"] == 0),
            ("ER-positive", d["ER"] == "Positive"),
        ])
        res["PRIME_II_bin65"] = {k: v for k, v in c_p2_inc.items() if k != "mask"}
        masks["PRIME_II_bin65"] = c_p2_inc["mask"]

        # 5. IMPORT LOW / UK PBI Consensus (Partial-Breast RT): Age >=51 (bin>=55), T<=30 mm, N0, ER+, HER2-, G1-2
        c_imp = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Age >=51 yr (bin >=55)", d["AgeBin"] >= 55),
            ("Tumor size <=30 mm", d["Size.mm"] <= 30.0),
            ("Node-negative (N0)", d["LN"] == 0),
            ("ER-positive & HER2-negative", (d["ER"] == "Positive") & (d["HER2"] == "Negative")),
            ("Grade 1-2 (UK PBI consensus)", d["NHG"].isin([1, 2])),
        ])
        res["IMPORT_LOW_consensus"] = {k: v for k, v in c_imp.items() if k != "mask"}
        masks["IMPORT_LOW_consensus"] = c_imp["mask"]

        # 6. LUMINA [EXTERNAL SINGLE-ARM COMPARATOR ONLY — EXCLUDED FROM RCT POOL]:
        # Age >=56 yr (strict >=55 bin>=60), T1 (<=20 mm), N0, G1-2, ER+, PR+, HER2-, PAM50 LumA (+ Ki67 Low sensitivity)
        c_lum = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Age >=56 yr (strict >=55 bin>=60)", d["AgeBin"] >= 60),
            ("Tumor size <=20 mm (T1)", d["Size.mm"] <= 20.0),
            ("Node-negative (N0)", d["LN"] == 0),
            ("Grade 1-2", d["NHG"].isin([1, 2])),
            ("ER+/PR+/HER2-", (d["ER"] == "Positive") & (d["PR"] == "Positive") & (d["HER2"] == "Negative")),
            ("Luminal A (NCN PAM50)", d["NCN.PAM50"] == "LumA"),
        ])
        res["LUMINA_external_pam50"] = {k: v for k, v in c_lum.items() if k != "mask"}
        masks["LUMINA_external_pam50"] = c_lum["mask"]

        c_lum_ki67 = cascade(d, [
            ("Invasive carcinoma (non-Tis)", inv),
            ("Age >=56 yr (bin>=60)", d["AgeBin"] >= 60),
            ("Tumor size <=20 mm (T1)", d["Size.mm"] <= 20.0),
            ("Node-negative (N0)", d["LN"] == 0),
            ("Grade 1-2", d["NHG"].isin([1, 2])),
            ("ER+/PR+/HER2-", (d["ER"] == "Positive") & (d["PR"] == "Positive") & (d["HER2"] == "Negative")),
            ("Luminal A (PAM50) + Low Ki67", (d["NCN.PAM50"] == "LumA") & (d["Ki67"] == "Low")),
        ])
        res["LUMINA_external_pam50_ki67low"] = {k: v for k, v in c_lum_ki67.items() if k != "mask"}
        masks["LUMINA_external_pam50_ki67low"] = c_lum_ki67["mask"]

        # Union across trial rules, including SENOMAC T1-T3. Missing core covariates are incomplete, not ineligible.
        any_rct = (
            masks["SOUND"] | masks["INSEMA_broad"] | masks["Z0011_SENOMAC"] | masks["SENOMAC_T1to3"]
            | masks["PRIME_II_strict66"] | masks["IMPORT_LOW_consensus"]
        )
        any_strict = masks["SOUND"] | masks["Z0011_SENOMAC"] | masks["SENOMAC_T1to3"] | masks["PRIME_II_strict66"] | masks["IMPORT_LOW_consensus"]
        senomac_only = masks["SENOMAC_T1to3"] & ~masks["Z0011_SENOMAC"] & ~masks["SOUND"] & ~masks["INSEMA_broad"] & ~masks["PRIME_II_strict66"] & ~masks["IMPORT_LOW_consensus"]
        core_missing = d["Size.mm"].isna() | d["LN"].isna() | d["ER"].isna() | d["AgeBin"].isna()
        known_inelig = ~any_rct & ~core_missing
        incomplete = ~any_rct & core_missing
        res["ANY_RCT_DEESC_BROAD"] = {"final_n": int(any_rct.sum()), "final_pct": round(100.0 * any_rct.sum() / len(d), 2)}
        res["ANY_RCT_DEESC_STRICT"] = {"final_n": int(any_strict.sum()), "final_pct": round(100.0 * any_strict.sum() / len(d), 2)}
        res["INELIGIBLE_ALL_BROAD"] = {"final_n": int(known_inelig.sum()), "final_pct": round(100.0 * known_inelig.sum() / len(d), 2)}
        res["INCOMPLETE_COVARIATES"] = {"final_n": int(incomplete.sum()), "final_pct": round(100.0 * incomplete.sum() / len(d), 2)}
        res["SENOMAC_ONLY_ADDED_TO_UNION"] = {"final_n": int(senomac_only.sum()), "final_pct": round(100.0 * senomac_only.sum() / len(d), 2)}
        masks["ANY_RCT_DEESC_BROAD"] = any_rct
        masks["INELIGIBLE_ALL_BROAD"] = known_inelig
        masks["INCOMPLETE_COVARIATES"] = incomplete
        return res, masks

    fu_casc, fu_masks = run_cascades(fu)
    dedup_casc, _ = run_cascades(sb_dedup)
    raw9206_casc, _ = run_cascades(sb_raw)

    # Denominator-matched clinical subpopulation TEF% in SCAN-B Follow-up Cohort (N=6,660)
    n_n0 = int((fu["LN"] == 0).sum())
    n_lnp = int((fu["LN"] == 1).sum())
    n_erp_n0 = int(((fu["ER"] == "Positive") & (fu["LN"] == 0)).sum())
    subpop_tef = {
        "n_n0": n_n0,
        "n_lnp": n_lnp,
        "n_erp_n0": n_erp_n0,
        "SOUND_among_N0_pct": round(100.0 * fu_masks["SOUND"].sum() / n_n0, 2),
        "Z0011_among_LNpos_pct": round(100.0 * fu_masks["Z0011_SENOMAC"].sum() / n_lnp, 2),
        "SENOMAC_among_LNpos_pct": round(100.0 * fu_masks["SENOMAC_T1to3"].sum() / n_lnp, 2),
        "PRIME_II_strict66_among_ERpN0_pct": round(100.0 * fu_masks["PRIME_II_strict66"].sum() / n_erp_n0, 2),
        "IMPORT_LOW_among_ERpN0_pct": round(100.0 * fu_masks["IMPORT_LOW_consensus"].sum() / n_erp_n0, 2),
        "LUMINA_pam50_among_ERpN0_pct": round(100.0 * fu_masks["LUMINA_external_pam50"].sum() / n_erp_n0, 2),
    }

    # Observed KM outcomes & piecewise early (0-5 yr) vs late (5-10 yr) recurrence rates in SCAN-B (N=6,660)
    fu["OS_yr"] = fu["OS_days"] / 365.25
    fu["RFi_yr"] = fu["RFi_days"] / 365.25
    fu["DRFi_yr"] = fu["DRFi_days"] / 365.25
    fu["BCFi_yr"] = fu["BCFi_days"] / 365.25

    strata_outcomes = {}
    for sname in ["ALL_FOLLOWUP", "SOUND", "INSEMA_lowrisk", "Z0011_SENOMAC", "PRIME_II_strict66", "IMPORT_LOW_consensus", "LUMINA_external_pam50", "INELIGIBLE_ALL_BROAD"]:
        sub = fu if sname == "ALL_FOLLOWUP" else fu[fu_masks[sname]]
        os5, os5_lo, os5_hi = km_at(sub["OS_yr"], sub["OS_event"], 5.0)
        os8, os8_lo, os8_hi = km_at(sub["OS_yr"], sub["OS_event"], 8.0)
        rfi5, rfi5_lo, rfi5_hi = km_at(sub["RFi_yr"], sub["RFi_event"], 5.0)
        rfi8, rfi8_lo, rfi8_hi = km_at(sub["RFi_yr"], sub["RFi_event"], 8.0)
        drfi5, _, _ = km_at(sub["DRFi_yr"], sub["DRFi_event"], 5.0)
        bcfi5, _, _ = km_at(sub["BCFi_yr"], sub["BCFi_event"], 5.0)
        rfi_early = piecewise_rate(sub["RFi_yr"], sub["RFi_event"], 0.0, 5.0)
        rfi_late = piecewise_rate(sub["RFi_yr"], sub["RFi_event"], 5.0, 10.0)
        os_early = piecewise_rate(sub["OS_yr"], sub["OS_event"], 0.0, 5.0)
        os_late = piecewise_rate(sub["OS_yr"], sub["OS_event"], 5.0, 10.0)
        strata_outcomes[sname] = {
            "n": int(len(sub)),
            "pct_of_6660": round(100.0 * len(sub) / len(fu), 2),
            "os_5yr_pct": os5, "os_5yr_ci": [os5_lo, os5_hi],
            "os_8yr_pct": os8, "os_8yr_ci": [os8_lo, os8_hi],
            "rfi_5yr_pct": rfi5, "rfi_5yr_ci": [rfi5_lo, rfi5_hi],
            "rfi_8yr_pct": rfi8, "rfi_8yr_ci": [rfi8_lo, rfi8_hi],
            "drfi_5yr_pct": drfi5,
            "bcfi_5yr_pct": bcfi5,
            "rfi_rate_0_5_pct_yr": rfi_early,
            "rfi_rate_5_10_pct_yr": rfi_late,
            "os_death_rate_0_5_pct_yr": os_early,
            "os_death_rate_5_10_pct_yr": os_late,
        }

    scanb_out = {
        "n_assay_entries_total": n_rows_total,
        "n_unique_patients_total": n_unique_patients,
        "n_primary_followup_cohort": len(fu),
        "n_excluded_non_followup": n_rows_total - len(fu),
        "median_os_fu_yr": round(float(fu["OS_yr"].median()), 2),
        "max_os_fu_yr": round(float(fu["OS_yr"].max()), 2),
        "median_rfi_fu_yr": round(float(fu["RFi_yr"].median()), 2),
        "primary_followup_cascades": fu_casc,
        "sensitivity_7868_unique_tef_pct": {k: v["final_pct"] for k, v in dedup_casc.items()},
        "sensitivity_9206_raw_tef_pct": {k: v["final_pct"] for k, v in raw9206_casc.items()},
        "subpopulation_tef": subpop_tef,
        "strata_observed_outcomes": strata_outcomes,
    }
    return scanb_out, fu


def analyze_metabric() -> tuple[dict, pd.DataFrame]:
    mp = pd.read_csv(RAW_DIR / "validation" / "brca_metabric_clinical_patient.tsv", sep="\t", comment="#")
    ms = pd.read_csv(RAW_DIR / "validation" / "brca_metabric_clinical_sample.tsv", sep="\t", comment="#")
    mb = mp.merge(ms, on="PATIENT_ID", how="left")
    assert len(mb) == 2509 and mb["PATIENT_ID"].nunique() == 2509

    # Standardize variables
    mb["OS_yr"] = mb["OS_MONTHS"] / 12.0
    mb["RFS_yr"] = mb["RFS_MONTHS"] / 12.0
    mb["OS_ev"] = mb["OS_STATUS"].map({"1:DECEASED": 1, "0:LIVING": 0})
    mb["RFS_ev"] = mb["RFS_STATUS"].map({"1:Recurred": 1, "0:Not Recurred": 0})
    # Competing risk status for mortality: 0=Living/censored, 1=Died of Disease (BCSM), 2=Died of Other Causes (NBCM)
    mb["CR_DEATH_STATUS"] = mb["VITAL_STATUS"].map({"Living": 0, "Died of Disease": 1, "Died of Other Causes": 2})
    # First-event competing risk: 0=Alive & Recurrence-Free, 1=Recurrence/Breast-Cancer event, 2=Death of Other Causes without recurrence
    # For patients with RFS_ev==1 -> status 1 at RFS_yr; else if CR_DEATH_STATUS==2 -> status 2 at OS_yr; else status 0 at min(RFS_yr, OS_yr)
    cr_first_t = []
    cr_first_s = []
    for _, r in mb.iterrows():
        if pd.isna(r["CR_DEATH_STATUS"]) or pd.isna(r["OS_yr"]):
            cr_first_t.append(np.nan)
            cr_first_s.append(np.nan)
        elif r["RFS_ev"] == 1 and pd.notna(r["RFS_yr"]):
            cr_first_t.append(float(r["RFS_yr"]))
            cr_first_s.append(1)
        elif r["CR_DEATH_STATUS"] == 1:
            cr_first_t.append(float(r["OS_yr"]))
            cr_first_s.append(1)
        elif r["CR_DEATH_STATUS"] == 2:
            cr_first_t.append(float(r["OS_yr"]))
            cr_first_s.append(2)
        else:
            t_c = float(r["RFS_yr"]) if pd.notna(r["RFS_yr"]) else float(r["OS_yr"])
            cr_first_t.append(t_c)
            cr_first_s.append(0)
    mb["CR_FIRST_YR"] = cr_first_t
    mb["CR_FIRST_STATUS"] = cr_first_s

    # Subsets
    mb_surg = mb[mb["BREAST_SURGERY"].isin(["BREAST CONSERVING", "MASTECTOMY"])].copy()
    mb_bcs = mb[mb["BREAST_SURGERY"] == "BREAST CONSERVING"].copy()
    mb_cr = mb[mb["CR_DEATH_STATUS"].notna() & mb["OS_yr"].notna()].copy()

    def mb_cascades(d: pd.DataFrame, require_bcs: bool = False) -> tuple[dict, dict]:
        res = {}
        masks = {}
        bcs_cond = (d["BREAST_SURGERY"] == "BREAST CONSERVING") if require_bcs else pd.Series(True, index=d.index)

        # 1. SOUND: T<=20 mm, N0 (+ BCS if require_bcs)
        steps = [("Breast-conserving surgery", bcs_cond)] if require_bcs else []
        steps += [("Tumor size <=20 mm (T1)", d["TUMOR_SIZE"] <= 20.0), ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0)]
        c = cascade(d, steps)
        res["SOUND"] = {k: v for k, v in c.items() if k != "mask"}
        masks["SOUND"] = c["mask"]

        # 2. INSEMA: BCS (trial required BCS), T<=50 mm, N0
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [("Tumor size <=50 mm (T1-T2)", d["TUMOR_SIZE"] <= 50.0), ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0)]
        c = cascade(d, steps)
        res["INSEMA"] = {k: v for k, v in c.items() if k != "mask"}
        masks["INSEMA"] = c["mask"]

        # 3. ACOSOG Z0011 (exact 1-2 positive LNs!, T<=50 mm, BCS for strict Z0011)
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [("Tumor size <=50 mm (T1-T2)", d["TUMOR_SIZE"] <= 50.0), ("Exact 1-2 positive nodes", d["LYMPH_NODES_EXAMINED_POSITIVE"].isin([1, 2]))]
        c = cascade(d, steps)
        res["Z0011_exact1to2"] = {k: v for k, v in c.items() if k != "mask"}
        masks["Z0011_exact1to2"] = c["mask"]

        # 3b. SENOMAC (T1-T3, exact 1-2 positive LNs, BCS or Mastectomy)
        c_sen = cascade(d, [
            ("Exact 1-2 positive nodes (BCS or Mastectomy)", d["LYMPH_NODES_EXAMINED_POSITIVE"].isin([1, 2])),
        ])
        res["SENOMAC_exact1to2"] = {k: v for k, v in c_sen.items() if k != "mask"}
        masks["SENOMAC_exact1to2"] = c_sen["mask"]

        # 4. PRIME II: Age >=65, T<=30 mm, N0, ER+ (+ BCS)
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [
            ("Age >=65 yr", d["AGE_AT_DIAGNOSIS"] >= 65.0),
            ("Tumor size <=30 mm", d["TUMOR_SIZE"] <= 30.0),
            ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0),
            ("ER-positive", d["ER_STATUS"] == "Positive"),
        ]
        c = cascade(d, steps)
        res["PRIME_II"] = {k: v for k, v in c.items() if k != "mask"}
        masks["PRIME_II"] = c["mask"]

        # 4b. CALGB 9343: Age >=70, T<=20 mm, N0, ER+
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [
            ("Age >=70 yr", d["AGE_AT_DIAGNOSIS"] >= 70.0),
            ("Tumor size <=20 mm (T1)", d["TUMOR_SIZE"] <= 20.0),
            ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0),
            ("ER-positive", d["ER_STATUS"] == "Positive"),
        ]
        c = cascade(d, steps)
        res["CALGB_9343"] = {k: v for k, v in c.items() if k != "mask"}
        masks["CALGB_9343"] = c["mask"]

        # 5. IMPORT LOW / UK PBI Consensus: Age >=50, T<=30 mm, N0, ER+, HER2-, G1-2 (+ BCS)
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [
            ("Age >=50 yr", d["AGE_AT_DIAGNOSIS"] >= 50.0),
            ("Tumor size <=30 mm", d["TUMOR_SIZE"] <= 30.0),
            ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0),
            ("ER+/HER2-", (d["ER_STATUS"] == "Positive") & (d["HER2_STATUS"] == "Negative")),
            ("Grade 1-2", d["GRADE"].isin([1, 2])),
        ]
        c = cascade(d, steps)
        res["IMPORT_LOW_consensus"] = {k: v for k, v in c.items() if k != "mask"}
        masks["IMPORT_LOW_consensus"] = c["mask"]

        # 6. LUMINA [EXTERNAL SINGLE-ARM COMPARATOR ONLY]: Age >=55, T<=20 mm, N0, G1-2, ER+/PR+/HER2-, LumA
        steps = [("Breast-conserving surgery", d["BREAST_SURGERY"] == "BREAST CONSERVING")] if require_bcs else []
        steps += [
            ("Age >=55 yr", d["AGE_AT_DIAGNOSIS"] >= 55.0),
            ("Tumor size <=20 mm (T1)", d["TUMOR_SIZE"] <= 20.0),
            ("Node-negative (0 LN+)", d["LYMPH_NODES_EXAMINED_POSITIVE"] == 0),
            ("Grade 1-2", d["GRADE"].isin([1, 2])),
            ("ER+/PR+/HER2-", (d["ER_STATUS"] == "Positive") & (d["PR_STATUS"] == "Positive") & (d["HER2_STATUS"] == "Negative")),
            ("Luminal A (PAM50)", d["CLAUDIN_SUBTYPE"] == "LumA"),
        ]
        c = cascade(d, steps)
        res["LUMINA_external"] = {k: v for k, v in c.items() if k != "mask"}
        masks["LUMINA_external"] = c["mask"]

        # Stage IV is outside every early-breast de-escalation rule. Missing core fields stay incomplete.
        stage = pd.to_numeric(d["TUMOR_STAGE"], errors="coerce")
        stage_iv = stage.eq(4)
        stage_iv_removed = {}
        for key, mask in list(masks.items()):
            before = int(mask.sum())
            masks[key] = mask & ~stage_iv
            after = int(masks[key].sum())
            stage_iv_removed[key] = before - after
            res[key]["final_n"] = after
            res[key]["final_pct"] = round(100.0 * after / len(d), 2) if len(d) else 0.0
            res[key]["stage_iv_removed"] = before - after
        any_rct = (
            masks["SOUND"] | masks["INSEMA"] | masks["Z0011_exact1to2"] | masks["SENOMAC_exact1to2"]
            | masks["PRIME_II"] | masks["IMPORT_LOW_consensus"]
        )
        without_senomac = masks["SOUND"] | masks["INSEMA"] | masks["Z0011_exact1to2"] | masks["PRIME_II"] | masks["IMPORT_LOW_consensus"]
        senomac_only = masks["SENOMAC_exact1to2"] & ~without_senomac
        core_missing = (
            d["TUMOR_SIZE"].isna() | d["LYMPH_NODES_EXAMINED_POSITIVE"].isna()
            | d["ER_STATUS"].isna() | d["AGE_AT_DIAGNOSIS"].isna() | d["BREAST_SURGERY"].isna()
        )
        known_inelig = ~any_rct & ~core_missing & ~stage_iv.isna()
        # Stage IV with complete or incomplete covariates is known to be outside the trials.
        known_inelig = known_inelig | stage_iv
        known_inelig = known_inelig & ~any_rct
        incomplete = ~any_rct & ~known_inelig
        res["ANY_RCT_DEESC"] = {"final_n": int(any_rct.sum()), "final_pct": round(100.0 * any_rct.sum() / len(d), 2)}
        res["INELIGIBLE_ALL"] = {"final_n": int(known_inelig.sum()), "final_pct": round(100.0 * known_inelig.sum() / len(d), 2)}
        res["INCOMPLETE_COVARIATES"] = {"final_n": int(incomplete.sum()), "final_pct": round(100.0 * incomplete.sum() / len(d), 2)}
        res["SENOMAC_ONLY_ADDED_TO_UNION"] = {"final_n": int(senomac_only.sum()), "final_pct": round(100.0 * senomac_only.sum() / len(d), 2)}
        res["STAGE_IV_EXCLUDED"] = {"final_n": int(stage_iv.sum()), "final_pct": round(100.0 * stage_iv.sum() / len(d), 2)}
        masks["ANY_RCT_DEESC"] = any_rct
        masks["INELIGIBLE_ALL"] = known_inelig
        masks["INCOMPLETE_COVARIATES"] = incomplete
        return res, masks

    surg_all_casc, surg_all_masks = mb_cascades(mb_surg, require_bcs=False)
    surg_bcsreq_casc, surg_bcsreq_masks = mb_cascades(mb_surg, require_bcs=True)
    bcs_only_casc, _ = mb_cascades(mb_bcs, require_bcs=False)

    # Tag competing-risk cohort with eligibility indicators for R cmprsk script
    _, cr_masks = mb_cascades(mb_cr, require_bcs=False)
    _, cr_bcs_masks = mb_cascades(mb_cr, require_bcs=True)
    for k in ["SOUND", "INSEMA", "Z0011_exact1to2", "SENOMAC_exact1to2", "PRIME_II", "CALGB_9343", "IMPORT_LOW_consensus", "LUMINA_external", "ANY_RCT_DEESC", "INELIGIBLE_ALL"]:
        mb_cr[f"elig_{k}"] = cr_masks[k].astype(int)
        mb_cr[f"elig_bcs_{k}"] = cr_bcs_masks[k].astype(int)

    # Low-risk ER+/N0/T<=30mm age group indicator
    stage_num = pd.to_numeric(mb_cr["TUMOR_STAGE"], errors="coerce")
    mb_cr["lowrisk_er_n0_t30"] = (
        (mb_cr["ER_STATUS"] == "Positive")
        & (mb_cr["LYMPH_NODES_EXAMINED_POSITIVE"] == 0)
        & (mb_cr["TUMOR_SIZE"] <= 30.0)
        & ~stage_num.eq(4)
    ).astype(int)
    mb_cr["age_band"] = pd.cut(
        mb_cr["AGE_AT_DIAGNOSIS"],
        bins=[0, 50, 60, 65, 70, 75, 120],
        labels=["<50", "50-59", "60-64", "65-69", "70-74", ">=75"],
        right=False,
    )
    mb_cr.to_csv(RES_DIR / "metabric_competing_risk_analytic.csv", index=False)

    metabric_out = {
        "n_total": int(len(mb)),
        "n_with_documented_surgery": int(len(mb_surg)),
        "n_bcs": int(len(mb_bcs)),
        "n_mastectomy": int((mb["BREAST_SURGERY"] == "MASTECTOMY").sum()),
        "bcs_pct_of_documented": round(100.0 * len(mb_bcs) / len(mb_surg), 2),
        "n_complete_vital_status": int(len(mb_cr)),
        "n_living": int((mb_cr["CR_DEATH_STATUS"] == 0).sum()),
        "n_bcsm_deaths": int((mb_cr["CR_DEATH_STATUS"] == 1).sum()),
        "n_nbcm_competing_deaths": int((mb_cr["CR_DEATH_STATUS"] == 2).sum()),
        "median_os_fu_yr": round(float(mb_cr["OS_yr"].median()), 2),
        "max_os_fu_yr": round(float(mb_cr["OS_yr"].max()), 2),
        "cascades_all_documented_surgery_1955_clinicopath": surg_all_casc,
        "cascades_all_documented_surgery_1955_bcs_required": surg_bcsreq_casc,
        "cascades_bcs_only_785": bcs_only_casc,
    }
    return metabric_out, mb_cr


def main():
    scanb_out, _ = analyze_scanb()
    metabric_out, _ = analyze_metabric()
    combined = {"scanb": scanb_out, "metabric": metabric_out}
    (RES_DIR / "module4_realworld_tef.json").write_text(json.dumps(combined, indent=2), encoding="utf-8")

    print("=== MODULE 4 REAL-WORLD TEF% COMPLETE ===")
    print(f"SCAN-B: {scanb_out['n_assay_entries_total']:,} rows -> {scanb_out['n_unique_patients_total']:,} unique -> {scanb_out['n_primary_followup_cohort']:,} primary Follow-Up Cohort")
    for k, v in scanb_out["primary_followup_cascades"].items():
        print(f"  SCAN-B (N=6,660) {k:28s}: n={v['final_n']:4d} ({v['final_pct']:5.2f}%) | 7,868 sens={scanb_out['sensitivity_7868_unique_tef_pct'][k]:5.2f}%")
    print("\nSCAN-B Observed Outcomes (5-yr & 8-yr KM + 0-5 vs 5-10 yr RFi rate):")
    for k, v in scanb_out["strata_observed_outcomes"].items():
        r0 = v["rfi_rate_0_5_pct_yr"]["rate_pct_yr"]
        r1 = v["rfi_rate_5_10_pct_yr"]["rate_pct_yr"]
        print(f"  {k:24s} (n={v['n']:4d}): OS5={v['os_5yr_pct']}% OS8={v['os_8yr_pct']}% | RFi5={v['rfi_5yr_pct']}% RFi8={v['rfi_8yr_pct']}% | RFi rate 0-5={r0}%/yr vs 5-10={r1}%/yr")

    print(f"\nMETABRIC: {metabric_out['n_total']:,} total | {metabric_out['n_with_documented_surgery']:,} documented surgery ({metabric_out['n_bcs']} BCS / {metabric_out['n_mastectomy']} Mast) | {metabric_out['n_complete_vital_status']:,} vital status ({metabric_out['n_bcsm_deaths']} BCSM vs {metabric_out['n_nbcm_competing_deaths']} NBCM)")
    for k in ["SOUND", "INSEMA", "Z0011_exact1to2", "SENOMAC_exact1to2", "PRIME_II", "CALGB_9343", "IMPORT_LOW_consensus", "LUMINA_external", "ANY_RCT_DEESC"]:
        a = metabric_out["cascades_all_documented_surgery_1955_clinicopath"][k]
        b = metabric_out["cascades_all_documented_surgery_1955_bcs_required"][k]
        c = metabric_out["cascades_bcs_only_785"][k]
        print(f"  METABRIC {k:22s}: AllSurg(clin)={a['final_pct']:5.2f}% (n={a['final_n']:4d}) | AllSurg(BCS-req)={b['final_pct']:5.2f}% (n={b['final_n']:3d}) | BCS-only(785)={c['final_pct']:5.2f}% (n={c['final_n']:3d})")


if __name__ == "__main__":
    main()

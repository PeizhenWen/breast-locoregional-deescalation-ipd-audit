#!/usr/bin/env python3
"""
A08 v3.2 (G2B-15 / P3_C1_REBUILD) — Modules 1–3 Clean Re-Implementation
Strict zero-P0 biostatistical architecture:
  1. ZERO arbitrary effective-sample-size multipliers (no 0.85/0.70/0.65 SE fabrication).
  2. ZERO single-exponential CIF-inverted RMST (-log(1-F)/t purged completely).
  3. Verified-variance REML + modified HKSJ pooling strictly restricted to trials with
     exact published 95% CIs (or explicitly documented exact normal-scale 90%->95% CI
     conversions), independently cross-verified in R to <1e-6.
  4. Exact 23-RCT de-escalation durability map (3 strictly separated clinical tracks;
     11 native 10-year ARDs; 3 native 8-year ARDs; 9 monotonic paired 5->10-year
     delta_late point estimates + correlation-bounded intervals across rho in {0, 0.5, 0.8};
     explicit PRIME II non-monotonicity audit [1.3% -> 0.9% control]).
  5. Strict two-tier protocol-matched non-inferiority & durability audit:
     Tier 1 = Prespecified primary-horizon NI verdict & dual-margin scale calibration
              (strictly horizon-matched planned vs observed control rates, 8 trials;
              RAPID excluded from 5-yr deflation ratio because primary readout was 8 yr);
     Tier 2 = Separate 10-year durability/precision watch (explicitly NOT formal NI failure
              for trials like GEC-ESTRO and IMPORT LOW that passed 5-yr protocol NI).
  6. Nonparametric competing-risk RMTL = integral_0^tau F_k(t) dt (ACOSOG Z0011 open-access
     Table 3 5-timepoint integral + assumption-free monotone Fréchet/trapezoidal bounds for
     the 9 monotonic paired 5->10-yr RCTs; patient-level Aalen-Johansen METABRIC & KM
     SCAN-B RMTL computed in v32_02_r_verification_and_rmtl.R).
"""
from __future__ import annotations

import gzip
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
RES_DIR.mkdir(parents=True, exist_ok=True)

Z_95 = float(stats.norm.ppf(0.975))  # 1.959963984540054


def se_from_ci(lo: float, hi: float, conf: float = 0.95) -> float:
    z = float(stats.norm.ppf(0.5 + conf / 2.0))
    return max(1e-9, (hi - lo) / (2.0 * z))


def se_uncensored_binomial(p: float, n: int) -> float:
    """Strict uncensored binomial lower-bound SE (c_eff = 1.00, NO arbitrary multiplier).
    Used ONLY for non-pooled descriptive reference bounds in Supplementary Table S2
    when a trial did not publish an ARD 95% CI.
    """
    p_c = max(0.5 / n, min(1.0 - 0.5 / n, p))
    return math.sqrt(p_c * (1.0 - p_c) / float(n))


def reml_hksj_meta(y: np.ndarray, v: np.ndarray) -> dict:
    """Exact REML random-effects meta-analysis with modified HKSJ (Knapp-Hartung)
    CIs (q_mod = max(1, Q_reml / (k-1))) plus DerSimonian-Laird comparison.
    """
    y = np.asarray(y, dtype=float)
    v = np.asarray(v, dtype=float)
    k = int(len(y))
    if k == 0:
        return {}
    if k == 1:
        se = float(math.sqrt(v[0]))
        est = float(y[0])
        p = float(2.0 * stats.norm.sf(abs(est / se)))
        return {
            "k": 1,
            "reml_est": est,
            "reml_se": se,
            "reml_ci_lo": est - Z_95 * se,
            "reml_ci_hi": est + Z_95 * se,
            "reml_p": p,
            "tau2_reml": 0.0,
            "I2_reml": 0.0,
            "Q": 0.0,
            "Q_df": 0,
            "Q_p": 1.0,
            "hksj_q": 1.0,
            "hksj_se": se,
            "hksj_ci_lo": est - Z_95 * se,
            "hksj_ci_hi": est + Z_95 * se,
            "hksj_p": p,
            "dl_est": est,
            "dl_se": se,
            "dl_ci_lo": est - Z_95 * se,
            "dl_ci_hi": est + Z_95 * se,
            "tau2_dl": 0.0,
            "I2_dl": 0.0,
        }

    # Fixed-effect Q and DerSimonian-Laird tau2
    w_fe = 1.0 / v
    mu_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (y - mu_fe) ** 2))
    df = k - 1
    Q_p = float(stats.chi2.sf(Q, df))
    C = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2_dl = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2_dl = max(0.0, 100.0 * (Q - df) / Q) if Q > df else 0.0
    w_dl = 1.0 / (v + tau2_dl)
    dl_est = float(np.sum(w_dl * y) / np.sum(w_dl))
    dl_se = float(math.sqrt(1.0 / np.sum(w_dl)))

    # Exact REML profile log-likelihood maximization (tau2 >= 0)
    def neg_reml_ll(t2: float) -> float:
        w = 1.0 / (v + t2)
        sw = float(np.sum(w))
        mu = float(np.sum(w * y) / sw)
        return 0.5 * (float(np.sum(np.log(v + t2))) + math.log(sw) + float(np.sum(w * (y - mu) ** 2)))

    upper = max(10.0, float(np.var(y, ddof=1) * 50.0 + np.max(v) * 20.0))
    res = optimize.minimize_scalar(neg_reml_ll, bounds=(0.0, upper), method="bounded", options={"xatol": 1e-12})
    tau2_reml = float(res.x) if neg_reml_ll(float(res.x)) < neg_reml_ll(0.0) else 0.0
    if tau2_reml < 1e-11:
        tau2_reml = 0.0

    w_r = 1.0 / (v + tau2_reml)
    sw_r = float(np.sum(w_r))
    reml_est = float(np.sum(w_r * y) / sw_r)
    reml_se = float(math.sqrt(1.0 / sw_r))
    reml_p = float(2.0 * stats.norm.sf(abs(reml_est / reml_se)))

    # Typical within-study variance (Higgins & Thompson / metafor I2 for REML)
    s2_typ = float((k - 1) * np.sum(w_fe) / (np.sum(w_fe) ** 2 - np.sum(w_fe ** 2)))
    I2_reml = float(100.0 * tau2_reml / (tau2_reml + s2_typ)) if (tau2_reml + s2_typ) > 0 else 0.0

    # Modified Hartung-Knapp-Sidik-Jonkman (Röver-Knapp-Friede truncation q >= 1)
    q_raw = float(np.sum(w_r * (y - reml_est) ** 2) / df)
    q_mod = max(1.0, q_raw)
    hksj_se = float(math.sqrt(q_mod) * reml_se)
    t_crit = float(stats.t.ppf(0.975, df=df))
    hksj_p = float(2.0 * stats.t.sf(abs(reml_est / hksj_se), df=df))

    return {
        "k": k,
        "reml_est": reml_est,
        "reml_se": reml_se,
        "reml_ci_lo": reml_est - Z_95 * reml_se,
        "reml_ci_hi": reml_est + Z_95 * reml_se,
        "reml_p": reml_p,
        "tau2_reml": tau2_reml,
        "I2_reml": I2_reml,
        "Q": Q,
        "Q_df": df,
        "Q_p": Q_p,
        "hksj_q_raw": q_raw,
        "hksj_q": q_mod,
        "hksj_se": hksj_se,
        "hksj_ci_lo": reml_est - t_crit * hksj_se,
        "hksj_ci_hi": reml_est + t_crit * hksj_se,
        "hksj_p": hksj_p,
        "dl_est": dl_est,
        "dl_se": dl_se,
        "dl_ci_lo": dl_est - Z_95 * dl_se,
        "dl_ci_hi": dl_est + Z_95 * dl_se,
        "tau2_dl": tau2_dl,
        "I2_dl": I2_dl,
    }


def meta_hr_reml(hr_triples: list[tuple[float, float, float]]) -> tuple[dict, list[dict]]:
    """Verified-variance REML/HKSJ meta-analysis on log(HR)."""
    if not hr_triples:
        return {}, []
    ys, vs, raw_inputs = [], [], []
    for hr, lo, hi in hr_triples:
        y = math.log(hr)
        se = (math.log(hi) - math.log(lo)) / (2.0 * Z_95)
        ys.append(y)
        vs.append(se ** 2)
        raw_inputs.append({"yi": y, "vi": se ** 2})
    res = reml_hksj_meta(np.array(ys), np.array(vs))
    out = {
        "k": res["k"],
        "hr": round(math.exp(res["reml_est"]), 3),
        "reml_ci_lo": round(math.exp(res["reml_ci_lo"]), 3),
        "reml_ci_hi": round(math.exp(res["reml_ci_hi"]), 3),
        "reml_p": res["reml_p"],
        "hksj_ci_lo": round(math.exp(res["hksj_ci_lo"]), 3),
        "hksj_ci_hi": round(math.exp(res["hksj_ci_hi"]), 3),
        "hksj_p": res["hksj_p"],
        "I2_reml": round(res["I2_reml"], 1),
        "tau2_reml": round(res["tau2_reml"], 6),
        "Q": round(res["Q"], 3),
        "Q_p": res["Q_p"],
        "dl_hr": round(math.exp(res["dl_est"]), 3),
        "log_reml_est": res["reml_est"],
        "log_reml_se": res["reml_se"],
        "log_hksj_se": res["hksj_se"],
    }
    return out, raw_inputs


def build_verified_trials() -> list[dict]:
    """23 pure randomized surgical/RT de-escalation RCTs (exact registry N=49,459;
    published primary analyzed N=39,865; single-arm LUMINA NCT01791829 quarantined).
    Every published point estimate, published CI, and HR matches the verified primary
    clinical trial reports (CT.gov v2 + ISRCTN + PubMed/PMC).
    """
    return [
        # TRACK 1: AXILLARY SURGERY & POST-NST REGIONAL NODAL OMISSION (8 RCTs, reg N=23,427)
        {
            "trial_id": "NCT00003855", "trial_name": "ACOSOG Z0011",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Axillary SLN+ Omission",
            "reg_n": 605, "randomized_n": 891, "pub_itt_n": 891, "analysis_pop": "ITT", "n_deesc": 446, "n_ctrl": 445,
            "pmid_5yr": "21304082", "pmid_10yr": "28898379", "pmid_lrr_10yr": "27513155",
            "pub_year_latest": 2017, "med_fu_yr": 9.3, "mature_10yr": True,
            "deesc_arm": "SLND alone", "ctrl_arm": "ALND",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "Overall survival", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 1.30, "ni_abs_margin_pp": 5.0,
            "plan_ctrl_prim_pct": 20.0, "obs_ctrl_prim_pct": 8.2, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass (5-yr OS HR 0.79; 10-yr OS HR 0.85)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.79, "protocol_ep_hr_lo": 0.56, "protocol_ep_hr_hi": 1.11,
            "lrr_ep_name": "Locoregional recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 3.3, "lrr_5yr_ctrl": 4.0, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 5.3, "lrr_10yr_ctrl": 6.2, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 0.85, "lrr_hr_lo": 0.45, "lrr_hr_hi": 1.61,
            "os_5yr_deesc": 92.5, "os_5yr_ctrl": 91.8, "os_10yr_deesc": 86.3, "os_10yr_ctrl": 83.6,
            "os_hr": 0.85, "os_hr_lo": 0.62, "os_hr_hi": 1.16, "os_hr_class": "published",
            "dfs_hr": 0.85, "dfs_hr_lo": 0.62, "dfs_hr_hi": 1.17,
        },
        {
            "trial_id": "NCT00014612", "trial_name": "AMAROS",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Axillary SLN+ Omission",
            "reg_n": 4813, "randomized_n": 4806, "pub_itt_n": 1425, "analysis_pop": "SLN+ ITT", "n_deesc": 681, "n_ctrl": 744,
            "pmid_5yr": "25439688", "pmid_10yr": "36383926", "pmid_lrr_10yr": "36383926",
            "pub_year_latest": 2023, "med_fu_yr": 10.0, "mature_10yr": True,
            "deesc_arm": "Axillary RT", "ctrl_arm": "ALND",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year axillary recurrence", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 2.00, "ni_abs_margin_pp": 2.0,
            "plan_ctrl_prim_pct": 2.0, "obs_ctrl_prim_pct": 0.43, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": False,
            "protocol_ni_verdict": "Split: 5-yr abs met (1.19% vs 0.43%); 5-yr HR underpowered (1-sided 95% CI 0.00-5.27)", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": None, "protocol_ep_hr_lo": 0.00, "protocol_ep_hr_hi": 5.27,  # Donker 2014 5-yr underpowered 1-sided 95% CI
            "lrr_ep_name": "Axillary recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 1.19, "lrr_5yr_ctrl": 0.43, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 1.82, "lrr_10yr_ctrl": 0.93, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.71, "lrr_hr_lo": 0.67, "lrr_hr_hi": 4.39,  # Bartels 2023 10-yr HR
            "os_5yr_deesc": 92.5, "os_5yr_ctrl": 93.3, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 1.17, "os_hr_lo": 0.89, "os_hr_hi": 1.52, "os_hr_class": "published",
            "dfs_hr": 1.19, "dfs_hr_lo": 0.97, "dfs_hr_hi": 1.46,
        },
        {
            "trial_id": "NCT00072293", "trial_name": "IBCSG 23-01",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Axillary SLN+ Omission",
            "reg_n": 931, "randomized_n": 934, "pub_itt_n": 931, "analysis_pop": "mITT", "n_deesc": 467, "n_ctrl": 464,
            "pmid_5yr": "23491275", "pmid_10yr": "30196031", "pmid_lrr_10yr": "30196031",
            "pub_year_latest": 2018, "med_fu_yr": 9.7, "mature_10yr": True,
            "deesc_arm": "No ALND (micromet)", "ctrl_arm": "ALND",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "Disease-free survival", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "HR", "ni_hr_margin": 1.25, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": 30.0, "obs_ctrl_prim_pct": 15.6, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": None, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass (5-yr DFS HR 0.78; 10-yr DFS HR 0.85)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.78, "protocol_ep_hr_lo": 0.55, "protocol_ep_hr_hi": 1.11,
            "lrr_ep_name": "Locoregional recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 2.78, "lrr_5yr_ctrl": 2.37, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.18, "lrr_hr_lo": 0.53, "lrr_hr_hi": 2.63,
            "os_5yr_deesc": 97.5, "os_5yr_ctrl": 97.6, "os_10yr_deesc": 90.8, "os_10yr_ctrl": 88.2,
            "os_hr": 0.78, "os_hr_lo": 0.53, "os_hr_hi": 1.14, "os_hr_class": "published",  # Galimberti 2018 10-yr published OS HR
            "dfs_hr": 0.85, "dfs_hr_lo": 0.65, "dfs_hr_hi": 1.11,
        },
        {
            "trial_id": "NCT02240472", "trial_name": "SENOMAC",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Axillary SLN+ Omission",
            "reg_n": 2766, "randomized_n": 2766, "pub_itt_n": 2540, "analysis_pop": "Per-protocol", "n_deesc": 1335, "n_ctrl": 1205,
            "pmid_5yr": "38598571", "pmid_10yr": None, "pmid_lrr_10yr": None,
            "pub_year_latest": 2024, "med_fu_yr": 3.9, "mature_10yr": False,
            "deesc_arm": "SLNB only", "ctrl_arm": "Completion ALND",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "Recurrence-free survival (5-yr interim)", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "HR", "ni_hr_margin": 1.44, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 11.3, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.89, "protocol_ep_hr_lo": 0.66, "protocol_ep_hr_hi": 1.19,
            "lrr_ep_name": None, "lrr_hr_horizon_yr": None, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": None, "lrr_hr_lo": None, "lrr_hr_hi": None,
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": 0.89, "dfs_hr_lo": 0.66, "dfs_hr_hi": 1.19,
        },
        {
            "trial_id": "NCT02167490", "trial_name": "SOUND",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "No Axillary Surgery (cN0)",
            "reg_n": 1560, "randomized_n": 1463, "pub_itt_n": 1405, "analysis_pop": "mITT", "n_deesc": 697, "n_ctrl": 708,
            "pmid_5yr": "37733364", "pmid_10yr": None, "pmid_lrr_10yr": None,
            "pub_year_latest": 2023, "med_fu_yr": 5.7, "mature_10yr": False,
            "deesc_arm": "No axillary surgery", "ctrl_arm": "SLNB",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year DDFS", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 1.74, "ni_abs_margin_pp": 2.5,
            "plan_ctrl_prim_pct": 3.5, "obs_ctrl_prim_pct": 2.3, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.84, "protocol_ep_hr_lo": 0.45, "protocol_ep_hr_hi": 1.54,
            "lrr_ep_name": "Locoregional recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 5.0,
            "lrr_5yr_deesc": 1.58, "lrr_5yr_ctrl": 1.69, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 0.93, "lrr_hr_lo": 0.41, "lrr_hr_hi": 2.11,
            "os_5yr_deesc": 98.4, "os_5yr_ctrl": 98.2, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 0.87, "os_hr_lo": 0.46, "os_hr_hi": 1.63, "os_hr_class": "count_derived",  # 18 vs 21 deaths; no primary Cox OS HR
            "dfs_hr": 0.84, "dfs_hr_lo": 0.40, "dfs_hr_hi": 1.74,  # 90% CI 0.45-1.54 -> 95% CI
        },
        {
            "trial_id": "NCT02466737", "trial_name": "INSEMA",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "No Axillary Surgery (cN0)",
            "reg_n": 5505, "randomized_n": 5502, "pub_itt_n": 4858, "analysis_pop": "Per-protocol", "n_deesc": 962, "n_ctrl": 3896,
            "pmid_5yr": "39665649", "pmid_10yr": None, "pmid_lrr_10yr": None,
            "pub_year_latest": 2025, "med_fu_yr": 6.1, "mature_10yr": False,
            "deesc_arm": "No axillary surgery", "ctrl_arm": "SLNB",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year iDFS", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "HR", "ni_hr_margin": 1.271, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 8.3, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.91, "protocol_ep_hr_lo": 0.73, "protocol_ep_hr_hi": 1.14,
            "lrr_ep_name": "Axillary recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": 1.0, "lrr_5yr_ctrl": 0.3, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 3.35, "lrr_hr_lo": 1.44, "lrr_hr_hi": 7.77,
            "os_5yr_deesc": 98.6, "os_5yr_ctrl": 97.6, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": 0.91, "dfs_hr_lo": 0.73, "dfs_hr_hi": 1.14,
        },
        {
            "trial_id": "NCT00003830", "trial_name": "NSABP B-32",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Axillary SLN- Omission",
            "reg_n": 5611, "randomized_n": 5611, "pub_itt_n": 3986, "analysis_pop": "SLN- primary", "n_deesc": 2011, "n_ctrl": 1975,
            "pmid_5yr": "20863759", "pmid_10yr": "20863759", "pmid_lrr_10yr": "20863759",
            "pub_year_latest": 2010, "med_fu_yr": 8.0, "mature_10yr": True,
            "deesc_arm": "SLN resection alone (SLN-)", "ctrl_arm": "SLN + ALND",
            "design_type": "Equivalence/Superiority", "formal_oncologic_ni": False, "primary_ep": "Overall survival", "ni_primary_horizon_yr": 8.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 8.2, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Equivalent (no OS diff)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 1.20, "protocol_ep_hr_lo": 0.96, "protocol_ep_hr_hi": 1.50,
            "lrr_ep_name": "Regional node recurrence (8-yr)", "lrr_hr_horizon_yr": 8.0, "os_hr_horizon_yr": 8.0,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 0.70, "lrr_10yr_ctrl": 0.41, "lrr_10yr_t": 8.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.72, "lrr_hr_lo": 0.72, "lrr_hr_hi": 4.10,
            "os_5yr_deesc": 95.0, "os_5yr_ctrl": 96.4, "os_8yr_deesc": 90.3, "os_8yr_ctrl": 91.8, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 1.20, "os_hr_lo": 0.96, "os_hr_hi": 1.50, "os_hr_class": "published",
            "dfs_hr": 1.05, "dfs_hr_lo": 0.90, "dfs_hr_hi": 1.22,
        },
        {
            "trial_id": "NCT01872975", "trial_name": "NSABP B-51/RTOG 1304",
            "track": "Track 1", "track_label": "Axillary/Post-NST Omission", "subgroup": "Post-NST ypN0 RNI Omission",
            "reg_n": 1636, "randomized_n": 1641, "pub_itt_n": 1556, "analysis_pop": "Eligible ITT", "n_deesc": 784, "n_ctrl": 772,
            "pmid_5yr": "40466065", "pmid_10yr": None, "pmid_lrr_10yr": None,
            "pub_year_latest": 2025, "med_fu_yr": 5.0, "mature_10yr": False,
            "deesc_arm": "No RNI (ypN0)", "ctrl_arm": "Regional nodal RT",
            "design_type": "Superiority (negative -> omission)", "formal_oncologic_ni": False, "primary_ep": "5-year IBCRFI", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 7.3, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "No RNI benefit (P=0.51)", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 1.14, "protocol_ep_hr_lo": 0.78, "protocol_ep_hr_hi": 1.67,
            "lrr_ep_name": "Locoregional recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 5.0,
            "lrr_5yr_deesc": 1.40, "lrr_5yr_ctrl": 0.78, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.75, "lrr_hr_lo": 0.65, "lrr_hr_hi": 4.76,  # exact inverse of RNI vs No RNI 0.57 (0.21-1.54)
            "os_5yr_deesc": 94.0, "os_5yr_ctrl": 93.6, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 0.89, "os_hr_lo": 0.60, "os_hr_hi": 1.33, "os_hr_class": "published",  # inverse of RNI vs No RNI 1.12 (0.75-1.68)
            "dfs_hr": 1.14, "dfs_hr_lo": 0.78, "dfs_hr_hi": 1.67,
        },
        # TRACK 2: RANDOMIZED RADIOTHERAPY OMISSION AFTER BCS (5 RCTs)
        {
            "trial_id": "ISRCTN95889329", "trial_name": "PRIME II",
            "track": "Track 2", "track_label": "Randomized RT Omission", "subgroup": "Older ER+ RT Omission",
            "reg_n": 1326, "randomized_n": 1326, "pub_itt_n": 1326, "analysis_pop": "ITT", "n_deesc": 668, "n_ctrl": 658,
            "pmid_5yr": "25637340", "pmid_10yr": "36791159", "pmid_lrr_10yr": "36791159",
            "pub_year_latest": 2023, "med_fu_yr": 9.1, "mature_10yr": True,
            "deesc_arm": "Endocrine alone (No RT)", "ctrl_arm": "WBI + Endocrine",
            "design_type": "Superiority (RT omission)", "formal_oncologic_ni": False, "primary_ep": "Ipsilateral breast recurrence", "ni_primary_horizon_yr": 10.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 0.9, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Higher IBTR, equal OS", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 10.4, "protocol_ep_hr_lo": 4.1, "protocol_ep_hr_hi": 26.1,
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 4.1, "lrr_5yr_ctrl": 1.3, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 9.5, "lrr_10yr_ctrl": 0.9, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 10.4, "lrr_hr_lo": 4.1, "lrr_hr_hi": 26.1,
            "os_5yr_deesc": 93.9, "os_5yr_ctrl": 93.9, "os_10yr_deesc": 80.8, "os_10yr_ctrl": 80.7,
            "os_hr": 1.00, "os_hr_lo": 0.77, "os_hr_hi": 1.30, "os_hr_class": "count_derived",  # NEJM 2023 published 10-yr OS % (80.8% vs 80.7%), not Cox HR
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "CALGB-9343", "trial_name": "CALGB 9343",
            "track": "Track 2", "track_label": "Randomized RT Omission", "subgroup": "Older ER+ RT Omission",
            "reg_n": 636, "randomized_n": 636, "pub_itt_n": 636, "analysis_pop": "ITT", "n_deesc": 319, "n_ctrl": 317,
            "pmid_5yr": "15342805", "pmid_10yr": "23690420", "pmid_lrr_10yr": "23690420",
            "pub_year_latest": 2013, "med_fu_yr": 12.6, "mature_10yr": True,
            "deesc_arm": "Tamoxifen alone (No RT)", "ctrl_arm": "WBI + Tamoxifen",
            "design_type": "Superiority (RT omission)", "formal_oncologic_ni": False, "primary_ep": "Locoregional recurrence", "ni_primary_horizon_yr": 10.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 2.0, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Higher LRR, similar OS", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": round(1.0 / 0.18, 4), "protocol_ep_hr_lo": round(1.0 / 0.42, 4), "protocol_ep_hr_hi": round(1.0 / 0.07, 4),
            "lrr_ep_name": "Locoregional recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 4.0, "lrr_5yr_ctrl": 1.0, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 10.0, "lrr_10yr_ctrl": 2.0, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": round(1.0 / 0.18, 4), "lrr_hr_lo": round(1.0 / 0.42, 4), "lrr_hr_hi": round(1.0 / 0.07, 4),  # Hughes 2013 JCO (PMC3691356) exact inverse of TamRT vs Tam LRR HR 0.18 (0.07-0.42)
            "os_5yr_deesc": 86.0, "os_5yr_ctrl": 87.0, "os_10yr_deesc": 66.0, "os_10yr_ctrl": 67.0,
            "os_hr": round(1.0 / 0.95, 4), "os_hr_lo": round(1.0 / 1.18, 4), "os_hr_hi": round(1.0 / 0.77, 4), "os_hr_class": "published",  # Hughes 2013 JCO (PMC3691356) exact inverse of TamRT vs Tam OS HR 0.95 (0.77-1.18)
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "Fyles-Toronto", "trial_name": "Fyles/Toronto",
            "track": "Track 2", "track_label": "Randomized RT Omission", "subgroup": "Older ER+ RT Omission",
            "reg_n": 769, "randomized_n": 769, "pub_itt_n": 769, "analysis_pop": "ITT", "n_deesc": 383, "n_ctrl": 386,
            "pmid_5yr": "15342804", "pmid_10yr": "25964246", "pmid_lrr_10yr": "15342804",
            "pub_year_latest": 2004, "med_fu_yr": 5.6, "mature_10yr": False,
            "deesc_arm": "Tamoxifen alone (No RT)", "ctrl_arm": "WBI + Tamoxifen",
            "design_type": "Superiority (RT omission)", "formal_oncologic_ni": False, "primary_ep": "Ipsilateral breast recurrence", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 0.6, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Higher IBTR, equal OS", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 8.30, "protocol_ep_hr_lo": 3.30, "protocol_ep_hr_hi": 21.20,
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": 7.7, "lrr_5yr_ctrl": 0.6, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 8.30, "lrr_hr_lo": 3.30, "lrr_hr_hi": 21.20,
            "os_5yr_deesc": 93.2, "os_5yr_ctrl": 92.8, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "BASO-II", "trial_name": "BASO II",
            "track": "Track 2", "track_label": "Randomized RT Omission", "subgroup": "Low-Risk RT Omission",
            "reg_n": 1135, "randomized_n": 1135, "pub_itt_n": 1135, "analysis_pop": "2x2 ITT", "n_deesc": 568, "n_ctrl": 567,
            "pmid_5yr": "23523089", "pmid_10yr": "23523089", "pmid_lrr_10yr": "23523089",
            "pub_year_latest": 2013, "med_fu_yr": 10.0, "mature_10yr": True,
            "deesc_arm": "No RT (2x2 factorial)", "ctrl_arm": "WBI (2x2 factorial)",
            "design_type": "Superiority (2x2 factorial)", "formal_oncologic_ni": False, "primary_ep": "Local recurrence", "ni_primary_horizon_yr": 10.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": None, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Higher LR (HR 2.70), 96% 10-yr BCSS", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 2.70, "protocol_ep_hr_lo": 1.64, "protocol_ep_hr_hi": 4.55,
            "lrr_ep_name": "Local recurrence (2x2 ITT annualized: 1.9% WLE, 0.7% RT, 0.8% Tam, 0% both)", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_annualized_note": "2x2 ITT: 1.9%/yr WLE alone, 0.7%/yr RT, 0.8%/yr Tam, 0.0%/yr both (excluded from ARD pools)",
            "lrr_hr": 2.70, "lrr_hr_lo": 1.64, "lrr_hr_hi": 4.55,  # exact inverse of published RT vs No-RT HR 0.37 (0.22-0.61)
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None, "bcss_10yr_note": "96% vs 96% BCSS",
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NSABP-B21", "trial_name": "NSABP B-21",
            "track": "Track 2", "track_label": "Randomized RT Omission", "subgroup": "Small <=1cm RT Omission",
            "reg_n": 1009, "randomized_n": 1009, "pub_itt_n": 673, "analysis_pop": "2-arm Tam vs RT+Tam", "n_deesc": 336, "n_ctrl": 337,
            "pmid_5yr": "12377957", "pmid_10yr": "12377957", "pmid_lrr_10yr": "12377957",
            "pub_year_latest": 2002, "med_fu_yr": 8.0, "mature_10yr": True,
            "deesc_arm": "Tamoxifen alone (No RT)", "ctrl_arm": "WBI + Tamoxifen",
            "design_type": "Superiority (3-arm)", "formal_oncologic_ni": False, "primary_ep": "8-year IBTR", "ni_primary_horizon_yr": 8.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 2.8, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Higher IBTR (81% RRR), equal 8-yr OS", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 5.26, "protocol_ep_hr_lo": 2.65, "protocol_ep_hr_hi": 10.45,
            "lrr_ep_name": "Ipsilateral breast recurrence (8-yr)", "lrr_hr_horizon_yr": 8.0, "os_hr_horizon_yr": 8.0,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 16.5, "lrr_10yr_ctrl": 2.8, "lrr_10yr_t": 8.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 5.26, "lrr_hr_lo": 2.65, "lrr_hr_hi": 10.45,
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_8yr_deesc": 93.0, "os_8yr_ctrl": 93.0, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 1.00, "os_hr_lo": 0.56, "os_hr_hi": 1.78, "os_hr_class": "count_derived",  # JCO 2002 published 8-yr OS 93% vs 93%
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        # TRACK 3: PARTIAL-BREAST, IORT, & HYPOFRACTIONATED RT (10 RCTs)
        {
            "trial_id": "NCT00103181", "trial_name": "NSABP B-39/RTOG 0413",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 4216, "randomized_n": 4216, "pub_itt_n": 4125, "analysis_pop": "Evaluable ITT", "n_deesc": 2089, "n_ctrl": 2036,
            "pmid_5yr": "31813636", "pmid_10yr": "31813636", "pmid_lrr_10yr": "31813636",
            "pub_year_latest": 2019, "med_fu_yr": 10.2, "mature_10yr": True,
            "deesc_arm": "APBI (3D-CRT/brachy)", "ctrl_arm": "WBI (50 Gy/25f)",
            "design_type": "Equivalence", "formal_oncologic_ni": True, "primary_ep": "10-year IBTR", "ni_primary_horizon_yr": 10.0,
            "ni_margin_type": "HR", "ni_hr_margin": 1.50, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": 4.3, "obs_ctrl_prim_pct": 3.9, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": None, "primary_hr_test_met": False,
            "protocol_ni_verdict": "Fail (10-yr HR 90% CI UL 1.58 > 1.50)", "protocol_ni_passed_at_primary_horizon": False,
            "protocol_ep_hr": 1.22, "protocol_ep_hr_lo": 0.94, "protocol_ep_hr_hi": 1.58,
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 4.6, "lrr_10yr_ctrl": 3.9, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.22, "lrr_hr_lo": 0.90, "lrr_hr_hi": 1.66,  # exact normal-scale conversion of 90% CI 0.94-1.58
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": 90.6, "os_10yr_ctrl": 91.3,
            "os_hr": 1.08, "os_hr_lo": 0.88, "os_hr_hi": 1.33, "os_hr_class": "published",
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT00282035", "trial_name": "RAPID",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 2135, "randomized_n": 2135, "pub_itt_n": 2135, "analysis_pop": "ITT", "n_deesc": 1070, "n_ctrl": 1065,
            "pmid_5yr": "31813635", "pmid_10yr": "31813635", "pmid_lrr_10yr": "31813635",
            "pub_year_latest": 2019, "med_fu_yr": 8.6, "mature_10yr": True,
            "deesc_arm": "3D-CRT APBI (38.5 Gy/10f BID)", "ctrl_arm": "WBI (42.5-50 Gy)",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "8-year IBTR", "ni_primary_horizon_yr": 8.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 2.02, "ni_abs_margin_pp": 1.5,
            "plan_ctrl_prim_pct": 1.5, "obs_ctrl_prim_pct": 2.8, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": True, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass (excess late cosmetic toxicity)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 1.27, "protocol_ep_hr_lo": 0.84, "protocol_ep_hr_hi": 1.91,
            "lrr_ep_name": "Ipsilateral breast recurrence (8-yr)", "lrr_hr_horizon_yr": 8.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 3.0, "lrr_10yr_ctrl": 2.8, "lrr_10yr_t": 8.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.27, "lrr_hr_lo": 0.78, "lrr_hr_hi": 2.07,  # 90% CI 0.84-1.91 -> 95% CI
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT00402519", "trial_name": "GEC-ESTRO",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 1300, "randomized_n": 1328, "pub_itt_n": 1184, "analysis_pop": "As-treated", "n_deesc": 633, "n_ctrl": 551,
            "pmid_5yr": "26494415", "pmid_10yr": "36738756", "pmid_lrr_10yr": "36738756",
            "pub_year_latest": 2023, "med_fu_yr": 10.4, "mature_10yr": True,
            "deesc_arm": "Brachytherapy APBI", "ctrl_arm": "WBI + boost",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year local recurrence", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Abs", "ni_hr_margin": None, "ni_abs_margin_pp": 3.0,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 0.92, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": True, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Pass at 5 yr (10-yr durability watch: UL +3.87 pp)",
            "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": None, "protocol_ep_hr_lo": None, "protocol_ep_hr_hi": None,
            "lrr_ep_name": "Ipsilateral local recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": 1.44, "lrr_5yr_ctrl": 0.92, "lrr_5yr_ard_ci": (-0.72, 1.75),
            "lrr_10yr_deesc": 3.51, "lrr_10yr_ctrl": 1.58, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": (-0.018, 3.87),
            "lrr_hr": 2.24, "lrr_hr_lo": 0.98, "lrr_hr_hi": 5.13,  # rate-derived Wald approximation (NOT published Cox HR)
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT00892814", "trial_name": "DBCG PBI",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 882, "randomized_n": 882, "pub_itt_n": 865, "analysis_pop": "Evaluable ITT", "n_deesc": 431, "n_ctrl": 434,
            "pmid_5yr": "35930754", "pmid_10yr": None, "pmid_lrr_10yr": None,
            "pub_year_latest": 2022, "med_fu_yr": 7.6, "mature_10yr": False,
            "deesc_arm": "EBRT PBI (40 Gy/15f)", "ctrl_arm": "WBI (40 Gy/15f)",
            "design_type": "Morbidity primary (grade 2-3 induration)", "formal_oncologic_ni": False, "primary_ep": "3-yr grade 2-3 induration", "ni_primary_horizon_yr": 3.0,
            "ni_margin_type": "Morbidity", "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": None, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Toxicity endpoint met (induration 5.1% vs 9.7%)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": None, "protocol_ep_hr_lo": None, "protocol_ep_hr_hi": None,
            "lrr_ep_name": "Locoregional recurrence (7.6-yr crude 10/431 vs 6/434)", "lrr_hr_horizon_yr": 7.6, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": None, "lrr_5yr_ctrl": None, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.68, "lrr_hr_lo": 0.61, "lrr_hr_hi": 4.62,  # count-derived
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT02104895", "trial_name": "APBI-IMRT-Florence",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 520, "randomized_n": 520, "pub_itt_n": 520, "analysis_pop": "ITT", "n_deesc": 260, "n_ctrl": 260,
            "pmid_5yr": "25605582", "pmid_10yr": "32840419", "pmid_lrr_10yr": "32840419",
            "pub_year_latest": 2020, "med_fu_yr": 10.7, "mature_10yr": True,
            "deesc_arm": "IMRT APBI (30 Gy/5f)", "ctrl_arm": "WBI (50+10 Gy)",
            "design_type": "Two-sided comparison (no formal numeric NI margin)", "formal_oncologic_ni": False, "primary_ep": "5-year IBTR", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 1.5, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "No IBTR difference, lower toxicity", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 1.56, "protocol_ep_hr_lo": 0.55, "protocol_ep_hr_hi": 4.37,
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 10.0,
            "lrr_5yr_deesc": 1.5, "lrr_5yr_ctrl": 1.5, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 3.7, "lrr_10yr_ctrl": 2.5, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 1.56, "lrr_hr_lo": 0.55, "lrr_hr_hi": 4.37,
            "os_5yr_deesc": 99.4, "os_5yr_ctrl": 96.6, "os_10yr_deesc": 91.9, "os_10yr_ctrl": 91.9,
            "os_hr": 0.95, "os_hr_lo": 0.50, "os_hr_hi": 1.79, "os_hr_class": "published",
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT00156052", "trial_name": "OCOG Hypofractionation",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 1234, "randomized_n": 1234, "pub_itt_n": 1234, "analysis_pop": "ITT", "n_deesc": 622, "n_ctrl": 612,
            "pmid_5yr": "12165639", "pmid_10yr": "20147717", "pmid_lrr_10yr": "20147717",
            "pub_year_latest": 2010, "med_fu_yr": 12.0, "mature_10yr": True,
            "deesc_arm": "Hypo WBI (42.5 Gy/16f)", "ctrl_arm": "Standard WBI (50 Gy/25f)",
            "design_type": "Two-sided equivalence/CI (no formal numeric NI margin)", "formal_oncologic_ni": False, "primary_ep": "Local breast recurrence", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": None, "ni_hr_margin": None, "ni_abs_margin_pp": None,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 3.2, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Non-inferior by 10-yr ARD CI (-3.5 to +2.5 pp)", "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": 0.92, "protocol_ep_hr_lo": 0.60, "protocol_ep_hr_hi": 1.41,
            "lrr_ep_name": "Local breast recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": None,
            "lrr_5yr_deesc": 2.8, "lrr_5yr_ctrl": 3.2, "lrr_5yr_ard_ci": (-2.4, 1.5),
            "lrr_10yr_deesc": 6.2, "lrr_10yr_ctrl": 6.7, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": (-3.5, 2.5),
            "lrr_hr": 0.92, "lrr_hr_lo": 0.60, "lrr_hr_hi": 1.41,
            "os_5yr_deesc": None, "os_5yr_ctrl": None, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": None, "os_hr_lo": None, "os_hr_hi": None, "os_hr_class": None,
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "ISRCTN19906132", "trial_name": "FAST-Forward",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 4096, "randomized_n": 4096, "pub_itt_n": 2729, "analysis_pop": "26 Gy vs 40 Gy pairwise ITT", "n_deesc": 1368, "n_ctrl": 1361,
            "pmid_5yr": "32580883", "pmid_10yr": "42134381", "pmid_lrr_10yr": "42134381",
            "pub_year_latest": 2026, "med_fu_yr": 10.1, "mature_10yr": True,
            "deesc_arm": "Ultra-hypo WBI (26 Gy/5f)", "ctrl_arm": "Moderate hypo WBI (40 Gy/15f)",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year IBTR", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 1.81, "ni_abs_margin_pp": 1.6,
            "plan_ctrl_prim_pct": 2.0, "obs_ctrl_prim_pct": 2.1, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass (confirmed at 10 yr)", "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.67, "protocol_ep_hr_lo": 0.38, "protocol_ep_hr_hi": 1.16,
            "lrr_ep_name": "Ipsilateral breast relapse", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 5.0,
            "lrr_5yr_deesc": 1.4, "lrr_5yr_ctrl": 2.1, "lrr_5yr_ard_ci": (-1.3, 0.3),
            "lrr_10yr_deesc": 2.1, "lrr_10yr_ctrl": 3.6, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 0.67, "lrr_hr_lo": 0.38, "lrr_hr_hi": 1.16,  # published 5-yr protocol primary HR (10-yr update HR 0.62)
            "os_5yr_deesc": 94.4, "os_5yr_ctrl": 94.6, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 0.96, "os_hr_lo": 0.72, "os_hr_hi": 1.28, "os_hr_class": "published",
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "ISRCTN12852634", "trial_name": "IMPORT LOW",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3A: EBRT/Brachy PBI & Hypo WBI",
            "reg_n": 2018, "randomized_n": 2018, "pub_itt_n": 1343, "analysis_pop": "PBI vs WBI pairwise ITT", "n_deesc": 669, "n_ctrl": 674,
            "pmid_5yr": "28779963", "pmid_10yr": "40516558", "pmid_lrr_10yr": "40516558",
            "pub_year_latest": 2025, "med_fu_yr": 10.0, "mature_10yr": True,
            "deesc_arm": "Partial-breast IMRT (40 Gy/15f)", "ctrl_arm": "Whole-breast IMRT (40 Gy/15f)",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year IBTR", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Both (HR + Abs)", "ni_hr_margin": 2.03, "ni_abs_margin_pp": 2.5,
            "plan_ctrl_prim_pct": 2.5, "obs_ctrl_prim_pct": 1.1, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": True,
            "protocol_ni_verdict": "Pass at 5 yr (10-yr precision watch: +0.16 pp, UL +2.89 pp)",
            "protocol_ni_passed_at_primary_horizon": True,
            "protocol_ep_hr": 0.65, "protocol_ep_hr_lo": 0.23, "protocol_ep_hr_hi": 1.84,
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 5.0,
            "lrr_5yr_deesc": 0.5, "lrr_5yr_ctrl": 1.1, "ard5_published_pp": -0.38, "lrr_5yr_ard_ci": (-0.84, 0.90),  # Coles 2017 Lancet exact published 5-yr ARD
            "lrr_10yr_deesc": 3.0, "lrr_10yr_ctrl": 2.8, "ard10_published_pp": 0.16, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": (-1.28, 2.89),  # Kirby 2025 Lancet Oncol exact published 10-yr ARD
            "lrr_hr": 0.65, "lrr_hr_lo": 0.23, "lrr_hr_hi": 1.84,  # published 5-yr protocol primary HR
            "os_5yr_deesc": 96.3, "os_5yr_ctrl": 95.0, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 0.91, "os_hr_lo": 0.58, "os_hr_hi": 1.42, "os_hr_class": "published",
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
        {
            "trial_id": "NCT00983684", "trial_name": "TARGIT-A",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3B: Single-Dose IORT",
            "reg_n": 3451, "randomized_n": 3451, "pub_itt_n": 2298, "analysis_pop": "Prepathology stratum (overall N=3,451: 3.3% vs 1.3%)", "n_deesc": 1140, "n_ctrl": 1158,
            "pmid_5yr": "24224997", "pmid_10yr": "32816842", "pmid_lrr_10yr": "32816842",
            "pub_year_latest": 2020, "med_fu_yr": 8.6, "mature_10yr": False,
            "deesc_arm": "TARGIT-IORT (risk-adapted)", "ctrl_arm": "WBI (EBRT)",
            "design_type": "Non-inferiority", "formal_oncologic_ni": True, "primary_ep": "5-year local recurrence", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Abs", "ni_hr_margin": None, "ni_abs_margin_pp": 2.5,
            "plan_ctrl_prim_pct": None, "obs_ctrl_prim_pct": 0.95, "plan_obs_horizon_matched": False,
            "primary_abs_margin_met": None, "primary_hr_test_met": None,
            "protocol_ni_verdict": "Stratum-dependent: Pass prepathology (+1.16 pp) / Fail delayed (+3.7 pp); overall 2014 +2.0 pp",
            "protocol_ni_passed_at_primary_horizon": None,
            "protocol_ep_hr": None, "protocol_ep_hr_lo": None, "protocol_ep_hr_hi": None,
            "lrr_ep_name": "Local recurrence (prepathology 5-yr; overall 3.3% vs 1.3%)", "lrr_hr_horizon_yr": 5.0, "os_hr_horizon_yr": 8.6,
            "lrr_5yr_deesc": 2.11, "lrr_5yr_ctrl": 0.95, "lrr_5yr_ard_ci": (0.16, 2.16),  # 90% CI 0.32-1.99 -> 95% CI
            "lrr_10yr_deesc": None, "lrr_10yr_ctrl": None, "lrr_10yr_t": None, "lrr_10yr_ard_ci": None,
            "lrr_hr": 2.22, "lrr_hr_lo": 1.09, "lrr_hr_hi": 4.53,  # count-derived 24/1140 vs 11/1158 (NOT published Cox HR)
            "os_5yr_deesc": 96.3, "os_5yr_ctrl": 95.2, "os_10yr_deesc": None, "os_10yr_ctrl": None,
            "os_hr": 0.82, "os_hr_lo": 0.63, "os_hr_hi": 1.05, "os_hr_class": "published",
            "dfs_hr": 0.88, "dfs_hr_lo": 0.69, "dfs_hr_hi": 1.12,
        },
        {
            "trial_id": "NCT01849133", "trial_name": "ELIOT",
            "track": "Track 3", "track_label": "Partial/IORT/Hypo RT", "subgroup": "Track 3B: Single-Dose IORT",
            "reg_n": 1305, "randomized_n": 1305, "pub_itt_n": 1305, "analysis_pop": "ITT", "n_deesc": 651, "n_ctrl": 654,
            "pmid_5yr": "24225155", "pmid_10yr": "33845035", "pmid_lrr_10yr": "33845035",
            "pub_year_latest": 2021, "med_fu_yr": 12.4, "mature_10yr": True,
            "deesc_arm": "ELIOT IORT (21 Gy electrons)", "ctrl_arm": "WBI (50+10 Gy)",
            "design_type": "Equivalence", "formal_oncologic_ni": True, "primary_ep": "5-year IBTR (<=7.5% ceiling)", "ni_primary_horizon_yr": 5.0,
            "ni_margin_type": "Abs arm ceiling (<=7.5% at 5 yr; 2.5x assumed 3.0% control)", "ni_hr_margin": 2.50, "ni_abs_margin_pp": 7.0,
            "plan_ctrl_prim_pct": 3.0, "obs_ctrl_prim_pct": 0.5, "plan_obs_horizon_matched": True,
            "primary_abs_margin_met": True, "primary_hr_test_met": None,
            "protocol_ni_verdict": "5-yr arm ceiling <=7.5% met (4.4% in 2013; 4.2% in 2021) despite 5-yr HR 9.3; 10-yr IBTR 8.1% vs 1.1% (HR 4.62; no prespecified 10-yr ceiling)",
            "protocol_ni_passed_at_primary_horizon": True,  # Veronesi 2013 explicitly met prespecified <=7.5% 5-yr ceiling
            "protocol_ep_hr": 9.3, "protocol_ep_hr_lo": 3.3, "protocol_ep_hr_hi": 26.3,  # Veronesi 2013 primary 5-yr HR
            "lrr_ep_name": "Ipsilateral breast recurrence", "lrr_hr_horizon_yr": 10.0, "os_hr_horizon_yr": 12.4,
            "lrr_5yr_deesc": 4.2, "lrr_5yr_ctrl": 0.5, "lrr_5yr_ard_ci": None,
            "lrr_10yr_deesc": 8.1, "lrr_10yr_ctrl": 1.1, "lrr_10yr_t": 10.0, "lrr_10yr_ard_ci": None,
            "lrr_hr": 4.62, "lrr_hr_lo": 2.68, "lrr_hr_hi": 7.95,  # Orecchia 2021 10-yr/12.4-yr published HR
            "os_5yr_deesc": 96.8, "os_5yr_ctrl": 96.8, "os_10yr_deesc": 90.7, "os_10yr_ctrl": 92.7,
            "os_hr": 1.03, "os_hr_lo": 0.77, "os_hr_hi": 1.36, "os_hr_class": "published",
            "dfs_hr": None, "dfs_hr_lo": None, "dfs_hr_hi": None,
        },
    ]


ESTIMAND_SPEC = {
    "ACOSOG Z0011": {"y5": "observed", "y10": "observed", "hr": "count"},
    "AMAROS": {"y5": "observed", "y10": "observed", "hr": "published"},
    "IBCSG 23-01": {"y5": "observed", "hr": "count"},
    "SENOMAC": {"hr": None},
    "SOUND": {"y5": "observed", "hr": "count"},
    "INSEMA": {"y5": "observed", "hr": "count"},
    "NSABP B-32": {"y8": "observed", "hr": "count"},
    "NSABP B-51/RTOG 1304": {"y5": "observed", "hr": "published_inverted"},
    "PRIME II": {"y5": "observed", "y10": "observed", "hr": "published"},
    "CALGB 9343": {"y5": "observed", "y10": "observed", "hr": "published_inverted"},
    "Fyles/Toronto": {"y5": "observed", "hr": "published"},
    "BASO II": {"y_ann": "annualized", "hr": "published_inverted"},
    "NSABP B-21": {"y8": "observed", "hr": "published_transformed"},
    "NSABP B-39/RTOG 0413": {"y10": "observed", "hr": "published_ci_converted"},
    "RAPID": {"y8": "observed", "hr": "published_ci_converted"},
    "GEC-ESTRO": {"y5": "observed", "y10": "observed", "hr": "count"},
    "DBCG PBI": {"hr": "count"},
    "APBI-IMRT-Florence": {"y5": "observed", "y10": "observed", "hr": "published"},
    "OCOG Hypofractionation": {"y5": "observed", "y10": "observed", "hr": "published"},
    "FAST-Forward": {"y5": "observed", "y10": "observed", "hr": "protocol_primary"},
    "IMPORT LOW": {"y5": "observed", "y10": "observed", "hr": "protocol_primary"},
    "TARGIT-A": {"y5": "observed", "hr": "count", "stratum_abs_pass_pp": 1.16, "stratum_abs_fail_pp": 3.7},
    "ELIOT": {"y5": "observed", "y10": "observed", "hr": "published"},
}
PUBLISHED_HR_CLASSES = {"published", "published_inverted", "published_transformed", "published_ci_converted", "protocol_primary"}


def nonparametric_z0011_rmtl() -> dict:
    """Exact nonparametric competing-risk RMTL = integral_0^10 F(t) dt on ACOSOG Z0011
    open-access Table 3 (Giuliano et al., Ann Surg 2016, PMC5070540).
    NO exponential hazard inversion (-log(1-F)/t) is used.
    """
    t_pts = [0.0, 1.0, 2.0, 5.0, 10.0]
    f_alnd = [0.0, 0.003, 0.024, 0.040, 0.062]
    f_slnd = [0.0, 0.005, 0.007, 0.033, 0.053]

    def rmtl_bounds(ts, fs):
        # Piecewise-linear trapezoid integral_0^tau F(t) dt (years -> months)
        trap_yr = float(np.trapezoid(fs, ts))
        # Exact monotone step-function Fréchet bounds for non-decreasing F(t)
        lo_yr = sum(fs[i] * (ts[i + 1] - ts[i]) for i in range(len(ts) - 1))
        hi_yr = sum(fs[i + 1] * (ts[i + 1] - ts[i]) for i in range(len(ts) - 1))
        return round(trap_yr * 12.0, 3), round(lo_yr * 12.0, 3), round(hi_yr * 12.0, 3)

    alnd_trap, alnd_lo, alnd_hi = rmtl_bounds(t_pts, f_alnd)
    slnd_trap, slnd_lo, slnd_hi = rmtl_bounds(t_pts, f_slnd)
    # Positive delta_RMTL = MORE recurrence time lost in de-escalation arm (worse); negative = LESS time lost (better)
    delta_trap = round(slnd_trap - alnd_trap, 3)
    return {
        "source": "ACOSOG Z0011 open-access Table 3 (Giuliano et al., Ann Surg 2016, PMC5070540)",
        "timepoints_yr": t_pts,
        "alnd_cuminc_pct": [round(x * 100.0, 2) for x in f_alnd],
        "slnd_cuminc_pct": [round(x * 100.0, 2) for x in f_slnd],
        "alnd_rmtl10_trapezoid_mo": alnd_trap,
        "alnd_rmtl10_frechet_bounds_mo": [alnd_lo, alnd_hi],
        "slnd_rmtl10_trapezoid_mo": slnd_trap,
        "slnd_rmtl10_frechet_bounds_mo": [slnd_lo, slnd_hi],
        "delta_rmtl10_slnd_minus_alnd_trapezoid_mo": delta_trap,
        "method_note": "Direct nonparametric integration integral_0^10 F_LRR(t) dt without single-exponential hazard inversion.",
    }


def export_scanb_rfi_csv():
    """Export minimal clean SCAN-B RFi patient-level table for independent R nonparametric KM RMTL."""
    sb_raw = pd.read_excel(RAW_DIR / "validation" / "scanb_staaf2022_clinical_MOESM2_ESM.xlsx", sheet_name="SCANB.9206")
    age_col = [c for c in sb_raw.columns if c.startswith("Age")][0]
    sb_raw = sb_raw.rename(columns={age_col: "AgeBin"})
    fu = sb_raw[sb_raw["Follow.up.cohort"] == True].copy()
    assert len(fu) == 6660 and fu["Patient"].nunique() == 6660

    inv = (fu["pT"].fillna("") != "Tis")
    m_sound = inv & (fu["Size.mm"] <= 20.0) & (fu["LN"] == 0)
    m_insema_b = inv & (fu["Size.mm"] <= 50.0) & (fu["LN"] == 0)
    m_insema_lr = m_insema_b & (fu["ER"] == "Positive") & (fu["HER2"] == "Negative") & (fu["NHG"].isin([1, 2]))
    m_z0011 = inv & (fu["Size.mm"] <= 50.0) & (fu["LN.spec"] == "1to3")
    m_senomac = inv & fu["pT"].isin(["T1mi", "T1a", "T1b", "T1c", "T2", "T3"]) & (fu["LN.spec"] == "1to3")
    m_prime2 = inv & (fu["AgeBin"] >= 70) & (fu["Size.mm"] <= 30.0) & (fu["LN"] == 0) & (fu["ER"] == "Positive")
    m_implow = inv & (fu["AgeBin"] >= 55) & (fu["Size.mm"] <= 30.0) & (fu["LN"] == 0) & (fu["ER"] == "Positive") & (fu["HER2"] == "Negative") & (fu["NHG"].isin([1, 2]))
    m_lumina = inv & (fu["AgeBin"] >= 60) & (fu["Size.mm"] <= 20.0) & (fu["LN"] == 0) & (fu["NHG"].isin([1, 2])) & (fu["ER"] == "Positive") & (fu["PR"] == "Positive") & (fu["HER2"] == "Negative") & (fu["NCN.PAM50"] == "LumA")
    any_rct = m_sound | m_insema_b | m_z0011 | m_senomac | m_prime2 | m_implow
    core_missing = fu["Size.mm"].isna() | fu["LN"].isna() | fu["ER"].isna() | fu["AgeBin"].isna()
    m_inelig = (~any_rct) & (~core_missing)
    m_sound_er = m_sound & (fu["ER"] == "Positive")
    out = pd.DataFrame({
        "RFi_yr": pd.to_numeric(fu["RFi_days"], errors="coerce") / 365.25,
        "RFi_event": pd.to_numeric(fu["RFi_event"], errors="coerce"),
        "OS_yr": pd.to_numeric(fu["OS_days"], errors="coerce") / 365.25,
        "OS_event": pd.to_numeric(fu["OS_event"], errors="coerce"),
        "elig_SOUND": m_sound.astype(int),
        "elig_SOUND_ERpos": m_sound_er.astype(int),
        "elig_INSEMA_lowrisk": m_insema_lr.astype(int),
        "elig_IMPORT_LOW_consensus": m_implow.astype(int),
        "elig_Z0011_SENOMAC": m_z0011.astype(int),
        "elig_PRIME_II_strict66": m_prime2.astype(int),
        "elig_LUMINA_external_pam50": m_lumina.astype(int),
        "elig_INELIGIBLE_ALL_BROAD": m_inelig.astype(int),
    })
    out.to_csv(RES_DIR / "v32_scanb_rfi_for_r.csv", index=False)
    return int(out["RFi_yr"].notna().sum())


def main():
    # 1. Registry & CT.gov parity assertions
    reg_df = pd.read_csv(RAW_DIR / "primary" / "b07_23_pure_rcts_registry_master.csv")
    pool_df = reg_df[reg_df["in_randomized_ipd_pool"] == True].copy()
    lumina_df = reg_df[reg_df["in_randomized_ipd_pool"] == False].copy()
    assert len(pool_df) == 23 and int(pool_df["enrollment_verified"].sum()) == 49459
    assert len(lumina_df) == 1 and lumina_df.iloc[0]["trial_id"] == "NCT01791829"
    assert (pool_df["allocation"] == "RANDOMIZED").all()

    with gzip.open(RAW_DIR / "primary" / "ctgov_16_pure_randomized_deescalation_rcts.json.gz", "rt") as f:
        ctgov_16 = json.load(f)
    assert len(ctgov_16) == 16 and sum(s["protocolSection"]["designModule"]["enrollmentInfo"]["count"] for s in ctgov_16) == 38470

    trials = build_verified_trials()
    assert len(trials) == 23 and sum(t["reg_n"] for t in trials) == 49459
    assert {t["trial_name"] for t in trials} == set(ESTIMAND_SPEC)

    # 2. Trial-level exact observed metrics (ZERO eff_frac, ZERO CIF-inverted RMST)
    rows = []
    delta_late_audit = []
    rmtl_monotone_bounds = []
    prime_ii_nonmonotonic_audit = None

    for t in trials:
        rec = dict(t)
        spec = ESTIMAND_SPEC[t["trial_name"]]
        y5, y8, y10 = spec.get("y5"), spec.get("y8"), spec.get("y10")
        hr_class = spec.get("hr")
        rec["lrr5_estimand"] = y5
        rec["lrr8_estimand"] = y8
        rec["lrr10_estimand"] = y10
        rec["lrr_hr_class"] = hr_class
        rec["stratum_abs_pass_pp"] = spec.get("stratum_abs_pass_pp")
        rec["stratum_abs_fail_pp"] = spec.get("stratum_abs_fail_pp")

        # 5-yr observed ARD (use exact published ARD when available, e.g. IMPORT LOW -0.38 pp!)
        if y5 == "observed" and t["lrr_5yr_deesc"] is not None and t["lrr_5yr_ctrl"] is not None:
            ard5 = round(float(t["ard5_published_pp"]), 2) if t.get("ard5_published_pp") is not None else round(float(t["lrr_5yr_deesc"] - t["lrr_5yr_ctrl"]), 2)
            rec["ard5_pp"] = ard5
            if t["lrr_5yr_ard_ci"] is not None:
                lo5, hi5 = t["lrr_5yr_ard_ci"]
                rec["ard5_se_published"] = round(se_from_ci(lo5, hi5, 0.95), 4)
                rec["ard5_se_max_halfwidth"] = round(max(abs(hi5 - ard5), abs(ard5 - lo5)) / Z_95, 4)
                rec["ard5_ci_lo_published"] = float(lo5)
                rec["ard5_ci_hi_published"] = float(hi5)
                rec["ard5_has_published_ci"] = True
            else:
                rec["ard5_se_published"] = None
                rec["ard5_se_max_halfwidth"] = None
                rec["ard5_ci_lo_published"] = None
                rec["ard5_ci_hi_published"] = None
                rec["ard5_has_published_ci"] = False
        else:
            rec["ard5_pp"] = None
            rec["ard5_se_published"] = None
            rec["ard5_se_max_halfwidth"] = None
            rec["ard5_ci_lo_published"] = None
            rec["ard5_ci_hi_published"] = None
            rec["ard5_has_published_ci"] = False

        # 8-yr native observed ARD (kept strictly at 8 yr)
        if y8 == "observed" and t["lrr_10yr_deesc"] is not None and t["lrr_10yr_ctrl"] is not None:
            rec["ard8_pp"] = round(float(t["lrr_10yr_deesc"] - t["lrr_10yr_ctrl"]), 2)
            rec["native_horizon_yr"] = float(t["lrr_10yr_t"])
        else:
            rec["ard8_pp"] = None
            rec["native_horizon_yr"] = 10.0 if y10 == "observed" else (5.0 if y5 == "observed" else None)

        # 10-yr native observed ARD (use exact published ARD when available, e.g. IMPORT LOW +0.16 pp!)
        rec["lrr_trajectory_monotonic"] = False
        rec["late_delta_ard_pp"] = None
        if y10 == "observed" and t["lrr_10yr_deesc"] is not None and t["lrr_10yr_ctrl"] is not None:
            ard10 = round(float(t["ard10_published_pp"]), 2) if t.get("ard10_published_pp") is not None else round(float(t["lrr_10yr_deesc"] - t["lrr_10yr_ctrl"]), 2)
            rec["ard10_pp"] = ard10
            rec["nnh_10yr"] = round(100.0 / ard10, 1) if ard10 > 0.05 else None
            if t["lrr_10yr_ard_ci"] is not None:
                lo10, hi10 = t["lrr_10yr_ard_ci"]
                rec["ard10_se_published"] = round(se_from_ci(lo10, hi10, 0.95), 4)
                rec["ard10_se_max_halfwidth"] = round(max(abs(hi10 - ard10), abs(ard10 - lo10)) / Z_95, 4)
                rec["ard10_ci_lo_published"] = float(lo10)
                rec["ard10_ci_hi_published"] = float(hi10)
                rec["ard10_has_published_ci"] = True
            else:
                rec["ard10_se_published"] = None
                rec["ard10_se_max_halfwidth"] = None
                rec["ard10_ci_lo_published"] = None
                rec["ard10_ci_hi_published"] = None
                rec["ard10_has_published_ci"] = False

            # Monotonicity check for paired 5->10-yr delta_late
            if y5 == "observed" and t["lrr_5yr_deesc"] is not None and t["lrr_5yr_ctrl"] is not None:
                f5d, f5c = float(t["lrr_5yr_deesc"]), float(t["lrr_5yr_ctrl"])
                f10d, f10c = float(t["lrr_10yr_deesc"]), float(t["lrr_10yr_ctrl"])
                if f10d >= f5d and f10c >= f5c:
                    rec["lrr_trajectory_monotonic"] = True
                    d_late = round(ard10 - rec["ard5_pp"], 2)
                    rec["late_delta_ard_pp"] = d_late

                    # Correlation-sensitivity 95% intervals for delta_late = ARD_10 - ARD_5 across rho in {0.0, 0.5, 0.8, 1.0}
                    both_pub = bool(rec["ard5_has_published_ci"] and rec["ard10_has_published_ci"])
                    if both_pub:
                        se5_base = se_from_ci(*t["lrr_5yr_ard_ci"], 0.95)
                        se10_base = se_from_ci(*t["lrr_10yr_ard_ci"], 0.95)
                        se_basis = "symmetric_normal_SE_from_published_5yr_and_10yr_CIs"
                    else:
                        se5_base = (
                            se_from_ci(*t["lrr_5yr_ard_ci"], 0.95)
                            if rec["ard5_has_published_ci"]
                            else 100.0 * math.sqrt(
                                se_uncensored_binomial(f5d / 100.0, t["n_deesc"]) ** 2
                                + se_uncensored_binomial(f5c / 100.0, t["n_ctrl"]) ** 2
                            )
                        )
                        se10_base = 100.0 * math.sqrt(
                            se_uncensored_binomial(f10d / 100.0, t["n_deesc"]) ** 2
                            + se_uncensored_binomial(f10c / 100.0, t["n_ctrl"]) ** 2
                        )
                        se_basis = "uncensored_binomial_reference_not_pooled"

                    corr_bounds = {}
                    for rho in (0.0, 0.5, 0.8, 1.0):
                        if rho == 1.0:
                            se_rho = abs(se10_base - se5_base)
                        else:
                            var_rho = se10_base ** 2 + se5_base ** 2 - 2.0 * rho * se10_base * se5_base
                            se_rho = math.sqrt(max(1e-9, var_rho))
                        corr_bounds[f"rho_{rho:.1f}"] = {
                            "se": round(se_rho, 3),
                            "ci_lo": round(d_late - Z_95 * se_rho, 2),
                            "ci_hi": round(d_late + Z_95 * se_rho, 2),
                        }

                    # Explicit censoring-inflation sensitivity (2x variance -> sqrt(2)*SE) when published 10-yr CI absent
                    sens_c05 = None
                    if not both_pub:
                        se5_s = se5_base if rec["ard5_has_published_ci"] else se5_base * math.sqrt(2.0)
                        se10_s = se10_base * math.sqrt(2.0)
                        se_rho0_s = math.sqrt(se10_s ** 2 + se5_s ** 2)
                        se_rho8_s = math.sqrt(max(1e-9, se10_s ** 2 + se5_s ** 2 - 1.6 * se10_s * se5_s))
                        se_rho1_s = abs(se10_s - se5_s)
                        sens_c05 = {
                            "rho_0.0_ci": [round(d_late - Z_95 * se_rho0_s, 2), round(d_late + Z_95 * se_rho0_s, 2)],
                            "rho_0.8_ci": [round(d_late - Z_95 * se_rho8_s, 2), round(d_late + Z_95 * se_rho8_s, 2)],
                            "rho_1.0_ci": [round(d_late - Z_95 * se_rho1_s, 2), round(d_late + Z_95 * se_rho1_s, 2)],
                        }

                    delta_late_audit.append({
                        "trial_name": t["trial_name"],
                        "track": t["track"],
                        "subgroup": t["subgroup"],
                        "ard5_pp": rec["ard5_pp"],
                        "ard10_pp": ard10,
                        "late_inc_deesc_pp": round(f10d - f5d, 2),
                        "late_inc_ctrl_pp": round(f10c - f5c, 2),
                        "delta_late_pp": d_late,
                        "both_published_ci": both_pub,
                        "se_basis": se_basis,
                        "se5_pp": round(se5_base, 3),
                        "se10_pp": round(se10_base, 3),
                        "correlation_bounded_intervals": corr_bounds,
                        "censoring_50pct_sensitivity_ci": sens_c05,
                    })

                    # Nonparametric competing-risk RMTL trapezoid & Fréchet monotone bounds (Supplementary Table S3)
                    # Integral_0^10 F(t) dt in months:
                    #   Trapezoid: (5*F5 + 2.5*F10) * 12 / 100
                    #   Lower step bound: 5*F5 * 12 / 100
                    #   Upper step bound: (5*F5 + 5*F10) * 12 / 100
                    rmtl_d_trap = round((5.0 * f5d + 2.5 * f10d) * 0.12, 3)
                    rmtl_c_trap = round((5.0 * f5c + 2.5 * f10c) * 0.12, 3)
                    rmtl_d_lo = round(5.0 * f5d * 0.12, 3)
                    rmtl_d_hi = round((5.0 * f5d + 5.0 * f10d) * 0.12, 3)
                    rmtl_c_lo = round(5.0 * f5c * 0.12, 3)
                    rmtl_c_hi = round((5.0 * f5c + 5.0 * f10c) * 0.12, 3)
                    rmtl_monotone_bounds.append({
                        "trial_name": t["trial_name"],
                        "track": t["track"],
                        "f5_deesc_pct": f5d, "f10_deesc_pct": f10d,
                        "f5_ctrl_pct": f5c, "f10_ctrl_pct": f10c,
                        "rmtl10_deesc_trapezoid_mo": rmtl_d_trap,
                        "rmtl10_ctrl_trapezoid_mo": rmtl_c_trap,
                        "delta_rmtl10_trapezoid_mo": round(rmtl_d_trap - rmtl_c_trap, 3),
                        "delta_rmtl10_frechet_envelope_mo": [
                            round(rmtl_d_lo - rmtl_c_hi, 3),
                            round(rmtl_d_hi - rmtl_c_lo, 3),
                        ],
                    })
                else:
                    # Non-monotonic paired 5->10-yr trajectory (PRIME II control 1.3% -> 0.9%)
                    prime_ii_nonmonotonic_audit = {
                        "trial_name": t["trial_name"],
                        "trial_id": t["trial_id"],
                        "pmid_5yr": t["pmid_5yr"],
                        "pmid_10yr": t["pmid_10yr"],
                        "deesc_5yr_pct": f5d, "deesc_10yr_pct": f10d, "deesc_change_pp": round(f10d - f5d, 2),
                        "ctrl_5yr_pct": f5c, "ctrl_10yr_pct": f10c, "ctrl_change_pp": round(f10c - f5c, 2),
                        "ard5_pp": rec["ard5_pp"], "ard10_pp": ard10,
                        "reason_excluded_from_monotonic_delta_late": (
                            "Published control-arm IBTR decreased from 1.3% at 5 years (Lancet Oncol 2015) "
                            "to 0.9% at 10 years (NEJM 2023) following analytic dataset/competing-risk update. "
                            "Excluded from monotonic 5->10-year delta_late and piecewise hazard calculations; "
                            "retained in the 11-trial native 10-year ARD map."
                        ),
                    }
        else:
            rec["ard10_pp"] = None
            rec["nnh_10yr"] = None
            rec["ard10_se_published"] = None
            rec["ard10_ci_lo_published"] = None
            rec["ard10_ci_hi_published"] = None
            rec["ard10_has_published_ci"] = False

        # Published HR primary-pool filter
        rec["lrr_hr_stored"] = t.get("lrr_hr")
        rec["lrr_hr_stored_lo"] = t.get("lrr_hr_lo")
        rec["lrr_hr_stored_hi"] = t.get("lrr_hr_hi")
        if hr_class in PUBLISHED_HR_CLASSES and t.get("lrr_hr") is not None:
            rec["lrr_hr_published_primary"] = t["lrr_hr"]
            rec["lrr_hr_published_lo"] = t["lrr_hr_lo"]
            rec["lrr_hr_published_hi"] = t["lrr_hr_hi"]
            rec["lrr_hr_in_primary_pool"] = True
        else:
            rec["lrr_hr_published_primary"] = None
            rec["lrr_hr_published_lo"] = None
            rec["lrr_hr_published_hi"] = None
            rec["lrr_hr_in_primary_pool"] = False

        # NI margin calibration (strictly on observed primary control rate)
        if t["obs_ctrl_prim_pct"] is not None:
            p0 = t["obs_ctrl_prim_pct"] / 100.0
            rec["ctrl_event_deflation_ratio"] = (
                round(t["obs_ctrl_prim_pct"] / t["plan_ctrl_prim_pct"], 3)
                if (t["plan_ctrl_prim_pct"] is not None and t["plan_obs_horizon_matched"])
                else None
            )
            if t["ni_hr_margin"] is not None and t["plan_obs_horizon_matched"]:
                imp_abs = (1.0 - (1.0 - p0) ** t["ni_hr_margin"] - p0) * 100.0
                rec["implied_abs_margin_from_hr_pp"] = round(imp_abs, 2)
            elif t["ni_hr_margin"] is not None and t["ni_primary_horizon_yr"] == 5.0 and t["trial_name"] in ("AMAROS", "ACOSOG Z0011", "SOUND", "FAST-Forward", "IMPORT LOW", "ELIOT"):
                imp_abs = (1.0 - (1.0 - p0) ** t["ni_hr_margin"] - p0) * 100.0
                rec["implied_abs_margin_from_hr_pp"] = round(imp_abs, 2)
            else:
                rec["implied_abs_margin_from_hr_pp"] = None

            if t["ni_abs_margin_pp"] is not None:
                p1_allow = min(0.99, p0 + t["ni_abs_margin_pp"] / 100.0)
                imp_hr = math.log(1.0 - p1_allow) / math.log(1.0 - p0)
                rec["implied_hr_margin_from_abs"] = round(imp_hr, 2)
            else:
                rec["implied_hr_margin_from_abs"] = None
        else:
            rec["ctrl_event_deflation_ratio"] = None
            rec["implied_abs_margin_from_hr_pp"] = None
            rec["implied_hr_margin_from_abs"] = None

        rows.append(rec)

    df = pd.DataFrame(rows)
    df.to_csv(RES_DIR / "v32_trials_23rcts_master.csv", index=False)

    # 3. Track-Stratified Verified-Variance REML/HKSJ Meta-Analyses + Exact Observed Summaries
    groups = [
        ("Track 1: Axillary/Post-NST Omission", df[df["track"] == "Track 1"]),
        ("Track 2: Randomized RT Omission", df[df["track"] == "Track 2"]),
        ("Track 3A: EBRT/Brachy PBI & Hypo WBI", df[df["subgroup"] == "Track 3A: EBRT/Brachy PBI & Hypo WBI"]),
        ("Track 3B: Single-Dose IORT", df[df["subgroup"] == "Track 3B: Single-Dose IORT"]),
    ]

    track_meta = {}
    reml_inputs_for_r = {}

    for gname, gdf in groups:
        # Track randomized & analysis totals
        out = {
            "n_rcts": int(len(gdf)),
            "reg_n_total": int(gdf["reg_n"].sum()),
            "randomized_n_total": int(gdf["randomized_n"].sum()),
            "pub_itt_n_total": int(gdf["pub_itt_n"].sum()),
            "mature_10yr_rcts": int(gdf["mature_10yr"].sum()),
        }

        # Observed 5-yr ARD descriptive summary (ALL observed trials in track)
        s5_obs = gdf[gdf["ard5_pp"].notna()]
        out["observed_5yr_ard_summary"] = {
            "k": int(len(s5_obs)),
            "trials": list(s5_obs["trial_name"]),
            "values_pp": [round(float(x), 2) for x in s5_obs["ard5_pp"]],
            "median_pp": round(float(np.median(s5_obs["ard5_pp"])), 2) if len(s5_obs) else None,
            "range_pp": [round(float(s5_obs["ard5_pp"].min()), 2), round(float(s5_obs["ard5_pp"].max()), 2)] if len(s5_obs) else None,
            "n_weighted_mean_pp": round(float(np.average(s5_obs["ard5_pp"], weights=s5_obs["pub_itt_n"])), 2) if len(s5_obs) else None,
        }

        # Verified-variance published-CI 5-yr ARD REML/HKSJ (+ asymmetric max-halfwidth sensitivity)
        s5_pub = gdf[gdf["ard5_has_published_ci"] == True]
        if len(s5_pub) >= 1:
            y5v = s5_pub["ard5_pp"].to_numpy(dtype=float)
            v5v = (s5_pub["ard5_se_published"].to_numpy(dtype=float)) ** 2
            m5 = reml_hksj_meta(y5v, v5v)
            m5_asym = reml_hksj_meta(y5v, (s5_pub["ard5_se_max_halfwidth"].to_numpy(dtype=float)) ** 2)
            out["verified_ci_5yr_ard_reml"] = {
                "k": m5["k"],
                "trials": list(s5_pub["trial_name"]),
                "reml_est_pp": round(m5["reml_est"], 2),
                "reml_ci_lo_pp": round(m5["reml_ci_lo"], 2),
                "reml_ci_hi_pp": round(m5["reml_ci_hi"], 2),
                "reml_p": m5["reml_p"],
                "hksj_ci_lo_pp": round(m5["hksj_ci_lo"], 2),
                "hksj_ci_hi_pp": round(m5["hksj_ci_hi"], 2),
                "hksj_p": m5["hksj_p"],
                "I2_reml": round(m5["I2_reml"], 1),
                "tau2_reml": round(m5["tau2_reml"], 6),
                "asym_max_hw_reml_pp": [round(m5_asym["reml_est"], 2), round(m5_asym["reml_ci_lo"], 2), round(m5_asym["reml_ci_hi"], 2)],
                "raw_reml_est": m5["reml_est"],
                "raw_reml_se": m5["reml_se"],
                "raw_hksj_se": m5["hksj_se"],
            }
            if len(s5_pub) >= 2:
                reml_inputs_for_r[f"{gname}__ard5_pub"] = {
                    "scale": "ard_pp",
                    "trials": list(s5_pub["trial_name"]),
                    "yi": [float(x) for x in y5v],
                    "vi": [float(x) for x in v5v],
                    "py_reml_est": m5["reml_est"],
                    "py_reml_se": m5["reml_se"],
                    "py_hksj_se": m5["hksj_se"],
                    "py_tau2": m5["tau2_reml"],
                }
        else:
            out["verified_ci_5yr_ard_reml"] = {}

        # Observed 8-yr native ARD summary
        s8_obs = gdf[gdf["ard8_pp"].notna()]
        out["observed_8yr_ard_summary"] = {
            "k": int(len(s8_obs)),
            "trials": list(s8_obs["trial_name"]),
            "values_pp": [round(float(x), 2) for x in s8_obs["ard8_pp"]],
        }

        # Observed 10-yr native ARD descriptive summary (ALL 11 native 10-yr trials — NO fabricated SEs!)
        s10_obs = gdf[gdf["ard10_pp"].notna()]
        out["observed_10yr_ard_summary"] = {
            "k": int(len(s10_obs)),
            "trials": list(s10_obs["trial_name"]),
            "values_pp": [round(float(x), 2) for x in s10_obs["ard10_pp"]],
            "median_pp": round(float(np.median(s10_obs["ard10_pp"])), 2) if len(s10_obs) else None,
            "range_pp": [round(float(s10_obs["ard10_pp"].min()), 2), round(float(s10_obs["ard10_pp"].max()), 2)] if len(s10_obs) else None,
            "n_weighted_mean_pp": round(float(np.average(s10_obs["ard10_pp"], weights=s10_obs["pub_itt_n"])), 2) if len(s10_obs) else None,
        }

        # Verified-variance published-CI 10-yr ARD REML/HKSJ (+ asymmetric max-halfwidth sensitivity)
        s10_pub = gdf[gdf["ard10_has_published_ci"] == True]
        if len(s10_pub) >= 1:
            y10v = s10_pub["ard10_pp"].to_numpy(dtype=float)
            v10v = (s10_pub["ard10_se_published"].to_numpy(dtype=float)) ** 2
            m10 = reml_hksj_meta(y10v, v10v)
            m10_asym = reml_hksj_meta(y10v, (s10_pub["ard10_se_max_halfwidth"].to_numpy(dtype=float)) ** 2)
            out["verified_ci_10yr_ard_reml"] = {
                "k": m10["k"],
                "trials": list(s10_pub["trial_name"]),
                "reml_est_pp": round(m10["reml_est"], 2),
                "reml_ci_lo_pp": round(m10["reml_ci_lo"], 2),
                "reml_ci_hi_pp": round(m10["reml_ci_hi"], 2),
                "reml_p": m10["reml_p"],
                "hksj_ci_lo_pp": round(m10["hksj_ci_lo"], 2),
                "hksj_ci_hi_pp": round(m10["hksj_ci_hi"], 2),
                "hksj_p": m10["hksj_p"],
                "I2_reml": round(m10["I2_reml"], 1),
                "tau2_reml": round(m10["tau2_reml"], 6),
                "asym_max_hw_reml_pp": [round(m10_asym["reml_est"], 2), round(m10_asym["reml_ci_lo"], 2), round(m10_asym["reml_ci_hi"], 2)],
                "raw_reml_est": m10["reml_est"],
                "raw_reml_se": m10["reml_se"],
                "raw_hksj_se": m10["hksj_se"],
            }
            if len(s10_pub) >= 2:
                reml_inputs_for_r[f"{gname}__ard10_pub"] = {
                    "scale": "ard_pp",
                    "trials": list(s10_pub["trial_name"]),
                    "yi": [float(x) for x in y10v],
                    "vi": [float(x) for x in v10v],
                    "py_reml_est": m10["reml_est"],
                    "py_reml_se": m10["reml_se"],
                    "py_hksj_se": m10["hksj_se"],
                    "py_tau2": m10["tau2_reml"],
                }
        else:
            out["verified_ci_10yr_ard_reml"] = {}

        # Non-pooled censoring-sensitivity envelope on full observed 10-yr ARD set (Supplementary Table S2 ONLY)
        if len(s10_obs) >= 2:
            env = {}
            for c_eff_label, mult in [("uncensored_binomial_1.00", 1.0), ("conservative_censoring_0.50", math.sqrt(2.0))]:
                ys_e, vs_e = [], []
                for _, r in s10_obs.iterrows():
                    ys_e.append(float(r["ard10_pp"]))
                    if r["ard10_has_published_ci"]:
                        se_i = float(r["ard10_se_published"])
                    else:
                        se_i = 100.0 * mult * math.sqrt(
                            se_uncensored_binomial(float(r["lrr_10yr_deesc"]) / 100.0, int(r["n_deesc"])) ** 2
                            + se_uncensored_binomial(float(r["lrr_10yr_ctrl"]) / 100.0, int(r["n_ctrl"])) ** 2
                        )
                    vs_e.append(se_i ** 2)
                me = reml_hksj_meta(np.array(ys_e), np.array(vs_e))
                env[c_eff_label] = {
                    "reml_est_pp": round(me["reml_est"], 2),
                    "reml_ci_pp": [round(me["reml_ci_lo"], 2), round(me["reml_ci_hi"], 2)],
                    "hksj_ci_pp": [round(me["hksj_ci_lo"], 2), round(me["hksj_ci_hi"], 2)],
                }
            out["supplementary_10yr_ard_censoring_envelope"] = env
        else:
            out["supplementary_10yr_ard_censoring_envelope"] = {}

        # Verified-variance Published-CI LRR HR (PRIMARY)
        sh = gdf[gdf["lrr_hr_in_primary_pool"] == True]
        m_lrr, raw_lrr = meta_hr_reml(list(zip(sh["lrr_hr_published_primary"], sh["lrr_hr_published_lo"], sh["lrr_hr_published_hi"])))
        out["lrr_hr_published_reml"] = m_lrr
        out["lrr_hr_published_trials"] = list(sh["trial_name"])
        if len(sh) >= 2:
            reml_inputs_for_r[f"{gname}__lrr_hr_pub"] = {
                "scale": "log_hr",
                "trials": list(sh["trial_name"]),
                "yi": [x["yi"] for x in raw_lrr],
                "vi": [x["vi"] for x in raw_lrr],
                "py_reml_est": m_lrr["log_reml_est"],
                "py_reml_se": m_lrr["log_reml_se"],
                "py_hksj_se": m_lrr["log_hksj_se"],
                "py_tau2": m_lrr["tau2_reml"],
            }

        # Sensitivity: All stored HRs (including count-derived) + Horizon-stratified 10-yr-only LRR HR (Table S5)
        sh_all = gdf[gdf["lrr_hr_stored"].notna()]
        m_lrr_all, _ = meta_hr_reml(list(zip(sh_all["lrr_hr_stored"], sh_all["lrr_hr_stored_lo"], sh_all["lrr_hr_stored_hi"])))
        out["lrr_hr_all_stored_sensitivity"] = m_lrr_all

        sh_10y = sh[sh["lrr_hr_horizon_yr"] >= 10.0]
        if len(sh_10y) >= 1:
            m_lrr_10y, _ = meta_hr_reml(list(zip(sh_10y["lrr_hr_published_primary"], sh_10y["lrr_hr_published_lo"], sh_10y["lrr_hr_published_hi"])))
            out["lrr_hr_published_10yr_only_sensitivity"] = {**m_lrr_10y, "trials": list(sh_10y["trial_name"])}
        else:
            out["lrr_hr_published_10yr_only_sensitivity"] = {}

        # Verified-variance Published-CI OS HR (STRICTLY published Cox OS HRs ONLY!)
        so = gdf[(gdf["os_hr"].notna()) & (gdf["os_hr_class"] == "published")]
        m_os, raw_os = meta_hr_reml(list(zip(so["os_hr"], so["os_hr_lo"], so["os_hr_hi"])))
        out["os_hr_reml"] = m_os
        out["os_hr_trials"] = list(so["trial_name"])
        if len(so) >= 2:
            reml_inputs_for_r[f"{gname}__os_hr"] = {
                "scale": "log_hr",
                "trials": list(so["trial_name"]),
                "yi": [x["yi"] for x in raw_os],
                "vi": [x["vi"] for x in raw_os],
                "py_reml_est": m_os["log_reml_est"],
                "py_reml_se": m_os["log_reml_se"],
                "py_hksj_se": m_os["log_hksj_se"],
                "py_tau2": m_os["tau2_reml"],
            }
        # Sensitivity: All stored OS HRs (including count-derived Track 2 / SOUND)
        so_all = gdf[gdf["os_hr"].notna()]
        m_os_all, _ = meta_hr_reml(list(zip(so_all["os_hr"], so_all["os_hr_lo"], so_all["os_hr_hi"])))
        out["os_hr_all_stored_sensitivity"] = {**m_os_all, "trials": list(so_all["trial_name"])}

        # Verified-variance Published-CI DFS/iDFS/DDFS HR (Track 1)
        sd = gdf[gdf["dfs_hr"].notna()]
        m_dfs, raw_dfs = meta_hr_reml(list(zip(sd["dfs_hr"], sd["dfs_hr_lo"], sd["dfs_hr_hi"])))
        out["dfs_hr_reml"] = m_dfs
        out["dfs_hr_trials"] = list(sd["trial_name"])
        if len(sd) >= 2:
            reml_inputs_for_r[f"{gname}__dfs_hr"] = {
                "scale": "log_hr",
                "trials": list(sd["trial_name"]),
                "yi": [x["yi"] for x in raw_dfs],
                "vi": [x["vi"] for x in raw_dfs],
                "py_reml_est": m_dfs["log_reml_est"],
                "py_reml_se": m_dfs["log_reml_se"],
                "py_hksj_se": m_dfs["log_hksj_se"],
                "py_tau2": m_dfs["tau2_reml"],
            }

        # Leave-one-out sensitivity on verified-variance LRR HR & OS HR (when k >= 3)
        loo_lrr = []
        if len(sh) >= 3:
            for idx in sh.index:
                sub = sh.drop(index=idx)
                ms, _ = meta_hr_reml(list(zip(sub["lrr_hr_published_primary"], sub["lrr_hr_published_lo"], sub["lrr_hr_published_hi"])))
                loo_lrr.append({"omitted": sh.loc[idx, "trial_name"], "hr": ms["hr"], "reml_ci": [ms["reml_ci_lo"], ms["reml_ci_hi"]], "I2": ms["I2_reml"]})
        out["loo_lrr_hr_published"] = loo_lrr

        loo_os = []
        if len(so) >= 3:
            for idx in so.index:
                sub = so.drop(index=idx)
                ms, _ = meta_hr_reml(list(zip(sub["os_hr"], sub["os_hr_lo"], sub["os_hr_hi"])))
                loo_os.append({"omitted": so.loc[idx, "trial_name"], "hr": ms["hr"], "reml_ci": [ms["reml_ci_lo"], ms["reml_ci_hi"]], "I2": ms["I2_reml"]})
        out["loo_os_hr"] = loo_os

        track_meta[gname] = out

    # 4. Strict Two-Tier Protocol-Matched Oncologic Non-Inferiority & Durability Audit
    # Restricted strictly to the 13 formal oncologic NI/equivalence RCTs with explicit numeric oncologic margins
    # (Excludes DBCG PBI [morbidity primary endpoint], OCOG/APBI-IMRT-Florence [no formal numeric NI margin], NSABP B-32).
    ni_trials = df[df["formal_oncologic_ni"] == True].copy()
    ni_audit_rows = []
    for _, r in ni_trials.iterrows():
        name = r["trial_name"]
        tier1_flags = []
        ratio = None
        if pd.notna(r["ni_hr_margin"]) and pd.notna(r["implied_hr_margin_from_abs"]) and float(r["ni_hr_margin"]) > 0 and bool(r["plan_obs_horizon_matched"]):
            ratio = float(r["implied_hr_margin_from_abs"]) / float(r["ni_hr_margin"])
            if ratio >= 2.0:
                tier1_flags.append("Constant-hazard dual-margin divergence (>=2x)")

        stratum_split = False
        if pd.notna(r["ni_abs_margin_pp"]) and pd.notna(r["stratum_abs_pass_pp"]) and pd.notna(r["stratum_abs_fail_pp"]):
            if float(r["stratum_abs_pass_pp"]) <= float(r["ni_abs_margin_pp"]) < float(r["stratum_abs_fail_pp"]):
                stratum_split = True
                tier1_flags.append("Stratum-dependent 5-yr NI verdict")

        abs_met = r["primary_abs_margin_met"]
        hr_met = r["primary_hr_test_met"]
        # Clear primary-horizon classification without conflating 5-yr & 10-yr endpoints!
        if name == "NSABP B-39/RTOG 0413":
            primary_class = "Failed primary 10-yr HR equivalence (90% CI UL 1.58 > 1.50)"
            primary_ni_failed = True
        elif name == "AMAROS":
            primary_class = "Split 5-yr verdict: absolute met (1.19% vs 0.43%); HR underpowered (1-sided 95% CI 0.00-5.27)"
            primary_ni_failed = False
        elif name == "ELIOT":
            primary_class = "5-yr ceiling met (4.2%<=7.5%; 2013 4.4%<=7.5%) despite 5-yr HR 9.3 (3.3-26.3)"
            primary_ni_failed = False
        elif name == "TARGIT-A":
            primary_class = "Stratum-dependent 5-yr NI: Pass prepathology (+1.16 pp) / Fail delayed (+3.7 pp)"
            primary_ni_failed = False
        else:
            primary_class = "Passed primary-horizon protocol NI"
            primary_ni_failed = False

        if primary_ni_failed:
            tier1_flags.append(primary_class)
        elif name in ("AMAROS", "ELIOT"):
            tier1_flags.append(primary_class)

        # Tier 2: Separate 10-Year Durability / Precision Watch (strictly post-primary-horizon!)
        durability_watch_10yr = False
        durability_note = "No 10-year durability warning"
        if (
            r["protocol_ni_passed_at_primary_horizon"] is True
            and float(r["ni_primary_horizon_yr"]) == 5.0
            and pd.notna(r["ni_abs_margin_pp"])
            and pd.notna(r["ard5_ci_hi_published"])
            and pd.notna(r["ard10_ci_hi_published"])
        ):
            if float(r["ard5_ci_hi_published"]) <= float(r["ni_abs_margin_pp"]) < float(r["ard10_ci_hi_published"]):
                durability_watch_10yr = True
                durability_note = (
                    f"5-yr protocol NI PASSED (UL +{r['ard5_ci_hi_published']:.2f} pp <= {r['ni_abs_margin_pp']:.1f} pp); "
                    f"10-yr durability/precision watch (10-yr ARD {r['ard10_pp']:+.2f} pp, UL +{r['ard10_ci_hi_published']:.2f} pp > 5-yr reference — NOT formal NI failure)"
                )
        elif name == "ELIOT":
            durability_watch_10yr = True
            durability_note = "10-yr local-control loss: IBTR 8.1% vs 1.1% (+7.00 pp; 10-yr HR 4.62, 95% CI 2.68-7.95; no prespecified 10-yr protocol ceiling)"
        elif name == "AMAROS":
            durability_note = "10-yr axillary recurrence 1.82% vs 0.93% (+0.89 pp; 10-yr HR 1.71, 95% CI 0.67-4.39)"

        def _f(v):
            return None if pd.isna(v) else float(v)

        ni_audit_rows.append({
            "trial_name": name,
            "track": r["track"],
            "design_type": r["design_type"],
            "primary_ep": r["primary_ep"],
            "is_local_rec_ep": bool(any(k in str(r["primary_ep"]).lower() for k in ("ibtr", "local", "axillary"))),
            "ni_primary_horizon_yr": _f(r["ni_primary_horizon_yr"]),
            "plan_ctrl_prim_pct": _f(r["plan_ctrl_prim_pct"]),
            "obs_ctrl_prim_pct": _f(r["obs_ctrl_prim_pct"]),
            "plan_obs_horizon_matched": bool(r["plan_obs_horizon_matched"]),
            "deflation_ratio": _f(r["ctrl_event_deflation_ratio"]),
            "ni_hr_margin": _f(r["ni_hr_margin"]),
            "ni_abs_margin_pp": _f(r["ni_abs_margin_pp"]),
            "implied_abs_from_hr_pp": _f(r["implied_abs_margin_from_hr_pp"]),
            "implied_hr_from_abs": _f(r["implied_hr_margin_from_abs"]),
            "implied_hr_over_prespecified_hr": None if ratio is None else round(ratio, 2),
            "primary_abs_margin_met": abs_met,
            "primary_hr_test_met": hr_met,
            "protocol_ni_verdict": r["protocol_ni_verdict"],
            "tier1_primary_ni_failed": primary_ni_failed,
            "tier1_dual_margin_incompatibility": ("Constant-hazard dual-margin divergence (>=2x)" in tier1_flags),
            "tier1_stratum_dependent": stratum_split,
            "tier1_summary": "; ".join(tier1_flags) if tier1_flags else primary_class,
            "tier2_10yr_durability_watch": durability_watch_10yr,
            "tier2_durability_note": durability_note,
        })

    ni_df = pd.DataFrame(ni_audit_rows)
    ni_df.to_csv(RES_DIR / "v32_ni_durability_audit.csv", index=False)

    matched_defl = ni_df[ni_df["plan_obs_horizon_matched"] & ni_df["deflation_ratio"].notna()]["deflation_ratio"].to_numpy()
    matched_lr_defl = ni_df[ni_df["plan_obs_horizon_matched"] & ni_df["deflation_ratio"].notna() & ni_df["is_local_rec_ep"]]["deflation_ratio"].to_numpy()
    assert len(matched_defl) == 8, f"Expected 8 horizon-matched deflation trials, got {len(matched_defl)}"
    assert len(matched_lr_defl) == 5, f"Expected 5 local-recurrence horizon-matched trials, got {len(matched_lr_defl)}"

    # 5. Export Z0011 nonparametric RMTL + SCAN-B RFi patient CSV for R verification
    z0011_rmtl = nonparametric_z0011_rmtl()
    n_scanb_rfi = export_scanb_rfi_csv()

    # 6. Write outputs
    out_json = {
        "version": "v3.2.1_Arbitrated_BJS_3000w",
        "corpus_summary": {
            "total_pure_rcts": 23,
            "total_registry_n": 49459,
            "registered_19_trials_n": 45910,
            "pre_registry_4_trials_published_n": 3549,
            "total_published_randomized_n": int(df["randomized_n"].sum()),
            "ctgov_16_randomized_n": 38470,
            "uk_isrctn_3_rcts_n": 7440,
            "published_4_track2_rcts_n": 3549,
            "total_pub_primary_analyzed_n": int(df["pub_itt_n"].sum()),
            "non_randomized_in_pool": 0,
            "lumina_quarantined_n": 500,
            "native_5yr_observed_rcts_count": int(df["ard5_pp"].notna().sum()),
            "native_8yr_observed_rcts_count": int(df["ard8_pp"].notna().sum()),
            "native_10yr_observed_rcts_count": int(df["ard10_pp"].notna().sum()),
            "published_10yr_ard_ci_rcts_count": int(df["ard10_has_published_ci"].sum()),
            "paired_monotonic_5_to_10yr_delta_late_count": len(delta_late_audit),
            "formal_oncologic_ni_equiv_rcts_count": int(len(ni_df)),
            "scanb_rfi_patients_exported": n_scanb_rfi,
            "integrity_assertions": {
                "zero_eff_frac_multipliers": True,
                "zero_single_exponential_cif_inverted_rmst": True,
                "zero_5yr_margin_declared_10yr_formal_ni_failure": True,
                "published_os_hr_filter_applied": True,
                "import_low_exact_published_ards_used": True,
            },
        },
        "track_meta_analyses": track_meta,
        "monotonic_5_to_10yr_delta_late_audit": delta_late_audit,
        "prime_ii_nonmonotonic_audit": prime_ii_nonmonotonic_audit,
        "nonparametric_z0011_rmtl": z0011_rmtl,
        "nonparametric_monotone_rmtl_bounds_9rcts": rmtl_monotone_bounds,
        "ni_two_tier_audit_summary": {
            "n_formal_oncologic_ni_equiv_rcts": int(len(ni_df)),
            "n_horizon_matched_plan_vs_obs": int(len(matched_defl)),
            "n_below_planned_ctrl_rate": int(np.sum(matched_defl < 1.0)),
            "median_ctrl_deflation_ratio": round(float(np.median(matched_defl)), 3),
            "iqr_ctrl_deflation_ratio": [round(float(np.percentile(matched_defl, 25)), 3), round(float(np.percentile(matched_defl, 75)), 3)],
            "local_rec_only_n_matched": int(len(matched_lr_defl)),
            "local_rec_only_n_below_plan": int(np.sum(matched_lr_defl < 1.0)),
            "local_rec_only_median_ratio": round(float(np.median(matched_lr_defl)), 3),
            "rapid_exclusion_note": "RAPID planned 5-yr control IBTR (1.5%) vs published 8-yr primary control IBTR (2.8%) excluded from same-horizon deflation ratio to prevent exponential back-projection.",
            "tier1_primary_ni_failed_trials": list(ni_df.loc[ni_df["tier1_primary_ni_failed"], "trial_name"]),
            "tier1_dual_margin_incompatibility_trials": list(ni_df.loc[ni_df["tier1_dual_margin_incompatibility"], "trial_name"]),
            "tier1_stratum_dependent_trials": list(ni_df.loc[ni_df["tier1_stratum_dependent"], "trial_name"]),
            "tier2_10yr_durability_watch_passed_5yr_ni_trials": list(
                ni_df.loc[ni_df["tier2_10yr_durability_watch"] & (~ni_df["tier1_primary_ni_failed"]), "trial_name"]
            ),
            "trials": ni_audit_rows,
        },
    }

    (RES_DIR / "v32_module1to3_rcts_meta_ni.json").write_text(json.dumps(out_json, indent=2), encoding="utf-8")
    (RES_DIR / "v32_reml_inputs_for_r.json").write_text(json.dumps(reml_inputs_for_r, indent=2), encoding="utf-8")

    # Sanity assertions
    assert out_json["corpus_summary"]["native_10yr_observed_rcts_count"] == 11
    assert out_json["corpus_summary"]["native_8yr_observed_rcts_count"] == 3
    assert out_json["corpus_summary"]["published_10yr_ard_ci_rcts_count"] == 3
    assert out_json["corpus_summary"]["paired_monotonic_5_to_10yr_delta_late_count"] == 9
    assert prime_ii_nonmonotonic_audit is not None

    print("=== v3.2 MODULE 1-3 COMPLETE (ZERO eff_frac, ZERO CIF-inverted RMST) ===")
    print("Corpus:", json.dumps(out_json["corpus_summary"], indent=2))
    print("\n--- TRACK META-ANALYSES (VERIFIED-VARIANCE REML/HKSJ ONLY) ---")
    for gname, res in track_meta.items():
        print(f"\n[{gname}] k={res['n_rcts']}, regN={res['reg_n_total']:,}, pubN={res['pub_itt_n_total']:,}")
        print(f"  10-yr observed ARDs (k={res['observed_10yr_ard_summary']['k']}): {list(zip(res['observed_10yr_ard_summary']['trials'], res['observed_10yr_ard_summary']['values_pp']))} | med={res['observed_10yr_ard_summary']['median_pp']} | N-wt={res['observed_10yr_ard_summary']['n_weighted_mean_pp']}")
        if res["verified_ci_5yr_ard_reml"]:
            m = res["verified_ci_5yr_ard_reml"]
            print(f"  Verified-CI 5-yr ARD REML (k={m['k']}): {m['reml_est_pp']:+.2f} pp (REML {m['reml_ci_lo_pp']:+.2f} to {m['reml_ci_hi_pp']:+.2f}; HKSJ {m['hksj_ci_lo_pp']:+.2f} to {m['hksj_ci_hi_pp']:+.2f}, I2={m['I2_reml']}%)")
        if res["verified_ci_10yr_ard_reml"]:
            m = res["verified_ci_10yr_ard_reml"]
            print(f"  Verified-CI 10-yr ARD REML (k={m['k']}): {m['reml_est_pp']:+.2f} pp (REML {m['reml_ci_lo_pp']:+.2f} to {m['reml_ci_hi_pp']:+.2f}; HKSJ {m['hksj_ci_lo_pp']:+.2f} to {m['hksj_ci_hi_pp']:+.2f}, I2={m['I2_reml']}%)")
        for hk in ("lrr_hr_published_reml", "os_hr_reml", "dfs_hr_reml"):
            m = res.get(hk)
            if m:
                print(f"  {hk:24s} (k={m['k']}): HR={m['hr']:.3f} (REML {m['reml_ci_lo']:.3f}-{m['reml_ci_hi']:.3f}; HKSJ {m['hksj_ci_lo']:.3f}-{m['hksj_ci_hi']:.3f}, I2={m['I2_reml']}%, P={m['reml_p']:.4g})")
    print("\n--- 9 MONOTONIC 5->10-YR DELTA_LATE ---")
    for d in delta_late_audit:
        c0 = d["correlation_bounded_intervals"]["rho_0.0"]
        c8 = d["correlation_bounded_intervals"]["rho_0.8"]
        print(f"  {d['trial_name']:22s} | 5y={d['ard5_pp']:+.2f} -> 10y={d['ard10_pp']:+.2f} | delta_late={d['delta_late_pp']:+.2f} | pubCI={d['both_published_ci']} | rho0=({c0['ci_lo']:+.2f},{c0['ci_hi']:+.2f}) rho0.8=({c8['ci_lo']:+.2f},{c8['ci_hi']:+.2f})")
    print("\n--- TWO-TIER NI AUDIT ---")
    s = out_json["ni_two_tier_audit_summary"]
    print(f"  Horizon-matched plan vs obs: {s['n_below_planned_ctrl_rate']}/{s['n_horizon_matched_plan_vs_obs']} below plan, median={s['median_ctrl_deflation_ratio']} (IQR {s['iqr_ctrl_deflation_ratio']})")
    print(f"  Tier 1 Primary NI failed: {s['tier1_primary_ni_failed_trials']}")
    print(f"  Tier 1 Dual-margin >=2x: {s['tier1_dual_margin_incompatibility_trials']}")
    print(f"  Tier 1 Stratum-dependent: {s['tier1_stratum_dependent_trials']}")
    print(f"  Tier 2 10-yr durability watch (5-yr NI PASSED): {s['tier2_10yr_durability_watch_passed_5yr_ni_trials']}")
    print("\n--- NONPARAMETRIC Z0011 RMTL ---")
    print(json.dumps(z0011_rmtl, indent=2))


if __name__ == "__main__":
    main()

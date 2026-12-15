#!/usr/bin/env python3
"""
Generate publication figures for Study.
Times New Roman, no background gridlines, 170 mm vector PDFs.
"""
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tnr_nogrid_mpl
tnr_nogrid_mpl.apply()

import shutil
from decimal import Decimal, ROUND_HALF_UP
import json
import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK" / "01_raw_data"
RES_DIR = BASE_DIR / "_WORK" / "03_results"
FIG_WORK = BASE_DIR / "_WORK" / "04_figures"
PREV_DIR = FIG_WORK / "previews"
SUB_FIG = BASE_DIR / "SUBMISSION" / "figures_universal" / "Figure"
JAMA_FIG = BASE_DIR / "SUBMISSION" / "figures_reach" / "Figure"
for d in (FIG_WORK, PREV_DIR, SUB_FIG, JAMA_FIG):
    d.mkdir(parents=True, exist_ok=True)

W_IN = 170.0 / 25.4  # Exact 170.0 mm

C_T1 = "#1B4F72"
C_T2 = "#C0392B"
C_T3A = "#117A65"
C_T3B = "#D35400"
C_LUM = "#6C3483"
C_GRAY = "#566573"
C_GOLD = "#B7791F"


def fmt_hu(val: float, dec: int = 2) -> str:
    q = Decimal("1") if dec == 0 else Decimal("1." + "0" * dec)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))


def fmt_signed(val: float, dec: int = 2) -> str:
    q = Decimal("1") if dec == 0 else Decimal("1." + "0" * dec)
    d = Decimal(str(abs(val))).quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        return str(d)
    if val < 0:
        return f"\u2212{d}"
    return f"+{d}"


def clean_axes(ax, grid_axis="x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.set_axisbelow(True)


def save_main_pdf(fig, name: str):
    pdf_path = SUB_FIG / f"{name}.pdf"
    work_pdf = FIG_WORK / f"{name}.pdf"
    jama_pdf = JAMA_FIG / f"{name}.pdf"
    fig.savefig(work_pdf, format="pdf")
    fig.savefig(PREV_DIR / f"{name}.png", format="png", dpi=300)
    plt.close(fig)
    shutil.copy2(work_pdf, pdf_path)
    if name in {"Figure_1", "Figure_2", "Figure_3"}:
        shutil.copy2(work_pdf, jama_pdf)
    print(f"Saved {work_pdf.name} (byte-identical sync) + preview PNG")


def save_word_vector(fig, destination):
    # Standalone Word vector export. No changes to the PDF and 300 dpi PNG masters.
    with mpl.rc_context({"svg.fonttype": "none", "svg.hashsalt": "study"}):
        fig.savefig(destination, format="svg", metadata={"Date": None})
    plt.close(fig)


def load_data():
    master = json.loads((RES_DIR / "master_results.json").read_text(encoding="utf-8"))
    trials = pd.read_csv(RES_DIR / "trials_23rcts_verified_master.csv")
    ni_df = pd.read_csv(RES_DIR / "ni_margin_fragility_audit.csv")
    return master, trials, ni_df


# =============================================================================
# FIGURE 1: Three-Track 5-Year vs 10-Year LRR ARD Forest & OS Decoupling
# =============================================================================
def make_figure_1(master, trials):
    fig = plt.figure(figsize=(W_IN, 7.75))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.60, 1.0], left=0.22, right=0.98, top=0.93, bottom=0.115, wspace=0.14)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])

    tm = master["module1to3_rcts_meta_ni"]["track_meta_analyses"]

    blocks = [
        ("Track 1: Axillary / Post-NST Omission (8 RCTs, N=23,427)",
         trials[trials["track"] == "Track 1"],
         tm["Track 1: Axillary/Post-NST Omission"], C_T1),
        ("Track 2: Randomized RT Omission (5 RCTs, N=4,875)",
         trials[trials["track"] == "Track 2"],
         tm["Track 2: Randomized RT Omission"], C_T2),
        ("Track 3A: EBRT/Brachy PBI & Hypo WBI (8 RCTs, N=16,401)",
         trials[trials["subgroup"] == "Track 3A: EBRT/Brachy PBI & Hypo WBI"],
         tm["Track 3A: EBRT/Brachy PBI & Hypo WBI"], C_T3A),
        ("Track 3B: Single-Dose IORT (2 RCTs, N=4,756)",
         trials[trials["subgroup"] == "Track 3B: Single-Dose IORT"],
         tm["Track 3B: Single-Dose IORT"], C_T3B),
    ]

    row_items = []
    for hdr, gdf, meta, col in blocks:
        row_items.append({"type": "header", "label": hdr, "color": col})
        for _, r in gdf.iterrows():
            row_items.append({"type": "trial", "row": r, "color": col})
        row_items.append({"type": "summary", "meta": meta, "color": col})
        row_items.append({"type": "spacer"})
    row_items = row_items[:-1]

    n_rows = len(row_items)
    y_positions = np.arange(n_rows)[::-1]

    clean_axes(axA, "x")
    clean_axes(axB, "x")
    axA.axvline(0.0, color="#333333", lw=0.8, ls="--", zorder=1)
    axA.axvspan(-2.5, 2.5, color="#EBF5FB", alpha=0.5, zorder=0)
    axB.axvline(1.0, color="#333333", lw=0.8, ls="--", zorder=1)

    for y, item in zip(y_positions, row_items):
        tp = item["type"]
        if tp == "spacer":
            continue
        elif tp == "header":
            axA.text(-5.2, y, item["label"], fontsize=6.8, fontweight="bold", color=item["color"],
                     va="center", ha="left", bbox=dict(facecolor="white", edgecolor="none", pad=0.65), zorder=4)
            axA.axhline(y - 0.55, color=item["color"], lw=0.45, alpha=0.35)
            axB.axhline(y - 0.55, color=item["color"], lw=0.45, alpha=0.35)
        elif tp == "trial":
            r = item["row"]
            col = item["color"]
            tname = (r["trial_name"]
                     .replace("NSABP B-39/RTOG 0413", "NSABP B-39")
                     .replace("NSABP B-51/RTOG 1304", "NSABP B-51")
                     .replace("OCOG Hypofractionation", "OCOG Hypo")
                     .replace("APBI-IMRT-Florence", "APBI Florence"))
            axA.text(-6.1, y, tname, fontsize=6.4, va="center", ha="right", color="#1A1A1A")

            has5 = pd.notna(r["ard5_pp"])
            has10 = pd.notna(r["ard10_pp"])
            has8 = pd.notna(r["ard8_pp"]) if "ard8_pp" in r.index else False
            if has5:
                a5, lo5, hi5 = r["ard5_pp"], r["ard5_lo"], r["ard5_hi"]
                axA.errorbar(a5, y + 0.14 if (has10 or has8) else y,
                             xerr=[[a5 - lo5], [hi5 - a5]], fmt="o", ms=3.4, mfc="white", mec=col,
                             ecolor=col, elinewidth=0.75, capsize=1.5, mew=0.9, zorder=3)
            if has10:
                a10, lo10, hi10 = r["ard10_pp"], r["ard10_lo"], r["ard10_hi"]
                axA.errorbar(a10, y - 0.16 if has5 else y,
                             xerr=[[a10 - lo10], [hi10 - a10]], fmt="s", ms=3.5, mfc=col, mec=col,
                             ecolor=col, elinewidth=0.95, capsize=1.5, zorder=4)
            elif has8:
                a8, lo8, hi8 = r["ard8_pp"], r["ard8_lo"], r["ard8_hi"]
                axA.errorbar(a8, y - 0.16 if has5 else y,
                             xerr=[[a8 - lo8], [hi8 - a8]], fmt="D", ms=3.3, mfc="white", mec=col,
                             ecolor=col, elinewidth=0.85, capsize=1.5, zorder=4)
            elif not has5:
                if r["trial_name"] == "SENOMAC":
                    note = "LRR not reported (5-yr RFS 89.7% vs 88.7%)"
                elif r["trial_name"] == "BASO II":
                    note = "Annualized rates only; excluded from ARD pool"
                else:
                    note = "Counts at median 7.6 yr; excluded from ARD pools"
                axA.text(0.8, y, note, fontsize=6.0, style="italic", color=col, va="center", ha="left", zorder=4)

            if pd.notna(r["os_hr"]):
                hr, hlo, hhi = r["os_hr"], r["os_hr_lo"], r["os_hr_hi"]
                if r["trial_name"] == "ACOSOG Z0011":
                    # The published OS interval is one-sided (PMID 28898379, Table 2).
                    # Its lower end is zero, outside the logarithmic plot.
                    axB.plot([0.45, hhi], [y, y], lw=0.85, color=col, zorder=3)
                    for x, marker, ms in ((0.45, "<", 3.1), (hr, "^", 3.5), (hhi, "|", 3.2)):
                        axB.plot(x, y, marker, ms=ms, color=col, zorder=4)
                    axB.text(2.42, y, "1-sided 95% CI", fontsize=6.0, color=col,
                             ha="right", va="center")
                else:
                    axB.errorbar(hr, y, xerr=[[hr - hlo], [hhi - hr]], fmt="^", ms=3.5,
                                 mfc=col, mec=col, ecolor=col, elinewidth=0.85, capsize=1.5, zorder=3)
            else:
                axB.text(1.0, y, "NR", fontsize=6.1, color="#777777", va="center", ha="center",
                         bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.95), zorder=4)
        elif tp == "summary":
            meta = item["meta"]
            col = item["color"]
            is_t3b = (col == C_T3B)
            axA.axhspan(y - 0.44, y + 0.44, color=col, alpha=0.07, zorder=0)
            axB.axhspan(y - 0.44, y + 0.44, color=col, alpha=0.07, zorder=0)
            row_lbl = "5-yr pool / ELIOT 10-yr" if is_t3b else "Pooled 5-yr / 10-yr"
            axA.text(-6.1, y, row_lbl, fontsize=6.2, fontweight="bold", va="center", ha="right", color=col)
            m5 = meta["lrr_5yr_ard_pp"]
            d5_x = [m5["ci_lo"], m5["est"], m5["ci_hi"], m5["est"]]
            d5_y = [y + 0.16, y + 0.34, y + 0.16, y - 0.02]
            axA.fill(d5_x, d5_y, facecolor="white", edgecolor=col, lw=1.0, zorder=5)
            m10 = meta.get("lrr_10yr_ard_pp")
            if m10:
                d10_x = [m10["ci_lo"], m10["est"], m10["ci_hi"], m10["est"]]
                d10_y = [y - 0.18, y + 0.0, y - 0.18, y - 0.36]
                axA.fill(d10_x, d10_y, facecolor=col, edgecolor=col, lw=0.8, zorder=6)
                k10_tag = " (k=1)" if m10.get("k") == 1 else ""
                lbl_a = f"5y: {fmt_signed(m5['est'], 2)} | 10y: {fmt_signed(m10['est'], 2)}{k10_tag}"
            else:
                lbl_a = f"5y: {fmt_signed(m5['est'], 2)}"
            axA.text(20.1, y, lbl_a, fontsize=6.0, fontweight="bold", color=col, va="center", ha="right")

            mos = meta.get("os_hr")
            if mos:
                dx = [mos["ci_lo"], mos["hr"], mos["ci_hi"], mos["hr"]]
                dy = [y, y + 0.28, y, y - 0.28]
                axB.fill(dx, dy, facecolor=col, edgecolor=col, lw=0.8, zorder=5)
                axB.text(2.42, y, f"{fmt_hu(mos['hr'], 2)} ({fmt_hu(mos['ci_lo'], 2)}–{fmt_hu(mos['ci_hi'], 2)})",
                         fontsize=6.0, fontweight="bold", color=col, va="center", ha="right")

    axA.set_xlim(-5.6, 20.5)
    axA.set_ylim(-0.9, n_rows - 0.2)
    axA.set_yticks([])
    axA.set_xlabel("LRR / IBTR Risk Difference, De-Escalated \u2212 Control (pp)", fontsize=7.2, fontweight="bold")
    axA.tick_params(axis="x", labelsize=6.8)
    axA.set_title("A   5-Year vs 10-Year LRR ARD (Within-Track Only)", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    axB.set_xscale("log")
    axB.set_xlim(0.42, 2.50)
    axB.set_xticks([0.5, 1.0, 1.5, 2.0])
    axB.set_xticklabels(["0.5", "1.0", "1.5", "2.0"])
    axB.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axB.set_ylim(-0.9, n_rows - 0.2)
    axB.set_yticks([])
    axB.set_xlabel("Overall Survival HR (95% CI, log scale)", fontsize=7.2, fontweight="bold")
    axB.tick_params(axis="x", labelsize=6.8)
    axB.set_title("B   Overall Survival Hazard Ratios", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    leg_handles = [
        mpl.lines.Line2D([], [], color="#333333", marker="o", mfc="white", ms=4.5, lw=0.9, label="5-yr observed LRR ARD (95% CI)"),
        mpl.lines.Line2D([], [], color="#333333", marker="s", mfc="#333333", ms=4.5, lw=0.9, label="10-yr observed LRR ARD (95% CI)"),
        mpl.lines.Line2D([], [], color="#333333", marker="D", mfc="white", ms=4.2, lw=0.9, label="8-yr native LRR ARD (not pooled at 10 yr)"),
        mpatches.Patch(facecolor="#EBF5FB", edgecolor="#AED6F1", label="Visual reference band (±2.5 pp)"),
        mpl.lines.Line2D([], [], color="#333333", marker="^", mfc="#333333", ms=4.5, lw=0.9, label="Overall survival HR (NR = not reported)"),
    ]
    fig.legend(handles=leg_handles, loc="lower center", ncol=2, frameon=False, fontsize=6.6,
               columnspacing=2.2, bbox_to_anchor=(0.56, 0.012))

    save_main_pdf(fig, "Figure_1")


# =============================================================================
# FIGURE 2: Early (0-5 yr) vs Late (5-10 yr) Hazard Drift (RCTs + SCAN-B)
# =============================================================================
def make_figure_2(master, trials):
    fig = plt.figure(figsize=(W_IN, 4.60))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.10, 1.0], left=0.085, right=0.98, top=0.87, bottom=0.16, wspace=0.52)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])

    mono = trials["lrr_trajectory_monotonic"].astype(str).str.lower().isin(["true", "1"])
    pdf = trials[mono].copy()
    col_map = {
        "Track 1": C_T1,
        "Track 2": C_T2,
        "Track 3A: EBRT/Brachy PBI & Hypo WBI": C_T3A,
        "Track 3B: Single-Dose IORT": C_T3B,
    }
    clean_axes(axA, "y")
    axA.axhline(0.0, color="#777777", lw=0.65, ls="--", zorder=1)
    axA.axhspan(-2.0, 2.5, color="#EBF5FB", alpha=0.45, zorder=0)

    # Clean non-overlapping right-side label positions (avoiding y=0 dashed line!)
    right_y_nudge = {
        "PRIME II": 8.85,
        "CALGB 9343": 7.95,
        "ELIOT": 6.95,
        "BASO II": 5.71,
        "GEC-ESTRO": 2.38,
        "APBI-IMRT-Florence": 1.56,
        "AMAROS": 0.92,
        "IMPORT LOW": 0.34,
        "OCOG Hypofractionation": -0.46,
        "ACOSOG Z0011": -1.04,
        "FAST-Forward": -1.66,
    }
    short_names = {
        "ACOSOG Z0011": "Z0011",
        "AMAROS": "AMAROS",
        "PRIME II": "PRIME II",
        "CALGB 9343": "CALGB 9343",
        "BASO II": "BASO II",
        "GEC-ESTRO": "GEC-ESTRO",
        "APBI-IMRT-Florence": "Florence",
        "OCOG Hypofractionation": "OCOG Hypo",
        "FAST-Forward": "FAST-Forward",
        "IMPORT LOW": "IMPORT LOW",
        "ELIOT": "ELIOT",
    }

    for _, r in pdf.iterrows():
        nm = r["trial_name"]
        col = col_map.get(r["subgroup"], col_map.get(r["track"], C_GRAY))
        y5, y10 = r["ard5_pp"], r["ard10_pp"]
        lw = 1.6 if r["track"] == "Track 2" or nm == "ELIOT" else 1.15
        axA.plot([0, 1], [y5, y10], color=col, lw=lw, alpha=0.9, zorder=3)
        axA.scatter([0], [y5], s=22, facecolor="white", edgecolor=col, lw=1.0, zorder=4)
        axA.scatter([1], [y10], s=24, facecolor=col, edgecolor=col, lw=0.8, zorder=5)
        yn = right_y_nudge.get(nm, float(y10))
        if abs(yn - y10) > 0.14:
            axA.plot([1.02, 1.08], [y10, yn], color=col, lw=0.5, alpha=0.6)
        axA.text(1.10, yn, f"{short_names.get(nm, nm)} ({fmt_signed(y10, 1)})", fontsize=6.2, color=col,
                 fontweight="bold" if (r["track"] == "Track 2" or nm in ("ELIOT", "GEC-ESTRO", "FAST-Forward")) else "normal",
                 va="center", ha="left")

    axA.set_xlim(-0.12, 1.88)
    axA.set_ylim(-2.2, 9.6)
    axA.set_xticks([0, 1])
    axA.set_xticklabels(["5-Year Readout\n(Years 0–5)", "10-Year Readout\n(Years 0–10)"], fontsize=6.9, fontweight="bold")
    axA.set_ylabel("Excess Local-Regional Recurrence ARD (pp)", fontsize=7.2, fontweight="bold")
    axA.tick_params(axis="y", labelsize=6.7)
    axA.set_title(f"A   Monotonic Observed 5-Year to 10-Year Pairs (n = {len(pdf)})", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    sb = master["module4_realworld_tef"]["scanb"]["strata_observed_outcomes"]
    strata_order = [
        ("INELIGIBLE_ALL_BROAD", "Known ineligible"),
        ("Z0011_SENOMAC", "Z0011 / SENOMAC\nT1–T2"),
        ("SOUND", "SOUND"),
        ("INSEMA_lowrisk", "INSEMA Low-Risk"),
        ("IMPORT_LOW_consensus", "IMPORT LOW PBI"),
        ("PRIME_II_strict66", "PRIME II (≥66 yr)"),
        ("LUMINA_external_pam50", "LUMINA Comparator"),
    ]
    clean_axes(axB, "x")
    y_idx = np.arange(len(strata_order))[::-1]
    h = 0.34
    for yi, (key, lbl) in zip(y_idx, strata_order):
        r0 = sb[key]["rfi_rate_0_5_pct_yr"]["rate_pct_yr"]
        r1 = sb[key]["rfi_rate_5_10_pct_yr"]["rate_pct_yr"]
        ratio = r1 / r0
        axB.barh(yi + h / 2, r0, height=h, color="#AEB6BF", edgecolor="#566573", lw=0.5, zorder=3)
        bar_c = C_T2 if ratio > 1.15 else C_GRAY
        axB.barh(yi - h / 2, r1, height=h, color=bar_c, edgecolor="#1A1A1A", lw=0.5, alpha=0.88, zorder=3)
        xmax = max(r0, r1)
        txt_c = C_T2 if ratio > 1.15 else "#333333"
        axB.text(xmax + 0.12, yi, f"{ratio:.2f}×", fontsize=6.4, fontweight="bold", color=txt_c, va="center")

    axB.set_yticks(y_idx)
    ylabels = []
    for key, lbl in strata_order:
        n0 = sb[key]["rfi_rate_0_5_pct_yr"]["at_risk"]
        n5 = sb[key]["rfi_rate_5_10_pct_yr"]["at_risk"]
        ylabels.append(f"{lbl}\n({n0:,} / {n5:,})")
    axB.set_yticklabels(ylabels, fontsize=6.4)
    axB.set_xlim(0, 8.6)
    axB.set_xlabel("RFi Events per 100 Person-Years", fontsize=7.2, fontweight="bold")
    axB.tick_params(axis="x", labelsize=6.7)
    all_fu = sb["ALL_FOLLOWUP"]
    n0 = all_fu["rfi_rate_0_5_pct_yr"]["at_risk"]
    n5 = all_fu["rfi_rate_5_10_pct_yr"]["at_risk"]
    axB.set_title(f"B   SCAN-B Recurrence Rates (n={n0:,})", fontsize=7.5, fontweight="bold", loc="left", pad=8)
    axB.text(-0.046, 1.03, "At risk, 0 / 5 y", transform=axB.transAxes, ha="right",
             va="bottom", fontsize=6.4, fontweight="bold")
    axB.text(0.97, 0.77, f"Overall at risk\n0 y: {n0:,}\n5 y: {n5:,}", transform=axB.transAxes,
             ha="right", va="top", color=C_GRAY, fontsize=6.6, linespacing=1.35)

    legB = [
        mpatches.Patch(facecolor="#AEB6BF", edgecolor="#566573", lw=0.5, label="Years 0–5 (early)"),
        mpatches.Patch(facecolor=C_T2, edgecolor="#1A1A1A", lw=0.5, alpha=0.88, label="Years 5–10 (ratio >1.15×)"),
        mpatches.Patch(facecolor=C_GRAY, edgecolor="#1A1A1A", lw=0.5, alpha=0.88, label="Years 5–10 (ratio ≤1.15×)"),
    ]
    axB.legend(handles=legB, loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=6.0)

    legA = [
        mpl.lines.Line2D([], [], color=C_T1, lw=1.5, label="Track 1: Axillary"),
        mpl.lines.Line2D([], [], color=C_T2, lw=1.6, label="Track 2: RT Omission"),
        mpl.lines.Line2D([], [], color=C_T3A, lw=1.5, label="Track 3A: EBRT/Brachy/Hypo"),
        mpl.lines.Line2D([], [], color=C_T3B, lw=1.6, label="Track 3B: Single-Dose IORT"),
    ]
    fig.legend(handles=legA, loc="lower center", ncol=4, frameon=False, fontsize=6.5, bbox_to_anchor=(0.52, 0.012))

    save_main_pdf(fig, "Figure_2")


# =============================================================================
# FIGURE 3: Non-Inferiority Margin Control Deflation & Flip-Zone Contour Map
# =============================================================================
def make_figure_3(master, trials, ni_df):
    fig = plt.figure(figsize=(W_IN, 4.70))
    gs = gridspec.GridSpec(1, 2, width_ratios=[0.95, 1.25], left=0.135, right=0.98, top=0.88, bottom=0.22, wspace=0.28)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])

    # Panel A: Control Event Rate Deflation Ratio across 9 verbatim-verified NI/Equiv trials
    defl = ni_df[ni_df["deflation_ratio"].notna()].sort_values("deflation_ratio", ascending=True).copy()
    clean_axes(axA, "x")
    axA.axvline(1.0, color="#333333", lw=0.9, ls="--", zorder=1)
    axA.axvline(0.52, color=C_T2, lw=0.85, ls=":", zorder=1)
    y_pos = np.arange(len(defl))

    for yi, (_, r) in zip(y_pos, defl.iterrows()):
        val = r["deflation_ratio"]
        col = C_T2 if val < 0.50 else (C_T3B if val < 1.0 else C_T3A)
        axA.hlines(yi, 0, val, color=col, lw=1.8, zorder=3)
        axA.scatter([val], [yi], s=30, color=col, edgecolor="white", lw=0.6, zorder=4)
        axA.text(val + 0.04, yi, f"{fmt_hu(val, 2)}× ({fmt_hu(r['obs_ctrl_pct'], 2).removesuffix('0')}%/{fmt_hu(r['plan_ctrl_pct'], 1)}%)",
                 fontsize=6.1, va="center", ha="left", color="#1A1A1A",
                 bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.92), zorder=5)

    short_ni = [n.replace("NSABP B-39/RTOG 0413", "NSABP B-39").replace("ACOSOG Z0011", "Z0011") for n in defl["trial_name"]]
    axA.set_yticks(y_pos)
    axA.set_yticklabels(short_ni, fontsize=6.6, fontweight="bold")
    axA.set_xlim(0.0, 1.80)
    axA.set_xlabel("Observed / Planned Control Event Ratio", fontsize=7.2, fontweight="bold")
    axA.tick_params(axis="x", labelsize=6.7)
    axA.set_title("A   Control Event Rate Deflation (7/9 < 1.0×)", fontsize=7.5, fontweight="bold", loc="left", pad=8)
    axA.text(1.06, 0.25, "Median = 0.52×\n(IQR 0.41–0.91)", fontsize=6.2, fontweight="bold", color=C_T2,
             va="bottom", ha="left", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_T2, lw=0.6))

    # Panel B: Analytical NI Verdict Flip-Zone Contour Map
    p0_grid = np.geomspace(0.3, 18.0, 300)
    p0_frac = p0_grid / 100.0
    ard_hr15 = (1.0 - (1.0 - p0_frac) ** 1.50 - p0_frac) * 100.0
    ard_hr20 = (1.0 - (1.0 - p0_frac) ** 2.00 - p0_frac) * 100.0
    ard_abs25 = np.full_like(p0_grid, 2.5)

    clean_axes(axB, None)

    mask_ff = ard_hr15 < ard_abs25
    axB.fill_between(p0_grid[mask_ff], ard_hr15[mask_ff], ard_abs25[mask_ff],
                     color="#FADBD8", alpha=0.55, zorder=1)
    axB.fill_between(p0_grid, 2.5, 8.2, where=(p0_grid <= 5.0), color="#FCF3CF", alpha=0.45, zorder=1)

    axB.plot(p0_grid, ard_hr15, color=C_T1, lw=1.4, ls="-", zorder=3)
    axB.plot(p0_grid, ard_hr20, color=C_T3A, lw=1.2, ls="--", zorder=3)
    axB.axhline(2.5, color=C_T2, lw=1.3, ls="-.", zorder=3)
    axB.axhline(0.0, color="#666666", lw=0.6, ls=":", zorder=2)

    # Zone watermarks cleanly placed in open space (zero overlap with arrows/points)
    axB.text(0.36, 2.38, "HR 1.50 < +2.5 pp zone", fontsize=6.0, style="italic", color="#922B21", va="top", ha="left")
    axB.text(2.30, 7.60, "Above +2.5 pp\nreference line", fontsize=6.0, style="italic", color="#9A7D0A", va="top", ha="center")

    # Trial points with ZERO curve/line collision (clean open whitespace + leader arrows where needed)
    pts_direct = [
        ("AMAROS (5y)", 0.43, 0.76, C_T1, (-13, 9), "left"),
        ("ELIOT (5y)", 0.50, 3.70, C_T3B, (7, 0), "left"),
        ("ELIOT (10y)", 1.10, 7.00, C_T3B, (-7, 0), "right"),
        ("IMPORT LOW (5y)", 1.10, -0.60, C_T3A, (0, -11), "center"),
        ("FAST-Forward (5y)", 2.10, -0.70, C_T3A, (6, -1), "left"),
        ("NSABP B-39 (10y)", 3.90, 0.70, C_T1, (7, 0), "left"),
        ("Z0011 (5y mortality)", 8.20, -0.70, C_T1, (0, -11), "center"),
    ]
    axB.annotate("", xy=(1.10, 7.00), xytext=(0.50, 3.70),
                 arrowprops=dict(arrowstyle="->", color=C_T3B, lw=1.1, ls="--"), zorder=4)
    axB.annotate("", xy=(1.58, 1.93), xytext=(0.92, 0.52),
                 arrowprops=dict(arrowstyle="->", color=C_T3A, lw=1.1, ls="--"), zorder=4)

    for lbl, x, y, col, off, ha in pts_direct:
        mk = "D" if lbl in ("AMAROS (5y)", "ELIOT (5y)", "ELIOT (10y)", "IMPORT LOW (5y)") else "o"
        axB.scatter([x], [y], s=28, marker=mk, facecolor=col, edgecolor="white", lw=0.6, zorder=5)
        axB.annotate(lbl, xy=(x, y), xytext=off, textcoords="offset points",
                     fontsize=6.1, fontweight="bold" if mk == "D" else "normal", color=col, ha=ha, va="center",
                     bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85), zorder=6)

    # 3 dense-zone points placed cleanly in open whitespace with crisp leader arrows
    # 1. TARGIT-A (0.95, 1.16) -> label cleanly centered in open pink space below watermark and above AMAROS
    axB.scatter([0.95], [1.16], s=28, marker="D", facecolor=C_T3B, edgecolor="white", lw=0.6, zorder=5)
    axB.annotate("TARGIT-A (5y)", xy=(0.95, 1.16), xytext=(0.69, 1.66), textcoords="data",
                 fontsize=6.1, fontweight="bold", color=C_T3B, ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", color=C_T3B, lw=0.65, shrinkA=2, shrinkB=3),
                 bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.88), zorder=6)
    # 2. GEC-ESTRO (10y) (1.58, 1.93) -> label in wide open yellow space above red line
    axB.scatter([1.58], [1.93], s=30, marker="D", facecolor=C_T3A, edgecolor="white", lw=0.6, zorder=5)
    axB.annotate("GEC-ESTRO (10y)", xy=(1.58, 1.93), xytext=(1.62, 3.08), textcoords="data",
                 fontsize=6.1, fontweight="bold", color=C_T3A, ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", color=C_T3A, lw=0.65, shrinkA=2, shrinkB=3),
                 bbox=dict(boxstyle="square,pad=0.10", fc="white", ec="none", alpha=0.88), zorder=6)
    # 3. GEC-ESTRO (5y) (0.92, 0.52) -> label cleanly below dotted y=0 line at (0.60, -0.48)
    axB.scatter([0.92], [0.52], s=28, marker="o", facecolor=C_T3A, edgecolor="white", lw=0.6, zorder=5)
    axB.annotate("GEC-ESTRO (5y)", xy=(0.92, 0.52), xytext=(0.60, -0.48), textcoords="data",
                 fontsize=6.1, color=C_T3A, ha="center", va="center",
                 arrowprops=dict(arrowstyle="-", color=C_T3A, lw=0.65, shrinkA=2, shrinkB=3),
                 bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.92), zorder=6)

    axB.set_xscale("log")
    axB.set_xlim(0.32, 16.0)
    axB.set_ylim(-1.6, 8.1)
    axB.set_xticks([0.5, 1, 2, 5, 10])
    axB.set_xticklabels(["0.5", "1", "2", "5", "10"])
    axB.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    axB.set_xlabel("Observed Control Event Rate (%, log scale)", fontsize=7.2, fontweight="bold")
    axB.set_ylabel("Observed Excess Risk ARD (pp)", fontsize=7.2, fontweight="bold")
    axB.tick_params(labelsize=6.7)
    axB.set_title("B   Absolute Difference Implied by a Fixed Hazard Ratio", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    # Clean bottom figure-level legend (zero collision with any data point!)
    legB = [
        mpl.lines.Line2D([], [], color=C_T1, lw=1.4, ls="-", label="Iso-HR = 1.50"),
        mpl.lines.Line2D([], [], color=C_T3A, lw=1.2, ls="--", label="Iso-HR = 2.00"),
        mpl.lines.Line2D([], [], color=C_T2, lw=1.3, ls="-.", label="Absolute ARD = +2.5 pp"),
        mpatches.Patch(facecolor="#FADBD8", edgecolor="#E6B0AA", label="HR 1.50 is tighter than 2.5 pp"),
        mpatches.Patch(facecolor="#FCF3CF", edgecolor="#F9E79F", label="Above the 2.5 pp reference"),
        mpl.lines.Line2D([], [], color="#333333", marker="D", ms=4.5, lw=0, label="Trial with a matched margin finding"),
    ]
    fig.legend(handles=legB, loc="lower center", ncol=3, frameon=False, fontsize=6.3,
               columnspacing=1.6, bbox_to_anchor=(0.55, 0.015))

    save_main_pdf(fig, "Figure_3")


# =============================================================================
# FIGURE 4: Real-World Trial Eligibility Fraction (TEF%) Cascades (SCAN-B & METABRIC)
# =============================================================================
def make_figure_4(master, *, word_vector=None):
    fig = plt.figure(figsize=(W_IN, 4.95))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.0], left=0.195, right=0.98, top=0.88, bottom=0.20, wspace=0.36)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])

    sb = master["module4_realworld_tef"]["scanb"]["primary_followup_cascades"]
    mb_bcsreq = master["module4_realworld_tef"]["metabric"]["cascades_all_documented_surgery_1955_bcs_required"]
    mb_bcsonly = master["module4_realworld_tef"]["metabric"]["cascades_bcs_only_785"]

    bars_a = [
        ("ANY_RCT_DEESC_BROAD", "Any RCT De-Escalation\n(Union Coverage)", "#2C3E50"),
        ("INSEMA_broad", "INSEMA Broad\n(T1–T2, N0)", C_T1),
        ("SOUND", "SOUND\n(T1 ≤20 mm, N0)", C_T1),
        ("INSEMA_lowrisk", "INSEMA Low-Risk\n(ER+/HER2−, G1–2)", C_T1),
        ("IMPORT_LOW_consensus", "IMPORT LOW / UK PBI\n(≥51 yr, ≤30 mm, N0, G1–2)", C_T3A),
        ("Z0011_SENOMAC", "Z0011 / SENOMAC\n(T1–T2, 1–3 LN+)", C_T1),
        ("PRIME_II_strict66", "PRIME II RT Omission\n(≥66 yr, ≤30 mm, N0, ER+)", C_T2),
        ("LUMINA_external_pam50", "LUMINA Comparator*\n(PAM50 Luminal A)", C_LUM),
        ("LUMINA_external_pam50_ki67low", "LUMINA Comparator*\n(+ Low Ki67)", C_LUM),
    ]
    clean_axes(axA, "x")
    y_a = np.arange(len(bars_a))[::-1]
    for yi, (k, lbl, col) in zip(y_a, bars_a):
        pct = sb[k]["final_pct"]
        n_v = sb[k]["final_n"]
        hatch = "///" if "LUMINA" in k else None
        axA.barh(yi, pct, height=0.66, color=col, alpha=0.86 if hatch is None else 0.72,
                 edgecolor="#1A1A1A", lw=0.5, hatch=hatch, zorder=3)
        axA.text(pct + 1.3, yi, f"{pct:.1f}% (n={n_v:,})", fontsize=6.3, fontweight="bold", color="#1A1A1A", va="center")

    axA.set_yticks(y_a)
    axA.set_yticklabels([x[1] for x in bars_a], fontsize=6.2)
    axA.set_xlim(0, 114)
    axA.set_xlabel("Trial-Eligible Fraction in SCAN-B (%, N=6,660)", fontsize=7.1, fontweight="bold")
    axA.tick_params(axis="x", labelsize=6.7)
    axA.set_title("A   SCAN-B National Cohort (N=6,660)", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    comp_items = [
        ("SOUND", "SOUND", "SOUND"),
        ("INSEMA", "INSEMA_broad", "INSEMA"),
        ("Z0011", "Z0011_SENOMAC", "Z0011_exact1to2"),
        ("SENOMAC", "SENOMAC_T1to3", "SENOMAC_exact1to2"),
        ("IMPORT LOW", "IMPORT_LOW_consensus", "IMPORT_LOW_consensus"),
        ("PRIME II", "PRIME_II_strict66", "PRIME_II"),
        ("LUMINA*", "LUMINA_external_pam50", "LUMINA_external"),
    ]
    clean_axes(axB, "x")
    y_b = np.arange(len(comp_items))[::-1]
    bh = 0.25
    z0011_req = mb_bcsreq["Z0011_exact1to2"]["final_pct"]
    for yi, (lbl, k_sb, k_mb) in zip(y_b, comp_items):
        v_sb = sb[k_sb]["final_pct"]
        v_mb_bcs = mb_bcsonly[k_mb]["final_pct"]
        v_mb_req = mb_bcsreq[k_mb]["final_pct"]
        axB.barh(yi + bh, v_sb, height=bh, color=C_T1, alpha=0.9, zorder=3)
        axB.barh(yi, v_mb_bcs, height=bh, color=C_T3A, alpha=0.9, zorder=3)
        axB.barh(yi - bh, v_mb_req, height=bh, color=C_GOLD, alpha=0.9, zorder=3)
        if lbl == "SENOMAC" and z0011_req:
            fold = v_mb_req / z0011_req
            axB.text(v_mb_req + 1.2, yi - bh, f"{v_mb_req:.1f}% ({fold:.1f}× Z0011)", fontsize=6.1, fontweight="bold", color=C_T2, va="center")
        elif lbl == "LUMINA*":
            axB.text(v_mb_req + 1.2, yi - bh, f"{v_mb_req:.1f}%", fontsize=6.1, fontweight="bold", color=C_LUM, va="center")

    axB.set_yticks(y_b)
    axB.set_yticklabels([x[0] for x in comp_items], fontsize=6.6, fontweight="bold")
    axB.set_xlim(0, 72)
    axB.set_xlabel("Eligible Population Share (%)", fontsize=7.1, fontweight="bold")
    axB.tick_params(axis="x", labelsize=6.7)
    axB.set_title("B   Eligibility by Cohort and Surgery", fontsize=7.5, fontweight="bold", loc="left", pad=8)

    # Bottom clean legend + footnote (zero overlap with bars!)
    legB = [
        mpatches.Patch(facecolor=C_T1, label="SCAN-B (N=6,660)"),
        mpatches.Patch(facecolor=C_T3A, label="METABRIC BCS-only (n=785)"),
        mpatches.Patch(facecolor=C_GOLD, label="METABRIC by trial surgery rule (N=1,955)"),
    ]
    fig.legend(handles=legB, loc="lower center", ncol=3, frameon=False, fontsize=6.3, bbox_to_anchor=(0.54, 0.052))
    fig.text(0.54, 0.015, "*LUMINA (NCT01791829) was an external comparator. SENOMAC allowed mastectomy. Z0011 required breast-conserving surgery (BCS).",
             fontsize=6.1, style="italic", color=C_LUM, ha="center", va="bottom")

    if word_vector is not None:
        return save_word_vector(fig, word_vector)
    save_main_pdf(fig, "Figure_4")


# =============================================================================
# FIGURE 5: 20-Year METABRIC Competing-Risk CIF, Age-65 Crossover, & Risk Transport
# =============================================================================
def make_figure_5(master, *, word_vector=None):
    fig = plt.figure(figsize=(W_IN, 5.75))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 1.0], left=0.085, right=0.975, top=0.93, bottom=0.095, hspace=0.42, wspace=0.28)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, :])

    m5 = master["module5_metabric_competing_risks"]
    dc = m5["death_cif_by_stratum"]

    # Panel A: 0-20 yr Aalen-Johansen Competing-Risk Curves
    clean_axes(axA, "y")
    p2 = dc["PRIME_II_ALL"]["curve"]
    in_c = dc["INELIGIBLE_ALL"]["curve"]
    h20p = dc["PRIME_II_ALL"]["horizons"]["yr20"]
    h10p = dc["PRIME_II_ALL"]["horizons"]["yr10"]
    h20i = dc["INELIGIBLE_ALL"]["horizons"]["yr20"]
    t_yr = np.array(p2["t_yr"])
    axA.plot(t_yr, p2["c2_pct"], color=C_GOLD, lw=2.0, ls="-", label=f"PRIME II: non-breast ({h20p['c2_pct']:.1f}% at 20 y)", zorder=4)
    axA.plot(t_yr, p2["c1_pct"], color=C_T2, lw=1.8, ls="-", label=f"PRIME II: breast cancer ({h20p['c1_pct']:.1f}% at 20 y)", zorder=4)
    axA.plot(t_yr, in_c["c1_pct"], color=C_T1, lw=1.7, ls="--", label=f"Known ineligible: breast cancer ({h20i['c1_pct']:.1f}% at 20 y)", zorder=3)
    axA.plot(t_yr, in_c["c2_pct"], color=C_GRAY, lw=1.3, ls=":", label=f"Known ineligible: non-breast ({h20i['c2_pct']:.1f}% at 20 y)", zorder=3)
    axA.axvline(10.0, color="#888888", lw=0.7, ls=":")
    axA.annotate(f"10 y PRIME II:\n{h10p['c2_pct']:.1f}% vs {h10p['c1_pct']:.1f}%", xy=(10.0, h10p["c2_pct"]), xytext=(11.3, 3.0),
                 fontsize=6.0, fontweight="bold", color=C_GOLD, va="bottom", ha="left",
                 arrowprops=dict(arrowstyle="->", color=C_GOLD, lw=0.8, connectionstyle="arc3,rad=-0.12"),
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_GOLD, lw=0.55, alpha=0.96), zorder=6)

    axA.set_xlim(0, 20.4)
    axA.set_ylim(0, 80)
    axA.set_xlabel("Years Since Initial Diagnosis", fontsize=7.1, fontweight="bold")
    axA.set_ylabel("Cumulative Incidence (%)", fontsize=7.1, fontweight="bold")
    axA.tick_params(labelsize=6.6)
    axA.set_title("A   20-Year Aalen–Johansen CIF (N = 1,980)", fontsize=7.4, fontweight="bold", loc="left", pad=7)
    axA.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    # Panel B: Observed age-band differences in competing mortality (n=686)
    age_cif = m5["lowrisk_er_n0_t30_age_cif"]
    bands = ["<50", "50-59", "60-64", "65-69", "70-74", ">=75"]
    band_lbls = ["<50", "50–59", "60–64", "65–69", "70–74", "≥75"]
    bcsm10 = [age_cif[b]["death_cif"]["horizons"]["yr10"]["c1_pct"] for b in bands]
    nbcm10 = [age_cif[b]["death_cif"]["horizons"]["yr10"]["c2_pct"] for b in bands]

    clean_axes(axB, "y")
    x = np.arange(len(bands))
    axB.plot(x, bcsm10, color=C_T2, lw=2.0, marker="o", ms=4.8, label="10-yr BCSM", zorder=4)
    axB.plot(x, nbcm10, color=C_GOLD, lw=2.0, marker="s", ms=4.8, label="10-yr NBCM", zorder=4)
    axB.fill_between(x[3:], bcsm10[3:], nbcm10[3:], color="#FEF9E7", alpha=0.85, zorder=1)
    axB.axvline(2.5, color=C_T1, lw=1.0, ls="--", zorder=2)
    axB.text(2.62, 46.8, "First band with\nNBCM > BCSM:\n65–69 years", fontsize=6.2, fontweight="bold", color=C_T1, va="top", ha="left")

    # Non-overlapping exact value annotations
    nb_off = [(0, 8), (0, -11), (0, -11), (0, 9), (-11, 8), (-4, 9)]
    bc_off = [(0, 8), (0, 8), (0, 8), (0, -11), (0, -11), (0, -11)]
    for xi, (b1, b2) in enumerate(zip(bcsm10, nbcm10)):
        axB.annotate(f"{b2:.1f}%", xy=(xi, b2), xytext=nb_off[xi], textcoords="offset points",
                     fontsize=6.1, fontweight="bold", color=C_GOLD, ha="center", va="center")
        axB.annotate(f"{b1:.1f}%", xy=(xi, b1), xytext=bc_off[xi], textcoords="offset points",
                     fontsize=6.1, fontweight="bold", color=C_T2, ha="center", va="center")

    axB.set_xticks(x)
    axB.set_xticklabels(band_lbls, fontsize=6.6, fontweight="bold")
    axB.set_xlim(-0.4, 5.45)
    axB.set_ylim(0, 49)
    axB.set_xlabel("Age at Diagnosis (Low-Risk ER+/N0/T≤30 mm)", fontsize=7.1, fontweight="bold")
    axB.set_ylabel("10-Year Cumulative Mortality (%)", fontsize=7.1, fontweight="bold")
    axB.tick_params(axis="y", labelsize=6.6)
    n_lowrisk = sum(age_cif[b]["n"] for b in bands)
    axB.set_title(f"B   Mortality by Age Group (n = {n_lowrisk})", fontsize=7.4, fontweight="bold", loc="left", pad=7)
    axB.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.1)

    # Panel C: observed competing mortality beside the trial absolute differences.
    # The marginal CIF is not converted into a cause-specific hazard.
    tr = m5["age_stratified_10yr_risk_transport"]
    tbands = ["50-59", "60-64", "65-69", "70-74", ">=75"]
    tlbls = [f"{lab}\n(n={tr[b]['n_metabric_lowrisk']})" for b, lab in zip(tbands, ["50–59", "60–64", "65–69", "70–74", "≥75"])]
    xc = np.arange(len(tbands))
    v_nbcm = [tr[b]["obs_10yr_nbcm_pct"] for b in tbands]
    v_bcsm = [tr[b]["obs_10yr_bcsm_pct"] for b in tbands]
    ard2 = tr["65-69"]["trial_track2_10yr_ard_pp"]
    ard3 = tr["65-69"]["trial_track3a_10yr_ard_pp"]
    ratios = [tr[b]["nbcm_to_excess_lrr_ratio"] for b in tbands]

    clean_axes(axC, "y")
    w = 0.36
    axC.bar(xc - w / 2, v_bcsm, width=w, color=C_T2, edgecolor="#1A1A1A", lw=0.45, label="Observed 10-year breast-cancer mortality", zorder=3)
    axC.bar(xc + w / 2, v_nbcm, width=w, color=C_GOLD, edgecolor="#1A1A1A", lw=0.45, label="Observed 10-year non-breast mortality", zorder=3)
    axC.axhline(ard2, color=C_T1, lw=1.15, ls="--", zorder=4, label=f"Track 2 10-year absolute difference ({ard2:.2f} pp)")
    axC.axhline(max(ard3, 0.0), color=C_T3A, lw=1.15, ls=":", zorder=4, label=f"Track 3A 10-year absolute difference ({ard3:.2f} pp)")
    for i, (b1, b2, ratio) in enumerate(zip(v_bcsm, v_nbcm, ratios)):
        axC.text(xc[i] - w / 2, b1 + 0.8, f"{b1:.1f}", fontsize=6.0, color=C_T2, ha="center", fontweight="bold", zorder=6)
        if b2 < ard2 + 1.2:
            # Place inside bar cleanly below dashed 8.42 pp line to avoid any line collision
            axC.text(xc[i] + w / 2, b2 * 0.48, f"{b2:.1f}", fontsize=6.0, color="white", ha="center", va="center", fontweight="bold", zorder=6)
        else:
            axC.text(xc[i] + w / 2, b2 + 0.8, f"{b2:.1f}", fontsize=6.0, color="#7D6608", ha="center", fontweight="bold", zorder=6)
        if isinstance(ratio, (int, float)):
            axC.text(xc[i], max(b1, b2) + 4.4, f"{ratio:.1f}×", fontsize=6.2, color=C_T1, ha="center", fontweight="bold", zorder=6)

    axC.set_xticks(xc)
    axC.set_xticklabels(tlbls, fontsize=6.7, fontweight="bold")
    axC.set_ylim(0, 52.0)
    axC.set_ylabel("10-Year Cumulative Mortality (%)", fontsize=7.1, fontweight="bold")
    axC.tick_params(axis="y", labelsize=6.6)
    axC.set_title("C   Competing Mortality and Trial Risk Differences at Ages ≥50 Years", fontsize=7.4, fontweight="bold", loc="left", pad=7)
    axC.text(0.99, 0.95, "Blue values: 10-yr NBCM ÷ Track 2 ARD (8.42 pp)", transform=axC.transAxes,
             fontsize=6.0, style="italic", color=C_T1, ha="right", va="top")
    axC.text(0.99, 1.045, "Ages <50 years (n=137) shown in B only", transform=axC.transAxes,
             fontsize=6.1, color=C_GRAY, ha="right", va="bottom")
    axC.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0, ncol=2)

    if word_vector is not None:
        return save_word_vector(fig, word_vector)
    save_main_pdf(fig, "Figure_5")


# =============================================================================
# SUPPLEMENTARY FIGURE S1: Leave-One-Out Sensitivity, Registry vs ITT N, & Z0011 Calibration
# =============================================================================
def make_figure_s1(master, trials, *, word_vector=None):
    fig = plt.figure(figsize=(W_IN, 4.75))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.05, 1.05, 1.0], left=0.145, right=0.98, top=0.87, bottom=0.15, wspace=0.46)
    axA = fig.add_subplot(gs[0, 0])
    axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[0, 2])

    tm = master["module1to3_rcts_meta_ni"]["track_meta_analyses"]
    loo2 = tm["Track 2: Randomized RT Omission"]["loo_10yr_ard"]
    loo3a = tm["Track 3A: EBRT/Brachy PBI & Hypo WBI"]["loo_10yr_ard"]
    loo1 = tm["Track 1: Axillary/Post-NST Omission"].get("loo_5yr_ard", [])

    clean_axes(axA, "x")
    axA.axvline(0.0, color="#666666", lw=0.7, ls="--")
    items = [("T1-5y", x) for x in loo1]
    if loo2:
        items.append(("SEP", None))
        items.extend(("T2", x) for x in loo2)
    if loo3a:
        items.append(("SEP", None))
        items.extend(("T3A", x) for x in loo3a)
    y_i = np.arange(len(items))[::-1]
    for yi, (grp, rec) in zip(y_i, items):
        if grp == "SEP":
            axA.axhline(yi, color="#CCCCCC", lw=0.6)
            continue
        col = {"T2": C_T2, "T1-5y": C_T1}.get(grp, C_T3A)
        est, lo, hi = rec["est"], rec["ci_lo"], rec["ci_hi"]
        axA.errorbar(est, yi, xerr=[[est - lo], [hi - est]], fmt="o", ms=3.8, color=col, elinewidth=1.0, capsize=1.8, zorder=3)
    lbls = []
    for grp, rec in items:
        if grp == "SEP":
            lbls.append("")
        else:
            nm = (rec["omitted"]
                  .replace("ACOSOG Z0011", "Z0011")
                  .replace("NSABP B-51/RTOG 1304", "NSABP B-51")
                  .replace("NSABP B-39/RTOG 0413", "NSABP B-39")
                  .replace("OCOG Hypofractionation", "OCOG Hypo")
                  .replace("APBI-IMRT-Florence", "Florence"))
            lbls.append(f"\u2212{nm}")
    axA.set_yticks(y_i)
    axA.set_yticklabels(lbls, fontsize=6.1)
    axA.set_xlabel("Leave-One-Out ARD (pp)", fontsize=7.0, fontweight="bold")
    axA.tick_params(axis="x", labelsize=6.5)
    axA.set_title("A   Leave-One-Out Sensitivity", fontsize=7.3, fontweight="bold", loc="left", pad=7)
    legS1 = [
        mpl.lines.Line2D([], [], color=C_T1, marker="o", ms=3.8, lw=1.0, label="Track 1 (5-yr)"),
        mpl.lines.Line2D([], [], color=C_T3A, marker="o", ms=3.8, lw=1.0, label="Track 3A (10-yr)"),
    ]
    axA.set_ylim(-0.7, len(items) + 1.1)
    axA.legend(handles=legS1, loc="upper left", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=6.0, ncol=1)

    diffs = trials[trials["reg_n"] != trials["pub_itt_n"]].copy()
    diffs["short"] = diffs["trial_name"].replace({
        "NSABP B-39/RTOG 0413": "NSABP B-39",
        "NSABP B-51/RTOG 1304": "NSABP B-51",
    })
    diffs = diffs.sort_values("reg_n", ascending=True)
    clean_axes(axB, "x")
    yb = np.arange(len(diffs))
    hb = 0.36
    axB.barh(yb + hb / 2, diffs["reg_n"] / 1000.0, height=hb, color="#AED6F1", edgecolor=C_T1, lw=0.5, label="Enrollment")
    axB.barh(yb - hb / 2, diffs["pub_itt_n"] / 1000.0, height=hb, color=C_T1, edgecolor="#1A1A1A", lw=0.5, label="Analyzed N")
    axB.set_yticks(yb)
    axB.set_yticklabels(diffs["short"], fontsize=6.1)
    axB.set_xlabel("Sample Size (Thousands)", fontsize=7.0, fontweight="bold")
    axB.tick_params(axis="x", labelsize=6.5)
    axB.set_title("B   Enrollment vs Analyzed N", fontsize=7.3, fontweight="bold", loc="left", pad=7)
    axB.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CCCCCC", fontsize=6.0)

    zb = master["module1to3_rcts_meta_ni"]["z0011_risk_table_benchmark"]
    clean_axes(axC, "y")
    ts = np.array(zb["timepoints_yr"])
    axC.plot(ts, zb["alnd_cuminc_pct"], color=C_GRAY, lw=1.6, marker="o", ms=4.2, label="ALND (Z0011)")
    axC.plot(ts, zb["slnd_cuminc_pct"], color=C_T1, lw=1.6, marker="s", ms=4.2, label="SLND (Z0011)")
    t_fine = np.linspace(0, 10, 100)
    def pw_curve(f5, f10):
        l1 = -math.log(1 - f5 / 100.0) / 5.0
        l2 = -math.log((1 - f10 / 100.0) / (1 - f5 / 100.0)) / 5.0
        s = np.where(t_fine <= 5.0, np.exp(-l1 * t_fine), np.exp(-5.0 * l1) * np.exp(-l2 * (t_fine - 5.0)))
        return (1.0 - s) * 100.0
    axC.plot(t_fine, pw_curve(4.0, 6.2), color=C_GRAY, lw=1.0, ls="--", alpha=0.8)
    axC.plot(t_fine, pw_curve(3.3, 5.3), color=C_T1, lw=1.0, ls="--", alpha=0.8, label="2-piece exp fit")
    axC.text(0.4, 6.75,
             f"4-int ΔRMST = +{zb['drmst10_4interval_mo']:.2f} mo\n"
             f"2-int = +{zb['drmst10_2interval_mo']:.2f} mo (err {zb['abs_error_2int_vs_4int_mo']:.2f})\n"
             f"1-exp = +{zb['drmst10_1exp_mo']:.2f} mo (err {zb['abs_error_1exp_vs_4int_mo']:.2f})",
             fontsize=6.0, color=C_T1, va="top", bbox=dict(boxstyle="round,pad=0.22", fc="#EBF5FB", ec=C_T1, lw=0.5))
    axC.set_xlim(0, 10.6)
    axC.set_ylim(0, 7.2)
    axC.set_xlabel("Follow-Up Time (Years)", fontsize=7.0, fontweight="bold")
    axC.set_ylabel("Cumulative LRR (%)", fontsize=7.0, fontweight="bold")
    axC.tick_params(labelsize=6.5)
    axC.set_title("C   Z0011 Calibration", fontsize=7.3, fontweight="bold", loc="left", pad=7)
    axC.legend(loc="lower right", bbox_to_anchor=(0.99, 0.02), frameon=True, facecolor="white", edgecolor="#CCCCCC",
               fontsize=6.0, handlelength=1.4, borderpad=0.32, labelspacing=0.25)

    if word_vector is not None:
        return save_word_vector(fig, word_vector)
    for outp in (FIG_WORK / "Figure_S1.png", PREV_DIR / "Figure_S1.png"):
        fig.savefig(outp, dpi=300)
    plt.close(fig)
    print("Saved Figure_S1.png")


# =============================================================================
# SUPPLEMENTARY FIGURE S2: SCAN-B KM Curves & METABRIC Fine-Gray Forest Plot
# =============================================================================
def make_figure_s2(master, *, word_vector=None):
    fig = plt.figure(figsize=(W_IN, 5.48))
    axA = fig.add_axes([0.085, 0.345, 0.335, 0.565])
    axB = fig.add_axes([0.62, 0.12, 0.36, 0.79])

    sb_raw = pd.read_excel(RAW_DIR / "validation" / "scanb_staaf2022_clinical_MOESM2_ESM.xlsx", sheet_name="SCANB.9206")
    age_col = [c for c in sb_raw.columns if c.startswith("Age")][0]
    fu = sb_raw[sb_raw["Follow.up.cohort"] == True].copy().rename(columns={age_col: "AgeBin"})
    fu["RFi_yr"] = fu["RFi_days"] / 365.25
    inv = fu["pT"].fillna("") != "Tis"
    m_sound = inv & (fu["Size.mm"] <= 20) & (fu["LN"] == 0)
    m_z0011 = inv & (fu["Size.mm"] <= 50) & (fu["LN.spec"] == "1to3")
    m_sen = inv & fu["pT"].isin(["T1mi", "T1a", "T1b", "T1c", "T2", "T3"]) & (fu["LN.spec"] == "1to3")
    m_prime = inv & (fu["AgeBin"] >= 70) & (fu["Size.mm"] <= 30) & (fu["LN"] == 0) & (fu["ER"] == "Positive")
    m_lum = inv & (fu["AgeBin"] >= 60) & (fu["Size.mm"] <= 20) & (fu["LN"] == 0) & fu["NHG"].isin([1, 2]) & (fu["ER"] == "Positive") & (fu["PR"] == "Positive") & (fu["HER2"] == "Negative") & (fu["NCN.PAM50"] == "LumA")
    m_imp = inv & (fu["AgeBin"] >= 55) & (fu["Size.mm"] <= 30) & (fu["LN"] == 0) & (fu["ER"] == "Positive") & (fu["HER2"] == "Negative") & fu["NHG"].isin([1, 2])
    m_ins = inv & (fu["Size.mm"] <= 50) & (fu["LN"] == 0)
    core_missing = fu["Size.mm"].isna() | fu["LN"].isna() | fu["ER"].isna() | fu["AgeBin"].isna()
    m_inelig = ~(m_sound | m_ins | m_z0011 | m_sen | m_prime | m_imp) & ~core_missing

    clean_axes(axA, "y")
    kmf = KaplanMeierFitter()
    strata = master["module4_realworld_tef"]["scanb"]["strata_observed_outcomes"]
    groups = [
        ("LUMINA", "LUMINA_external_pam50", m_lum, C_LUM, "-"),
        ("PRIME II", "PRIME_II_strict66", m_prime, C_T2, "-"),
        ("SOUND", "SOUND", m_sound, C_T3A, "-"),
        ("Z0011 / SENOMAC", "Z0011_SENOMAC", m_z0011, C_T1, "--"),
        ("Known ineligible", "INELIGIBLE_ALL_BROAD", m_inelig, C_GRAY, "-"),
    ]
    years = (0, 2, 4, 5, 6, 8, 9)
    x_risk = np.linspace(0.203, 0.47, len(years))
    fig.text(0.023, 0.222, "No. at risk", fontsize=6.7, weight="bold")
    for x, yr in zip(x_risk, years):
        fig.text(x, 0.222, f"{yr} y", ha="center", fontsize=6.4, weight="bold")
    for j, (lbl, key, mask, col, ls) in enumerate(groups):
        sub = fu[mask & fu["RFi_yr"].notna() & fu["RFi_event"].notna()]
        assert len(sub) == strata[key]["rfi_rate_0_5_pct_yr"]["at_risk"]
        assert (sub["RFi_yr"] > 5).sum() == strata[key]["rfi_rate_5_10_pct_yr"]["at_risk"]
        y = 0.190 - j * 0.034
        fig.text(0.023, y, lbl, fontsize=6.3, color=col)
        for x, yr in zip(x_risk, years):
            fig.text(x, y, f"{(sub['RFi_yr'] >= yr).sum():,}", ha="center", fontsize=6.3)
        kmf.fit(sub["RFi_yr"], event_observed=sub["RFi_event"])
        sf = kmf.survival_function_
        sf = sf[sf.index <= 9.0]
        axA.step(sf.index, sf.iloc[:, 0] * 100.0, where="post", color=col, lw=1.6, ls=ls, label=lbl, zorder=3)
    axA.axvline(5.0, color="#888888", lw=0.7, ls=":")
    axA.set_xlim(0, 9.1)
    axA.set_ylim(63, 101)
    axA.set_xlabel("Years Since Diagnosis (SCAN-B)", fontsize=7.1, fontweight="bold")
    axA.set_ylabel("Recurrence-Free Interval (%)", fontsize=7.1, fontweight="bold")
    axA.tick_params(labelsize=6.6)
    n_rfi = fu[["RFi_yr","RFi_event"]].dropna().shape[0]
    assert n_rfi == strata["ALL_FOLLOWUP"]["rfi_rate_0_5_pct_yr"]["at_risk"]
    axA.set_title(f"A   SCAN-B RFi by Eligibility (n={n_rfi:,})", fontsize=7.4, fontweight="bold", loc="left", pad=7)
    axA.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    fg = master["module5_metabric_competing_risks"]["fine_gray_multivariable"]
    vars_fg = [
        ("age_per10yr", "Age (per +10 yr)"),
        ("size_per10mm", "Tumor size (+10 mm)"),
        ("ln_pos_1to3", "1–3 Positive nodes"),
        ("ln_pos_4plus", "≥4 Positive nodes"),
        ("grade3", "Histologic Grade 3"),
        ("er_pos", "ER-positive"),
        ("bcs_vs_mast", "BCS vs Mastectomy"),
    ]
    clean_axes(axB, "x")
    axB.axvline(1.0, color="#333333", lw=0.8, ls="--")
    yf = np.arange(len(vars_fg))[::-1]
    for yi, (vk, vlbl) in zip(yf, vars_fg):
        b = fg["bcsm"][vk]
        n = fg["nbcm"][vk]
        axB.errorbar(b["shr"], yi + 0.16, xerr=[[b["shr"] - b["ci_lo"]], [b["ci_hi"] - b["shr"]]],
                     fmt="o", ms=4.0, color=C_T2, elinewidth=1.0, capsize=1.6,
                     label="Breast cancer death (BCSM)" if yi == yf[0] else None, zorder=4)
        axB.errorbar(n["shr"], yi - 0.16, xerr=[[n["shr"] - n["ci_lo"]], [n["ci_hi"] - n["shr"]]],
                     fmt="s", ms=4.0, color=C_GOLD, elinewidth=1.0, capsize=1.6,
                     label="Non-breast death (NBCM)" if yi == yf[0] else None, zorder=4)

    axB.set_xscale("log")
    axB.set_xlim(0.35, 6.2)
    axB.set_xticks([0.5, 1.0, 2.0, 4.0])
    axB.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    axB.set_yticks(yf)
    axB.set_yticklabels([x[1] for x in vars_fg], fontsize=6.5)
    axB.set_xlabel("Fine–Gray Subdistribution HR (95% CI)", fontsize=7.1, fontweight="bold")
    axB.tick_params(axis="x", labelsize=6.6)
    axB.set_title("B   METABRIC Multivariable Fine–Gray sHR", fontsize=7.4, fontweight="bold", loc="left", pad=7)
    axB.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=6.0)

    if word_vector is not None:
        return save_word_vector(fig, word_vector)
    for outp in (FIG_WORK / "Figure_S2.png", PREV_DIR / "Figure_S2.png"):
        fig.savefig(outp, dpi=300)
    plt.close(fig)
    print("Saved Figure_S2.png")


def main():
    master, trials, ni_df = load_data()
    make_figure_1(master, trials)
    make_figure_2(master, trials)
    make_figure_3(master, trials, ni_df)
    make_figure_4(master)
    make_figure_5(master)
    make_figure_s1(master, trials)
    make_figure_s2(master)
    print("\nALL 7 POLISHED FIGURES GENERATED SUCCESSFULLY!")


if __name__ == "__main__":
    main()

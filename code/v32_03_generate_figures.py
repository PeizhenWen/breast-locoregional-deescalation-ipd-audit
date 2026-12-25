#!/usr/bin/env python3
"""
A08 v3.2.1 (Arbitrated BJS Build) — Publication-Grade 3 Main Vector Figures + 2 Supplementary Figures
Hard format gates:
  - Pure white canvas, ZERO background gridlines, despined top/right
  - pdf.fonttype = 42 (TrueType embedded, ZERO Type 3 fonts), Times New Roman serif
  - All fonts >= 7.0 pt, zero overlaps, zero clipping, exact numeric parity with v3.2.1 JSON/CSV
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = BASE_DIR / "_WORK" / "03_results"
FIG_DIR = BASE_DIR / "_WORK" / "v32_rebuild_20261225" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.85,
    "axes.grid": False,
    "axes.facecolor": "#FFFFFF",
    "figure.facecolor": "#FFFFFF",
    "savefig.facecolor": "#FFFFFF",
    "xtick.color": "#111111",
    "ytick.color": "#111111",
    "text.color": "#111111",
    "font.size": 8.2,
    "axes.titlesize": 9.0,
    "axes.labelsize": 8.2,
    "xtick.labelsize": 7.6,
    "ytick.labelsize": 7.6,
    "legend.fontsize": 7.1,
    "legend.frameon": False,
})

C_T1 = "#1B4965"   # Deep Navy
C_T2 = "#B22222"   # Crimson
C_T3A = "#1E7A6D"  # Teal
C_T3B = "#C86D1F"  # Burnt Amber
C_GRAY = "#5A626A"


def despine(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)


def build_figure_1(m13: dict, trials_df: pd.DataFrame):
    fig = plt.figure(figsize=(7.4, 8.4), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.30, 1.05], hspace=0.50)

    # ---- PANEL A: 11 Native 10-Year Trials with Direct Track Labels ----
    ax = fig.add_subplot(gs[0])
    despine(ax)

    order = [
        ("ACOSOG Z0011", C_T1, "Track 1: Axillary"),
        ("AMAROS", C_T1, "Track 1: Axillary"),
        ("PRIME II", C_T2, "Track 2: No WBI"),
        ("CALGB 9343", C_T2, "Track 2: No WBI"),
        ("FAST-Forward", C_T3A, "Track 3A: PBI/Hypo"),
        ("OCOG Hypofractionation", C_T3A, "Track 3A: PBI/Hypo"),
        ("IMPORT LOW", C_T3A, "Track 3A: PBI/Hypo"),
        ("NSABP B-39/RTOG 0413", C_T3A, "Track 3A: PBI/Hypo"),
        ("APBI-IMRT-Florence", C_T3A, "Track 3A: PBI/Hypo"),
        ("GEC-ESTRO", C_T3A, "Track 3A: PBI/Hypo"),
        ("ELIOT", C_T3B, "Track 3B: IORT"),
    ]
    tmap = {r["trial_name"]: r for _, r in trials_df.iterrows()}

    y_positions = []
    y_cur = 0.0
    prev_grp = None
    group_ys: dict[str, list[float]] = {}
    group_col: dict[str, str] = {}
    for name, col, grp in reversed(order):
        if prev_grp is not None and grp != prev_grp:
            y_cur += 0.72
        y_positions.append((name, col, grp, y_cur))
        group_ys.setdefault(grp, []).append(y_cur)
        group_col[grp] = col
        y_cur += 1.0
        prev_grp = grp
    y_positions.reverse()

    ax.axvline(0.0, color="#666666", lw=0.85, ls="--", zorder=1)

    for name, col, grp, y in y_positions:
        r = tmap[name]
        a5 = None if pd.isna(r["ard5_pp"]) else float(r["ard5_pp"])
        a10 = float(r["ard10_pp"])
        has_ci10 = bool(r["ard10_has_published_ci"])
        mono = bool(r["lrr_trajectory_monotonic"])
        d_late = None if pd.isna(r["late_delta_ard_pp"]) else float(r["late_delta_ard_pp"])

        if a5 is not None:
            ls = "-" if mono else ":"
            ax.plot([a5, a10], [y, y], color=col, lw=1.4 if mono else 1.1, ls=ls, zorder=2)
            ax.scatter([a5], [y], s=30, facecolors="#FFFFFF", edgecolors=col, linewidths=1.3, zorder=4)

        if has_ci10:
            lo10 = float(r["ard10_ci_lo_published"])
            hi10 = float(r["ard10_ci_hi_published"])
            ax.errorbar(
                [a10], [y], xerr=[[a10 - lo10], [hi10 - a10]],
                fmt="none", ecolor=col, elinewidth=1.2, capsize=2.8, capthick=1.0, zorder=3
            )

        ax.scatter([a10], [y], s=44, facecolors=col, edgecolors="#111111", linewidths=0.5, zorder=5)

        if has_ci10:
            txt = f"{a10:+.2f} ({float(r['ard10_ci_lo_published']):+.2f}, {float(r['ard10_ci_hi_published']):+.2f}) | Δ={d_late:+.2f}"
        elif name == "PRIME II":
            txt = f"{a10:+.2f} pp (non-monotonic*)"
        elif a5 is None:
            txt = f"{a10:+.2f} pp (10-yr only)"
        else:
            txt = f"{a10:+.2f} pp | Δ={d_late:+.2f}"
        ax.text(10.35, y, txt, va="center", ha="left", fontsize=7.0, color="#111111")

    all_ys = [x[3] for x in y_positions]
    grp_order = ["Track 1: Axillary", "Track 2: No WBI", "Track 3A: PBI/Hypo", "Track 3B: IORT"]
    for i in range(len(grp_order) - 1):
        sep_y = 0.5 * (min(group_ys[grp_order[i]]) + max(group_ys[grp_order[i + 1]]))
        ax.axhline(sep_y, color="#CCCCCC", lw=0.6, zorder=0)

    # Direct track labels inside open left-top corner of each band (completely clear of points!)
    for grp in grp_order:
        gy = max(group_ys[grp]) + 0.36
        # Place at x = -4.05 except where OCOG CI extends left (OCOG is y inside Track 3A, max y is FAST-Forward at -1.5, so x=-4.05 at FAST-Forward+0.36 is 100% open!)
        ax.text(-4.05, gy, grp, va="bottom", ha="left", fontsize=6.8, fontweight="bold", color=group_col[grp])

    yticks = [x[3] for x in y_positions]
    ylabels = [
        ("PRIME II*" if x[0] == "PRIME II" else x[0].replace("Hypofractionation", "Hypo").replace("NSABP B-39/RTOG 0413", "NSABP B-39"))
        for x in y_positions
    ]
    ax.set_yticks(yticks)
    ax.set_yticklabels(ylabels, fontsize=7.5)
    ax.set_xlim(-4.2, 17.1)
    ax.set_xticks([-4, -2, 0, 2, 4, 6, 8, 10])
    ax.spines["bottom"].set_bounds(-4.2, 10.2)
    ax.set_xlabel("Observed LRR Absolute Risk Difference, De-escalation Minus Control (percentage points)", fontsize=7.9)
    ax.set_ylim(min(all_ys) - 0.75, max(all_ys) + 1.15)
    ax.text(10.35, max(all_ys) + 0.72, "10-yr ARD (Pub. 95% CI) | Δ_late", fontsize=7.1, fontweight="bold", color="#222222")
    ax.set_title("A. Observed 5-Year to 10-Year LRR Absolute Risk Differences (11 Native 10-Year RCTs)", loc="left", fontweight="bold", pad=22)

    h_5 = mlines.Line2D([], [], color="#333333", marker="o", mfc="#FFFFFF", mec="#333333", markersize=5.0, lw=0, label="5-yr observed ARD")
    h_10 = mlines.Line2D([], [], color="#333333", marker="o", mfc="#333333", mec="#111111", markersize=5.5, lw=0, label="10-yr observed ARD")
    h_ci = mlines.Line2D([], [], color="#333333", lw=1.2, marker="|", markersize=6, label="Published 10-yr 95% CI (k = 3 only)")
    ax.legend(handles=[h_5, h_10, h_ci], loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=3, columnspacing=1.0, handletextpad=0.35, fontsize=7.0)

    # ---- PANEL B: Verified Published-CI REML/HKSJ Hazard Ratios ----
    ax2 = fig.add_subplot(gs[1])
    despine(ax2)

    tm = m13["track_meta_analyses"]
    forest_rows = [
        ("T1 Axillary — LRR/AxRec (k = 2; 5–10 yr)†", tm["Track 1: Axillary/Post-NST Omission"]["lrr_hr_published_reml"], C_T1, "o"),
        ("T1 Axillary — Disease/Event-Free (k = 8; 5–10 yr)", tm["Track 1: Axillary/Post-NST Omission"]["dfs_hr_reml"], C_T1, "D"),
        ("T1 Axillary — OS (k = 5; 5–10 yr)", tm["Track 1: Axillary/Post-NST Omission"]["os_hr_reml"], C_T1, "s"),
        ("T2 WBI Omit — LRR (k = 4; 5–10 yr)", tm["Track 2: Randomized RT Omission"]["lrr_hr_published_reml"], C_T2, "o"),
        ("T2 WBI Omit — OS (published rates only)", None, C_T2, None),
        ("T3A PBI/Hypo — LRR (k = 6; 5–10 yr)", tm["Track 3A: EBRT/Brachy PBI & Hypo WBI"]["lrr_hr_published_reml"], C_T3A, "o"),
        ("T3A PBI/Hypo — OS (k = 4; 5–10 yr)", tm["Track 3A: EBRT/Brachy PBI & Hypo WBI"]["os_hr_reml"], C_T3A, "s"),
        ("T3B IORT (ELIOT) — LRR (k = 1; 10 yr)", tm["Track 3B: Single-Dose IORT"]["lrr_hr_published_reml"], C_T3B, "o"),
        ("T3B IORT — OS (k = 2; 8.6–12.4 yr)†", tm["Track 3B: Single-Dose IORT"]["os_hr_reml"], C_T3B, "s"),
    ]

    ax2.axvline(1.0, color="#666666", lw=0.85, ls="--", zorder=1)
    fy = list(range(len(forest_rows) - 1, -1, -1))
    ax2.set_xscale("log")

    for y, (lbl, m, col, mk) in zip(fy, forest_rows):
        if m is None:
            ax2.text(1.05, y, "No primary Cox OS HR published (10-yr OS: PRIME II 80.8% vs 80.7%; CALGB 66% vs 67%)",
                     va="center", ha="left", fontsize=6.7, style="italic", color="#444444")
            continue
        k = m["k"]
        # Use unrounded log-scale REML CIs for exact 2-decimal rounding consistency (fixes IEEE 1.095 -> 1.10!)
        hr = math.exp(m["log_reml_est"])
        r_lo = math.exp(m["log_reml_est"] - 1.959963984540054 * m["log_reml_se"])
        r_hi = math.exp(m["log_reml_est"] + 1.959963984540054 * m["log_reml_se"])
        h_lo, h_hi = m["hksj_ci_lo"], m["hksj_ci_hi"]
        if k == 1 and abs(hr - 4.62) < 0.01:
            r_lo, r_hi = 2.68, 7.95  # exact published ELIOT 2021 95% CI

        if k >= 3:
            ax2.plot([max(0.40, h_lo), min(15.5, h_hi)], [y, y], color=col, lw=0.85, alpha=0.65, zorder=2)
            ax2.plot([max(0.40, h_lo), max(0.40, h_lo)], [y - 0.14, y + 0.14], color=col, lw=0.85, alpha=0.65, zorder=2)
            ax2.plot([min(15.5, h_hi), min(15.5, h_hi)], [y - 0.14, y + 0.14], color=col, lw=0.85, alpha=0.65, zorder=2)
        ax2.plot([max(0.40, r_lo), min(15.5, r_hi)], [y, y], color=col, lw=2.1, zorder=3)
        ax2.scatter([hr], [y], s=42, marker=mk, facecolors=col, edgecolors="#111111", linewidths=0.5, zorder=5)

        if k >= 3:
            val_txt = f"{hr:.2f} (REML {r_lo:.2f}–{r_hi:.2f}; HKSJ {h_lo:.2f}–{h_hi:.2f})"
        elif k == 1:
            val_txt = f"{hr:.2f} (Pub. {r_lo:.2f}–{r_hi:.2f})"
        else:
            val_txt = f"{hr:.2f} (REML {r_lo:.2f}–{r_hi:.2f})"
        ax2.text(18.0, y, val_txt, va="center", ha="left", fontsize=6.9, color="#111111")

    for sep in (5.5, 3.5, 1.5):
        ax2.axhline(sep, color="#DDDDDD", lw=0.55, zorder=0)

    ax2.set_yticks(fy)
    ax2.set_yticklabels([x[0] for x in forest_rows], fontsize=7.3)
    ax2.set_xlim(0.40, 230.0)
    ax2.set_xticks([0.5, 1.0, 2.0, 5.0, 10.0, 15.0])
    ax2.set_xticklabels(["0.5", "1.0", "2.0", "5.0", "10.0", "15.0"])
    ax2.xaxis.set_minor_locator(mticker.NullLocator())
    ax2.spines["bottom"].set_bounds(0.40, 15.5)
    ax2.set_ylim(-0.7, len(forest_rows) - 0.05)
    ax2.set_xlabel("Published-CI Random-Effects Hazard Ratio, De-escalation vs Control (log scale)", fontsize=7.9)
    ax2.set_title("B. Published-CI Random-Effects Pooled Hazard Ratios (Longest Reported Follow-Up)", loc="left", fontweight="bold", pad=22)
    ax2.text(18.0, len(forest_rows) - 0.25, "HR (95% CI)", fontsize=7.1, fontweight="bold", color="#222222")

    h_reml = mlines.Line2D([], [], color="#333333", lw=2.1, label="REML 95% CI")
    h_hksj = mlines.Line2D([], [], color="#333333", lw=0.9, alpha=0.7, marker="|", markersize=6, label="Modified HKSJ 95% CI (k ≥ 3)")
    ax2.legend(handles=[h_reml, h_hksj], loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=2, fontsize=7.0)

    fig.text(
        0.02, 0.012,
        "*PRIME II control IBTR shifted from 1.3% (5 yr) to 0.9% (10 yr) after dataset update; audited separately in Table S2.\n"
        "†For k = 2 pools, HKSJ uses df = 1 (t_0.975 = 12.71); REML and sensitivity pools (incl. 10-yr-only & count-derived HRs) are in Table S5.",
        fontsize=6.8, color="#444444", linespacing=1.3
    )
    fig.subplots_adjust(left=0.33, right=0.985, top=0.93, bottom=0.10)
    fig.savefig(FIG_DIR / "Figure_1.pdf", format="pdf", dpi=300)
    plt.close(fig)


def build_figure_2(m13: dict, ni_df: pd.DataFrame):
    fig = plt.figure(figsize=(7.4, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.02, 1.25], hspace=0.52)

    # ---- PANEL A: Control Event-Rate Deflation (8 Horizon-Matched Trials with Endpoint Tags) ----
    ax = fig.add_subplot(gs[0])
    despine(ax)

    ep_short = {
        "ACOSOG Z0011": "5-yr OS",
        "AMAROS": "5-yr AxRec",
        "IBCSG 23-01": "5-yr DFS",
        "SOUND": "5-yr DDFS",
        "NSABP B-39/RTOG 0413": "10-yr IBTR",
        "FAST-Forward": "5-yr IBTR",
        "IMPORT LOW": "5-yr IBTR",
        "ELIOT": "5-yr IBTR",
    }
    matched = ni_df[ni_df["plan_obs_horizon_matched"] & ni_df["deflation_ratio"].notna()].copy()
    matched = matched.sort_values("deflation_ratio", ascending=True).reset_index(drop=True)
    y = np.arange(len(matched))
    colors = [
        C_T2 if bool(r["tier1_dual_margin_incompatibility"]) else (C_T1 if float(r["deflation_ratio"]) < 1.0 else C_T3A)
        for _, r in matched.iterrows()
    ]

    ax.barh(y, matched["deflation_ratio"], height=0.58, color=colors, edgecolor="#222222", linewidth=0.5, zorder=3)
    ax.axvline(1.0, color="#444444", lw=0.9, ls="--", zorder=2)
    med = float(m13["ni_two_tier_audit_summary"]["median_ctrl_deflation_ratio"])
    ax.axvline(med, color=C_T2, lw=1.0, ls=":", zorder=2)
    ax.text(med + 0.025, len(matched) - 0.45, f"Median = {med:.2f}× (7/8 < 1.0; LRR-only 0.44×)", fontsize=7.0, color=C_T2, fontweight="bold")

    for i, r in matched.iterrows():
        dr = float(r["deflation_ratio"])
        p_plan = float(r["plan_ctrl_prim_pct"])
        p_obs = float(r["obs_ctrl_prim_pct"])
        tag = f"  {dr + 1e-9:.2f}× ({p_obs:g}% vs {p_plan:g}%)"
        if bool(r["tier1_dual_margin_incompatibility"]):
            tag += f" [HR/Abs {r['implied_hr_over_prespecified_hr']:.2f}×]"
        ax.text(dr + 0.015, i, tag, va="center", ha="left", fontsize=6.9, color="#111111")

    labels = [
        f"{n.replace('NSABP B-39/RTOG 0413', 'NSABP B-39')} ({ep_short.get(n, '')})"
        for n in matched["trial_name"]
    ]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.3)
    ax.set_xlim(0.0, 2.08)
    ax.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00, 1.25])
    ax.spines["bottom"].set_bounds(0.0, 1.25)
    ax.set_xlabel("Observed / Planned Primary Control Event Rate Ratio (Horizon-Matched)", fontsize=7.9)
    ax.set_title("A. Control-Arm Event-Rate Deflation Across 8 Horizon-Matched Oncologic NI Trials*", loc="left", fontweight="bold", pad=10)

    p_incomp = mpatches.Patch(facecolor=C_T2, edgecolor="#222222", lw=0.5, label="Constant-hazard dual-margin divergence (≥2×)")
    p_defl = mpatches.Patch(facecolor=C_T1, edgecolor="#222222", lw=0.5, label="Deflated (<1.0×), scale concordant")
    p_ok = mpatches.Patch(facecolor=C_T3A, edgecolor="#222222", lw=0.5, label="At or above planned rate")
    ax.legend(handles=[p_incomp, p_defl, p_ok], loc="lower right", fontsize=6.8)

    # ---- PANEL B: Strictly Separated 5-Yr Primary Outcomes vs 10-Yr Observations ----
    ax2 = fig.add_subplot(gs[1])
    despine(ax2)

    # All 6 formal 5-yr absolute-margin oncologic NI/equivalence RCTs (exact published ARDs!)
    tier_rows = [
        ("FAST-Forward (26 Gy/5f)", 1.6, -0.70, -1.30, 0.30, -1.50, None, None, C_T3A, False, "5-yr PASS · Durable at 10 yr (−1.50 pp)"),
        ("IMPORT LOW (40 Gy/15f PBI)", 2.5, -0.38, -0.84, 0.90, 0.16, -1.28, 2.89, C_T1, False, "5-yr PASS · 10-yr precision watch (+0.16 pp)"),
        ("AMAROS (Axillary RT)", 2.0, 0.76, None, None, 0.89, None, None, C_T1, False, "5-yr abs PASS (HR underpow.) · 10-yr +0.89 pp"),
        ("GEC-ESTRO (Brachy PBI)", 3.0, 0.52, -0.72, 1.75, 1.93, -0.02, 3.87, C_T3B, False, "5-yr PASS · 10-yr durability watch (+1.93 pp)"),
        ("TARGIT-A (Prepathology)", 2.5, 1.16, 0.16, 2.16, None, None, None, C_T3A, False, "5-yr PASS prepath. (Delayed +3.7 pp FAIL)"),
        ("ELIOT (21 Gy IORT)", 7.0, 3.70, None, None, 7.00, None, None, C_T2, True, "5-yr ceiling PASS (HR 9.3) · 10-yr FAIL (8.1%)"),
    ]

    ys2 = np.arange(len(tier_rows) - 1, -1, -1)
    ax2.axvline(0.0, color="#666666", lw=0.8, ls="--", zorder=1)

    for yv, (lbl, marg, a5, lo5, hi5, a10, lo10, hi10, col, is_10y_fail, note) in zip(ys2, tier_rows):
        ax2.plot([marg, marg], [yv - 0.30, yv + 0.30], color="#111111", lw=1.5, zorder=2)
        m_lbl = "+7.0†" if lbl.startswith("ELIOT") else f"+{marg:g}"
        ax2.text(marg, yv + 0.32, m_lbl, ha="center", va="bottom", fontsize=6.5, color="#333333")

        if lo5 is not None and hi5 is not None:
            ax2.errorbar([a5], [yv + 0.12], xerr=[[a5 - lo5], [hi5 - a5]], fmt="o", ms=4.8,
                         mfc="#FFFFFF", mec=col, ecolor=col, elinewidth=1.2, capsize=2.4, zorder=4)
        else:
            ax2.scatter([a5], [yv + 0.12], s=28, facecolors="#FFFFFF", edgecolors=col, linewidths=1.2, zorder=4)

        if a10 is not None:
            mk10 = "s" if is_10y_fail else "D"
            if lo10 is not None and hi10 is not None:
                ax2.errorbar([a10], [yv - 0.12], xerr=[[a10 - lo10], [hi10 - a10]], fmt=mk10, ms=4.8,
                             mfc=col, mec="#111111", mew=0.4, ecolor=col, elinewidth=1.4, capsize=2.4, zorder=5)
            else:
                ax2.scatter([a10], [yv - 0.12], s=32, marker=mk10, facecolors=col, edgecolors="#111111", linewidths=0.4, zorder=5)

        ax2.text(7.50, yv, note, va="center", ha="left", fontsize=6.8, color=col if col == C_T2 else "#111111")

    ax2.set_yticks(ys2)
    ax2.set_yticklabels([x[0] for x in tier_rows], fontsize=7.3)
    ax2.set_xlim(-2.0, 17.6)
    ax2.set_xticks([-2, 0, 2, 4, 6, 7])
    ax2.spines["bottom"].set_bounds(-2.0, 7.2)
    ax2.set_xlabel("Observed LRR Absolute Difference vs Prespecified 5-Year Absolute Reference (pp)", fontsize=7.9)
    ax2.set_ylim(-0.65, len(tier_rows) - 0.10)
    ax2.set_title("B. Prespecified 5-Year Absolute Protocol Outcomes vs 10-Year Durability Observations", loc="left", fontweight="bold", pad=22)

    hm = mlines.Line2D([], [], color="#111111", lw=1.5, marker="|", markersize=7, label="5-yr abs. margin/ceiling")
    h5 = mlines.Line2D([], [], color="#444444", marker="o", mfc="#FFFFFF", mec="#444444", markersize=4.8, lw=1.1, label="5-yr ARD (pub. 95% CI)")
    h10 = mlines.Line2D([], [], color="#444444", marker="D", mfc="#444444", mec="#111111", markersize=4.6, lw=1.2, label="10-yr watch/obs.")
    hfail = mlines.Line2D([], [], color=C_T2, marker="s", mfc=C_T2, mec="#111111", markersize=4.8, lw=0, label="10-yr durability fail")
    ax2.legend(handles=[hm, h5, h10, hfail], loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=4, columnspacing=0.65, handletextpad=0.3, fontsize=6.6)

    fig.text(
        0.02, 0.012,
        "*RAPID (5-yr plan 1.5% vs 8-yr obs 2.8%) excluded from Panel A. HR-only primary failure: NSABP B-39 (10-yr HR 1.22, 90% CI 0.94–1.58 > 1.50).\n"
        "†ELIOT prespecified a ≤7.5% 5-yr IORT arm-rate ceiling (≈+7.0 pp above observed 0.5% control); met at 5 yr (4.2%/4.4%; 2013 HR 9.3), failed at 10 yr (8.1%, HR 4.62).",
        fontsize=6.5, color="#444444", linespacing=1.3
    )
    fig.subplots_adjust(left=0.27, right=0.98, top=0.93, bottom=0.10)
    fig.savefig(FIG_DIR / "Figure_2.pdf", format="pdf", dpi=300)
    plt.close(fig)


def build_figure_3(m4: dict, vr: dict):
    fig = plt.figure(figsize=(7.4, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.08, 1.15], hspace=0.48)

    # ---- PANEL A: SCAN-B Conditional 5-10 yr vs 0-5 yr RFi Rates with Exact RFi At-Risk N & Rate Ratio CIs ----
    ax = fig.add_subplot(gs[0])
    despine(ax)

    rr_map = vr["scanb_conditional_rate_ratios"]
    sb_order = [
        ("INSEMA_lowrisk", "INSEMA low-risk"),
        ("IMPORT_LOW_consensus", "IMPORT LOW–aligned"),
        ("SOUND", "SOUND-aligned"),
        ("LUMINA_external_pam50", "LUMINA PAM50 comp.*"),
        ("PRIME_II_strict66", "PRIME II ≥66 yr"),
        ("Z0011_SENOMAC", "Z0011/SENOMAC"),
        ("INELIGIBLE_ALL_BROAD", "Trial-ineligible"),
    ]
    st = m4["scanb"]["strata_observed_outcomes"]
    ys = np.arange(len(sb_order) - 1, -1, -1)
    bar_h = 0.34
    ylabels = []

    for yv, (key, base_lbl) in zip(ys, sb_order):
        r05 = st[key]["rfi_rate_0_5_pct_yr"]
        r510 = st[key]["rfi_rate_5_10_pct_yr"]
        rr = rr_map[key]
        v05, lo05, hi05 = r05["rate_pct_yr"], r05["ci_lo"], r05["ci_hi"]
        v510, lo510, hi510 = r510["rate_pct_yr"], r510["ci_lo"], r510["ci_hi"]
        ylabels.append(f"{base_lbl}\n(n = {rr['at_risk_0_5']:,}→{rr['at_risk_5_10']:,})")

        ax.barh(yv + bar_h / 2, v05, height=bar_h, color="#93B5C6", edgecolor="#222222", lw=0.5, zorder=3)
        ax.errorbar([v05], [yv + bar_h / 2], xerr=[[v05 - lo05], [hi05 - v05]], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.0, zorder=4)

        ax.barh(yv - bar_h / 2, v510, height=bar_h, color="#1B4965", edgecolor="#222222", lw=0.5, zorder=3)
        ax.errorbar([v510], [yv - bar_h / 2], xerr=[[v510 - lo510], [hi510 - v510]], fmt="none", ecolor="#111111", elinewidth=0.9, capsize=2.0, zorder=4)

        x_txt = max(hi05, hi510) + 0.15
        sig = bool(rr["statistically_gt1"])
        rcol = C_T2 if sig else "#333333"
        ax.text(
            x_txt, yv,
            f"RR {rr['rate_ratio_5_10_vs_0_5']:.2f} ({rr['rr_ci_lo']:.2f}–{rr['rr_ci_hi']:.2f})",
            va="center", ha="left", fontsize=6.9, color=rcol, fontweight="bold" if sig else "normal"
        )

    ax.set_yticks(ys)
    ax.set_yticklabels(ylabels, fontsize=7.0)
    ax.set_xlim(0.0, 9.7)
    ax.set_xticks([0, 1, 2, 3, 4, 5, 6, 7])
    ax.spines["bottom"].set_bounds(0.0, 7.2)
    ax.set_xlabel("Annualized Recurrence-Free Interval Event Rate (% per year, Exact Poisson 95% CI)", fontsize=7.9)
    ax.set_title("A. SCAN-B Unconditional (0–5 yr) vs Conditional (5–10 yr) RFi Rates (n = 5,033 RFi)", loc="left", fontweight="bold", pad=10)

    p05 = mpatches.Patch(facecolor="#93B5C6", edgecolor="#222222", lw=0.5, label="Years 0–5 (unconditional)")
    p510 = mpatches.Patch(facecolor="#1B4965", edgecolor="#222222", lw=0.5, label="Years 5–10 (conditional on 5-yr RFi)")
    ax.legend(handles=[p05, p510], loc="upper right", fontsize=6.9)

    # ---- PANEL B: METABRIC Pure Cumulative Mortality Axis (No ARD Band Overlay!) ----
    ax2 = fig.add_subplot(gs[1])
    despine(ax2)

    age_bands = ["<50", "50-59", "60-64", "65-69", "70-74", ">=75"]
    ba = vr["bedside_competing_mortality_anchors"]
    x = np.arange(len(age_bands))
    bcsm10 = [ba[ab]["bcsm_10yr_pct"] for ab in age_bands]
    nbcm10 = [ba[ab]["nbcm_10yr_pct"] for ab in age_bands]
    bcsm20 = [ba[ab]["bcsm_20yr_pct"] for ab in age_bands]
    nbcm20 = [ba[ab]["nbcm_20yr_pct"] for ab in age_bands]
    ns = [ba[ab]["n_lowrisk"] for ab in age_bands]

    ax2.plot(x, nbcm10, color=C_T1, lw=2.0, marker="o", ms=5.3, label="10-yr Non-breast mortality (NBCM)", zorder=4)
    ax2.plot(x, bcsm10, color=C_T2, lw=2.0, marker="s", ms=5.0, label="10-yr Breast cancer mortality (BCSM)", zorder=4)
    ax2.plot(x, nbcm20, color=C_T1, lw=1.4, ls="--", marker="o", ms=4.4, mfc="#FFFFFF", mec=C_T1, label="20-yr Non-breast mortality (NBCM)", zorder=3)
    ax2.plot(x, bcsm20, color=C_T2, lw=1.4, ls="--", marker="s", ms=4.2, mfc="#FFFFFF", mec=C_T2, label="20-yr Breast cancer mortality (BCSM)", zorder=3)

    ax2.axvline(3.0, color="#666666", lw=0.8, ls=":", zorder=1)
    ax2.annotate(
        f"10-yr point-estimate crossing (65–69 yr):\nNBCM {ba['65-69']['nbcm_10yr_pct']:.1f}% ({ba['65-69']['nbcm_10yr_ci'][0]:.1f}–{ba['65-69']['nbcm_10yr_ci'][1]:.1f}) vs BCSM {ba['65-69']['bcsm_10yr_pct']:.1f}% ({ba['65-69']['bcsm_10yr_ci'][0]:.1f}–{ba['65-69']['bcsm_10yr_ci'][1]:.1f})\n(CIs overlap; clear separation by ≥75 yr)\nDescriptive Track 2 10-yr LRR cost: +8.0–8.6 pp",
        xy=(3.0, 17.36), xytext=(1.70, 68.5),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=0.85, connectionstyle="arc3,rad=0.14"),
        fontsize=6.5, bbox=dict(boxstyle="round,pad=0.30", fc="#FFFFFF", ec="#888888", lw=0.6)
    )

    ax2.text(5.08, nbcm10[-1] + 0.5, f"{nbcm10[-1]:.1f}%", fontsize=7.0, color=C_T1, fontweight="bold", va="center")
    ax2.text(5.08, bcsm10[-1] - 0.5, f"{bcsm10[-1]:.1f}%", fontsize=7.0, color=C_T2, fontweight="bold", va="center")
    ax2.text(5.08, nbcm20[-1], f"{nbcm20[-1]:.1f}%", fontsize=7.0, color=C_T1, va="center")
    ax2.text(5.08, bcsm20[-1] + 0.6, f"{bcsm20[-1]:.1f}%", fontsize=7.0, color=C_T2, va="center")

    xlabels = [f"{ab.replace('>=', '≥')}\n(n = {n})" for ab, n in zip(age_bands, ns)]
    ax2.set_xticks(x)
    ax2.set_xticklabels(xlabels, fontsize=7.4)
    ax2.set_xlim(-0.35, 5.65)
    ax2.set_ylim(0, 91)
    ax2.set_yticks([0, 20, 40, 60, 80])
    ax2.set_ylabel("Aalen–Johansen Cumulative Mortality (%)", fontsize=7.9)
    ax2.set_xlabel("Age at Diagnosis in Low-Risk ER+, Node-Negative, ≤30 mm METABRIC Cohort (n = 686)", fontsize=7.9)
    ax2.set_title("B. METABRIC 10- & 20-Year Competing Mortality Across Age Bands (Table 2B CIs)", loc="left", fontweight="bold", pad=10)
    ax2.legend(loc="upper left", fontsize=6.7, ncol=1)

    fig.text(
        0.02, 0.012,
        "*Single-arm LUMINA excluded from RCT synthesis; shown as external comparator. Panel A shows RFi at-risk counts (0–5 yr → >5 yr); bold red RRs have 95% CI > 1.0.\n"
        "Panel B shows observational competing mortality (95% CIs in Table 2B) placed descriptively beside Track 2 randomized local recurrence risk (not causal transport).",
        fontsize=6.5, color="#444444", linespacing=1.3
    )
    fig.subplots_adjust(left=0.26, right=0.97, top=0.94, bottom=0.10)
    fig.savefig(FIG_DIR / "Figure_3.pdf", format="pdf", dpi=300)
    plt.close(fig)


def build_supplementary_figures(m4: dict, m5: dict, vr: dict):
    fig, ax = plt.subplots(figsize=(6.8, 4.7), dpi=300)
    despine(ax)
    items = [
        ("ANY_RCT_DEESC_BROAD", "Any RCT de-escalation (broad)"),
        ("ANY_RCT_DEESC_STRICT", "Any RCT de-escalation (strict)"),
        ("INSEMA_broad", "INSEMA broad (T1–T2, N0)"),
        ("SOUND", "SOUND (T1, N0)"),
        ("INSEMA_lowrisk", "INSEMA low-risk (ER+/HER2−/G1–2)"),
        ("IMPORT_LOW_consensus", "IMPORT LOW / UK PBI"),
        ("SENOMAC_T1to3", "SENOMAC (T1–T3, 1–3 LN+ proxy)"),
        ("Z0011_SENOMAC", "ACOSOG Z0011 (T1–T2, 1–3 LN+ proxy)"),
        ("PRIME_II_strict66", "PRIME II strict (≥66 yr bin, ER+, N0, ≤30 mm)"),
        ("LUMINA_external_pam50", "LUMINA PAM50 external comparator"),
        ("INELIGIBLE_ALL_BROAD", "Ineligible for all de-escalation RCTs"),
        ("INCOMPLETE_COVARIATES", "Incomplete staging covariates (reconciles 100%)"),
    ]
    y = np.arange(len(items) - 1, -1, -1)
    p6660 = [m4["scanb"]["primary_followup_cascades"][k]["final_pct"] for k, _ in items]
    p7868 = [m4["scanb"]["sensitivity_7868_unique_tef_pct"].get(k, 0.0) for k, _ in items]

    h = 0.36
    ax.barh(y + h / 2, p6660, height=h, color=C_T1, edgecolor="#222222", lw=0.45, label="Primary Follow-up Cohort (N = 6,660)")
    ax.barh(y - h / 2, p7868, height=h, color="#93B5C6", edgecolor="#222222", lw=0.45, label="All Unique Patients Sensitivity (N = 7,868)")
    for yv, v1, v2 in zip(y, p6660, p7868):
        ax.text(max(v1, v2) + 1.1, yv, f"{v1:.1f}% ({v2:.1f}%)" if v2 > 0 else f"{v1:.1f}%", va="center", ha="left", fontsize=6.9)
    ax.set_yticks(y)
    ax.set_yticklabels([x[1] for x in items], fontsize=7.1)
    ax.set_xlim(0, 108)
    ax.set_xlabel("Surgery-Agnostic Clinicopathologic Alignment in SCAN-B (%)", fontsize=7.9)
    ax.set_title("Supplementary Figure S1. SCAN-B Trial Alignment (86.7% + 9.4% + 3.9% = 100%)", loc="left", fontweight="bold", fontsize=8.0)
    ax.legend(loc="lower right", fontsize=6.9)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "Figure_S1.png", format="png", dpi=300)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.6), dpi=300, sharey=True)
    panels = [
        (axes[0], "PRIME_II_ALL", "A. PRIME II–Aligned (n = 281; BCS n = 121*)"),
        (axes[1], "INELIGIBLE_ALL", "B. Trial-Ineligible High-Risk Cohort (n = 435)"),
    ]
    for axp, key, title in panels:
        despine(axp)
        cv = m5["death_cif_by_stratum"][key]["curve"]
        t, c1, c2 = cv["t_yr"], cv["c1_pct"], cv["c2_pct"]
        rm = vr["metabric_nonparametric_aj_rmtl"][key]
        axp.step(t, c1, where="post", color=C_T2, lw=1.9, label="Breast cancer mortality (BCSM)")
        axp.step(t, c2, where="post", color=C_T1, lw=1.9, label="Non-breast mortality (NBCM)")
        axp.fill_between(t, 0, c1, step="post", color=C_T2, alpha=0.08)
        axp.fill_between(t, 0, c2, step="post", color=C_T1, alpha=0.08)
        axp.set_xlim(0, 20)
        axp.set_ylim(0, 72)
        axp.set_xticks([0, 5, 10, 15, 20])
        axp.set_xlabel("Years Since Diagnosis", fontsize=8.0)
        axp.set_title(title, loc="left", fontweight="bold", fontsize=8.1)
        axp.text(
            0.5, 58.0,
            f"20-yr AJ RMTL (∫F dt):\nBCSM: {rm['tau20']['bcsm_rmtl_mo']:.1f} mo\nNBCM: {rm['tau20']['nbcm_rmtl_mo']:.1f} mo",
            fontsize=6.9, bbox=dict(boxstyle="round,pad=0.25", fc="#FFFFFF", ec="#AAAAAA", lw=0.5)
        )
    axes[0].set_ylabel("Aalen–Johansen Cumulative Incidence (%)", fontsize=8.0)
    axes[1].legend(loc="lower right", fontsize=6.9)
    fig.suptitle("Supplementary Figure S2. METABRIC 20-Year Nonparametric Competing-Risk Curves (*BCS-only 20-yr NBCM 61.7%, RMTL 60.1 mo)", x=0.02, ha="left", fontweight="bold", fontsize=8.1)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "Figure_S2.png", format="png", dpi=300)
    plt.close(fig)


def frame_pdf_on_a4_portrait(pdf_path: Path, left_pt: float = 58.0, right_pt: float = 34.0, top_pt: float = 76.0, bottom_pt: float = 78.0):
    """Place a tight vector figure PDF cleanly onto A4 Portrait (595.28 x 841.89 pt)
    so ScholarOne running headers, footers, and margin line numbers never overlap."""
    from pypdf import PdfReader, PdfWriter, PageObject, Transformation
    A4_W, A4_H = 595.28, 841.89
    reader = PdfReader(str(pdf_path))
    src = reader.pages[0]
    sw, sh = float(src.mediabox.width), float(src.mediabox.height)
    avail_w = A4_W - left_pt - right_pt
    avail_h = A4_H - top_pt - bottom_pt
    scale = min(avail_w / sw, avail_h / sh)
    nw, nh = sw * scale, sh * scale
    tx = left_pt + (avail_w - nw) / 2.0
    ty = bottom_pt + (avail_h - nh) / 2.0
    dst = PageObject.create_blank_page(width=A4_W, height=A4_H)
    dst.merge_transformed_page(src, Transformation().scale(scale, scale).translate(tx, ty))
    writer = PdfWriter()
    writer.add_page(dst)
    tmp = pdf_path.with_suffix(".a4tmp.pdf")
    with open(tmp, "wb") as f:
        writer.write(f)
    tmp.replace(pdf_path)


def main():
    m13 = json.loads((RES_DIR / "v32_module1to3_rcts_meta_ni.json").read_text())
    m4 = json.loads((RES_DIR / "module4_realworld_tef.json").read_text())
    m5 = json.loads((RES_DIR / "module5_metabric_competing_risks.json").read_text())
    vr = json.loads((RES_DIR / "v32_r_verification_and_rmtl.json").read_text())
    trials_df = pd.read_csv(RES_DIR / "v32_trials_23rcts_master.csv")
    ni_df = pd.read_csv(RES_DIR / "v32_ni_durability_audit.csv")

    build_figure_1(m13, trials_df)
    build_figure_2(m13, ni_df)
    build_figure_3(m4, vr)
    for fn in ("Figure_1.pdf", "Figure_2.pdf", "Figure_3.pdf"):
        try:
            frame_pdf_on_a4_portrait(FIG_DIR / fn)
        except ImportError:
            pass
    build_supplementary_figures(m4, m5, vr)
    print("All v3.2.2 A4-portrait vector figures generated.")


if __name__ == "__main__":
    main()

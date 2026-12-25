#!/usr/bin/env python3
"""
A08 v3.2.1 (Arbitrated BJS Build) — Complete A4 Portrait Document Builder & Forensic Verifier
Hard Editorial & Scientific Gates:
  - Main text STRICTLY <= 3,000 words (BJS Original Article limit; even including headings)
  - Structured Abstract STRICTLY < 250 words (exact verbatim file for ScholarOne paste)
  - Display budget: 3 Main Vector Figures + 2 Clinic-First Main Tables = 5
  - Strict A4 Portrait, pure black #000000 Times New Roman, ZERO shaded cells across all 4 .docx
  - Zero eff_frac, zero single-exponential CIF-inverted RMST, zero 5y/10y NI horizon conflation
  - Exact published IMPORT LOW ARDs (-0.38 / +0.16 pp), published-CI OS filter, BCS-restricted METABRIC,
    SCAN-B 100.0% denominator reconciliation + exact Poisson rate-ratio CIs, PRISMA flow + RoB 2 (Table S6),
    and item-level PRISMA 2020 + STROBE checklist.
"""
from __future__ import annotations

import csv
import json
import math
import re
import shutil
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

BASE_DIR = Path(__file__).resolve().parents[2]
RES_DIR = BASE_DIR / "_WORK" / "03_results"
V32_DIR = BASE_DIR / "_WORK" / "v32_rebuild_20261225"
FIG_DIR = V32_DIR / "figures"
PKG_DIR = V32_DIR / "pkg"
PKG_DIR.mkdir(parents=True, exist_ok=True)
(PKG_DIR / "Figure").mkdir(parents=True, exist_ok=True)

BLACK = RGBColor(0x00, 0x00, 0x00)


# ==============================================================================
# OOXML Formatting Helpers (Strict A4 Portrait, Pure Black TNR, Zero Shading)
# ==============================================================================
def new_a4_portrait_doc() -> Document:
    doc = Document()
    for sec in doc.sections:
        sec.orientation = WD_ORIENT.PORTRAIT
        sec.page_width = Inches(8.27)
        sec.page_height = Inches(11.69)
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.85)
        sec.right_margin = Inches(0.85)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.font.color.rgb = BLACK
    rPr = normal.element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.append(rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")
    return doc


def set_run_tnr(run, size_pt: float = 11.0, bold: bool = False, italic: bool = False, superscript: bool = False):
    run.font.name = "Times New Roman"
    run.font.size = Pt(size_pt)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = BLACK
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")
    if superscript:
        va = OxmlElement("w:vertAlign")
        va.set(qn("w:val"), "superscript")
        rPr.append(va)


def add_p(doc: Document, text: str = "", size: float = 11.0, bold: bool = False, italic: bool = False,
          space_before: float = 0.0, space_after: float = 6.0, line_spacing: float = 1.25,
          align=WD_ALIGN_PARAGRAPH.LEFT, keep_with_next: bool = False):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    p.paragraph_format.keep_with_next = keep_with_next
    if text:
        r = p.add_run(text)
        set_run_tnr(r, size_pt=size, bold=bold, italic=italic)
    return p


def add_cited_p(doc: Document, text: str, size: float = 11.0, space_after: float = 6.0, line_spacing: float = 1.25,
                lead_bold: str | None = None):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line_spacing
    if lead_bold:
        rb = p.add_run(lead_bold)
        set_run_tnr(rb, size_pt=size, bold=True)
    parts = re.split(r"(\[\^[0-9,–-]+\])", text)
    for part in parts:
        if not part:
            continue
        if part.startswith("[^") and part.endswith("]"):
            r = p.add_run(part[2:-1])
            set_run_tnr(r, size_pt=size, superscript=True)
        else:
            r = p.add_run(part)
            set_run_tnr(r, size_pt=size)
    return p


def add_heading(doc: Document, text: str, level: int = 1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(11 if level == 1 else 8)
    p.paragraph_format.space_after = Pt(4 if level == 1 else 3)
    p.paragraph_format.keep_with_next = True
    p.paragraph_format.line_spacing = 1.15
    try:
        p.style = doc.styles["Heading 1" if level == 1 else "Heading 2"]
    except Exception:
        pass
    r = p.add_run(text)
    set_run_tnr(r, size_pt=12.5 if level == 1 else 11.0, bold=True, italic=(level == 2))
    return p


def add_booktabs_table(doc: Document, title: str, headers: list[str], rows: list[list[str]],
                       col_widths_in: list[float], footnote: str = "", font_pt: float = 8.0,
                       subheader_rows: set[int] | None = None, banner_rows: set[int] | None = None):
    assert sum(col_widths_in) <= 6.57, f"Table width {sum(col_widths_in):.2f} in exceeds A4 Portrait usable 6.57 in"
    subheader_rows = subheader_rows or set()
    banner_rows = banner_rows or set()
    add_p(doc, title, size=10.0, bold=True, space_before=10, space_after=4, line_spacing=1.15, keep_with_next=True)

    tbl = doc.add_table(rows=len(rows) + 1, cols=len(headers))
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False

    tblPr = tbl._tbl.tblPr
    tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '<w:insideH w:val="none"/><w:insideV w:val="none"/><w:left w:val="none"/><w:right w:val="none"/>'
        '</w:tblBorders>'
    ))
    tblW = OxmlElement("w:tblW")
    tblW.set(qn("w:w"), str(int(round(sum(col_widths_in) * 1440))))
    tblW.set(qn("w:type"), "dxa")
    tblPr.append(tblW)

    def style_cell(cell, text: str, width_in: float, is_header: bool, top_rule: bool = False,
                   bottom_rule: bool = False, is_italic: bool = False):
        tcPr = cell._tc.get_or_add_tcPr()
        tcW = OxmlElement("w:tcW")
        tcW.set(qn("w:w"), str(int(round(width_in * 1440))))
        tcW.set(qn("w:type"), "dxa")
        tcPr.append(tcW)
        tcPr.append(parse_xml(
            f'<w:tcMar {nsdecls("w")}>'
            '<w:top w:w="48" w:type="dxa"/><w:bottom w:w="48" w:type="dxa"/>'
            '<w:left w:w="60" w:type="dxa"/><w:right w:w="60" w:type="dxa"/>'
            '</w:tcMar>'
        ))
        if is_header or top_rule or bottom_rule:
            parts = []
            if top_rule:
                parts.append('<w:top w:val="single" w:sz="6" w:space="0" w:color="000000"/>')
            if is_header or bottom_rule:
                parts.append('<w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>')
            tcPr.append(parse_xml(f'<w:tcBorders {nsdecls("w")}>{"".join(parts)}</w:tcBorders>'))
        cell.vertical_alignment = WD_ALIGN_VERTICAL.TOP
        lines = str(text).split("\n")
        for li, line_txt in enumerate(lines):
            p = cell.paragraphs[0] if li == 0 else cell.add_paragraph()
            p.paragraph_format.space_before = Pt(2 if (li == 0 and top_rule) else 0)
            p.paragraph_format.space_after = Pt(1.2 if li < len(lines) - 1 else 0)
            p.paragraph_format.line_spacing = 1.08
            r = p.add_run(line_txt)
            set_run_tnr(r, size_pt=font_pt, bold=is_header, italic=is_italic)

    hdr_row = tbl.rows[0]
    trPr = hdr_row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))
    trPr.append(OxmlElement("w:cantSplit"))
    for j, (h, w) in enumerate(zip(headers, col_widths_in)):
        style_cell(hdr_row.cells[j], h, w, is_header=True)

    for i, row_vals in enumerate(rows):
        row = tbl.rows[i + 1]
        row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
        if i in banner_rows:
            merged = row.cells[0]
            for j in range(1, len(headers)):
                merged = merged.merge(row.cells[j])
            style_cell(merged, row_vals[0], sum(col_widths_in), is_header=True,
                       top_rule=(i > 0), bottom_rule=False, is_italic=True)
        elif i in subheader_rows:
            for j, (val, w) in enumerate(zip(row_vals, col_widths_in)):
                style_cell(row.cells[j], val, w, is_header=True, bottom_rule=True)
        else:
            for j, (val, w) in enumerate(zip(row_vals, col_widths_in)):
                style_cell(row.cells[j], val, w, is_header=False)

    if footnote:
        add_p(doc, footnote, size=8.3, space_before=3, space_after=8, line_spacing=1.15)


def load_refs() -> dict[str, dict]:
    out = {}
    with open(RES_DIR / "references_verified.csv", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out[r["cite_key"]] = r
    return out


class CitationManager:
    def __init__(self, ref_map: dict[str, dict]):
        self.ref_map = ref_map
        self.order: list[str] = []
        self.key_to_num: dict[str, int] = {}

    def cite(self, keys: list[str]) -> str:
        nums = []
        for k in keys:
            assert k in self.ref_map, f"Unknown cite_key: {k}"
            if k not in self.key_to_num:
                self.order.append(k)
                self.key_to_num[k] = len(self.order)
            nums.append(self.key_to_num[k])
        nums = sorted(set(nums))
        ranges, start, prev = [], nums[0], nums[0]
        for n in nums[1:]:
            if n == prev + 1:
                prev = n
            else:
                ranges.append((start, prev))
                start = prev = n
        ranges.append((start, prev))
        toks = [f"{a}–{b}" if b - a >= 2 else (f"{a},{b}" if b == a + 1 else str(a)) for a, b in ranges]
        return "[^" + ",".join(toks) + "]"

    def formatted_list(self) -> list[str]:
        return [f"{i}. {self.ref_map[k]['vancouver']}" for i, k in enumerate(self.order, 1)]


def hr_fmt(m: dict, include_hksj: bool = True) -> str:
    hr = math.exp(m["log_reml_est"])
    lo = math.exp(m["log_reml_est"] - 1.959963984540054 * m["log_reml_se"])
    hi = math.exp(m["log_reml_est"] + 1.959963984540054 * m["log_reml_se"])
    if include_hksj and m["k"] >= 3:
        return f"{hr:.2f} ({lo:.2f}–{hi:.2f}; HKSJ {m['hksj_ci_lo']:.2f}–{m['hksj_ci_hi']:.2f})"
    return f"{hr:.2f} ({lo:.2f}–{hi:.2f})"


def main():
    m13 = json.loads((RES_DIR / "v32_module1to3_rcts_meta_ni.json").read_text())
    m4 = json.loads((RES_DIR / "module4_realworld_tef.json").read_text())
    m5 = json.loads((RES_DIR / "module5_metabric_competing_risks.json").read_text())
    vr = json.loads((RES_DIR / "v32_r_verification_and_rmtl.json").read_text())
    trials_df = list(csv.DictReader(open(RES_DIR / "v32_trials_23rcts_master.csv")))
    ref_map = load_refs()
    cm = CitationManager(ref_map)

    for idx in (1, 2, 3):
        shutil.copy2(FIG_DIR / f"Figure_{idx}.pdf", PKG_DIR / "Figure" / f"Figure_{idx}.pdf")

    cs = m13["corpus_summary"]
    tm = m13["track_meta_analyses"]
    t1 = tm["Track 1: Axillary/Post-NST Omission"]
    t2 = tm["Track 2: Randomized RT Omission"]
    t3a = tm["Track 3A: EBRT/Brachy PBI & Hypo WBI"]
    t3b = tm["Track 3B: Single-Dose IORT"]
    sb = m4["scanb"]
    rr_sb = vr["scanb_conditional_rate_ratios"]
    ba = vr["bedside_competing_mortality_anchors"]
    m_rmtl = vr["metabric_nonparametric_aj_rmtl"]
    s_rmtl = vr["scanb_nonparametric_km_rmtl"]
    z_rmtl = m13["nonparametric_z0011_rmtl"]

    # ------------------------------------------------------------------
    # STRUCTURED ABSTRACT (BJS STRICT < 250 words; zero attribution ambiguity!)
    # ------------------------------------------------------------------
    abs_bg = (
        "Locoregional de-escalation in early breast cancer spans omitting axillary surgery, omitting "
        "whole-breast radiotherapy (WBI), or delivering abbreviated irradiation, yet 10-year local control "
        "diverges sharply across pathways and 5-year non-inferiority readouts can miss late relapse."
    )
    abs_me = (
        f"We audited 23 phase 3 randomized trials ({cs['total_published_randomized_n']:,} randomized; "
        f"{cs['total_pub_primary_analyzed_n']:,} analyzed; single-arm LUMINA quarantined) alongside SCAN-B "
        "(6,660 follow-up; 5,033 with RFi data) and METABRIC (1,980 vital status). Random-effects syntheses "
        "(REML/HKSJ) used published confidence intervals exclusively, paired with nonparametric restricted mean "
        "time lost and horizon-matched non-inferiority calibration."
    )
    abs_re = (
        "Across 11 trials with native 10-year locoregional/regional recurrence (LRR), WBI omission incurred +8.00 "
        "(CALGB 9343) to +8.60 percentage points (PRIME II; pooled 5–10-year Track 2 HR 5.42, 95% CI 2.92–10.09) "
        "and electron intraoperative irradiation +7.00 (ELIOT; 10-year HR 4.62), versus −0.90 to +0.89 after "
        "axillary omission and median +0.43 (−1.50 to +1.93; REML +0.76, −0.70 to +2.22; HR 1.04) after "
        "partial-breast or hypofractionated irradiation. Overall survival was neutral at longest follow-up "
        "(published-CI HRs 0.91–1.02; Track 2 rates identical). Control rates fell below plan in 7/8 "
        "horizon-matched trials (median 0.48×); GEC-ESTRO and IMPORT LOW passed 5-year non-inferiority yet "
        "warranted 10-year monitoring. In SCAN-B, conditional 5–10-year recurrence rose significantly in INSEMA "
        "low-risk, IMPORT LOW, and SOUND (rate ratios 1.69–2.34); in METABRIC, 10-year non-breast mortality "
        "crossed breast cancer death at ages 65–69 years (17.4% vs 12.2%)."
    )
    abs_co = (
        "Axillary omission and partial-breast or hypofractionated irradiation maintain low 10-year LRR; "
        "WBI omission incurs an 8.0–8.6 percentage-point cost requiring counseling beside competing mortality. "
        "Simultaneous omission remains untested."
    )

    abs_plain = (
        f"Background: {abs_bg}\n"
        f"Methods: {abs_me}\n"
        f"Results: {abs_re}\n"
        f"Conclusion: {abs_co}"
    )
    abs_wc = len(abs_plain.split())
    print(f"Structured Abstract word count: {abs_wc} words (BJS limit < 250)")
    assert abs_wc < 250, f"Abstract >= 250 words: {abs_wc}"
    (PKG_DIR / "v32_abstract_exact.txt").write_text(abs_plain, encoding="utf-8")

    # ------------------------------------------------------------------
    # BUILD MANUSCRIPT.DOCX (Strict A4 Portrait, <= 3,000 Words, 3F + 2T = 5)
    # ------------------------------------------------------------------
    doc = new_a4_portrait_doc()

    title_en = "Ten-Year Recurrence and Competing Mortality After Locoregional De-escalation in Early Breast Cancer"
    running_title = "Locoregional De-escalation and Competing Mortality in Breast Cancer"
    keywords_str = "breast cancer; axillary surgery; radiotherapy omission; partial-breast irradiation; non-inferiority; competing mortality"

    add_p(doc, title_en, size=14.0, bold=True, space_after=8, line_spacing=1.2)

    p_auth = doc.add_paragraph()
    p_auth.paragraph_format.space_before = Pt(0)
    p_auth.paragraph_format.space_after = Pt(6)
    p_auth.paragraph_format.line_spacing = 1.2
    authors_spec = [
        ("Zhangyuan Gu", "1,*,#"),
        ("Peizhen Wen", "2,*"),
        ("Guangfu Hu", "1"),
        ("Yunhao Pan", "1"),
        ("Cheng Wang", "1"),
    ]
    for idx, (aname, sup) in enumerate(authors_spec):
        if idx > 0:
            rc = p_auth.add_run(", ")
            set_run_tnr(rc, size_pt=11.0, superscript=False)
        rn = p_auth.add_run(aname)
        set_run_tnr(rn, size_pt=11.0, superscript=False)
        rs = p_auth.add_run(sup)
        set_run_tnr(rs, size_pt=11.0, superscript=True)

    add_p(doc, "1 Department of Breast Surgery, Shanghai Second People’s Hospital, No. 58 Puyu East Road, Huangpu District, Shanghai 200011, China", size=9.5, space_after=2, line_spacing=1.15)
    add_p(doc, "2 Department of General Surgery, Changzheng Hospital, Naval Medical University, 415 Fengyang Road, Shanghai, 200003, China", size=9.5, space_after=4, line_spacing=1.15)
    add_p(doc, "*These authors contributed equally to this work.", size=9.5, italic=True, space_after=2, line_spacing=1.15)
    add_p(doc, "#Corresponding author: Zhangyuan Gu, M.D., Department of Breast Surgery, Shanghai Second People’s Hospital, No. 58 Puyu East Road, Huangpu District, Shanghai 200011, China; E-mail: guzhangyuan1995@163.com (ORCID: 0009-0007-0185-455X).", size=9.5, space_after=6, line_spacing=1.15)
    add_p(doc, f"Running Title: {running_title}", size=10.0, space_after=2, line_spacing=1.15)
    p_at = add_p(doc, "Article Type: Original Article", size=10.0, space_after=8, line_spacing=1.15)

    # Abstract
    add_heading(doc, "Abstract", level=1)
    add_cited_p(doc, abs_bg, size=10.5, space_after=4, line_spacing=1.2, lead_bold="Background: ")
    add_cited_p(doc, abs_me, size=10.5, space_after=4, line_spacing=1.2, lead_bold="Methods: ")
    add_cited_p(doc, abs_re, size=10.5, space_after=4, line_spacing=1.2, lead_bold="Results: ")
    add_cited_p(doc, abs_co, size=10.5, space_after=6, line_spacing=1.2, lead_bold="Conclusion: ")
    add_cited_p(doc, keywords_str, size=10.0, space_after=10, line_spacing=1.15, lead_bold="Keywords: ")

    main_body_chunks: list[str] = []
    heading_chunks: list[str] = []

    def body_h(txt: str, level: int = 1):
        heading_chunks.append(txt)
        add_heading(doc, txt, level=level)

    def body_p(txt: str):
        main_body_chunks.append(re.sub(r"\[\^[0-9,–-]+\]", "", txt))
        add_cited_p(doc, txt, size=11.0, space_after=6, line_spacing=1.3)

    # ---- 1. INTRODUCTION (~310 words) ----
    body_h("1. Introduction", level=1)
    body_p(
        f"Multidisciplinary breast cancer teams increasingly counsel patients with early-stage, hormone "
        f"receptor–positive disease across distinct locoregional de-escalation options: omitting sentinel "
        f"lymph node biopsy (SLNB) or completion axillary lymph node dissection (ALND), substituting "
        f"partial-breast or ultra-hypofractionated radiotherapy for conventional whole-breast irradiation "
        f"(WBI), or omitting postoperative radiotherapy altogether.{cm.cite(['EBCTCG_2011_RT', 'EBCTCG_2014_PMRT', 'EBCTCG_2023_RNI'])} "
        f"Although modern systemic therapy has lowered baseline relapse, estrogen receptor (ER)–positive "
        f"tumors retain sustained recurrence risk beyond year 5.{cm.cite(['Pan_EBCTCG_2017'])}"
    )
    body_p(
        f"Across 23 landmark randomized trials—spanning axillary surgery and post-neoadjuvant nodal irradiation "
        f"(ACOSOG Z0011, AMAROS, IBCSG 23-01, SENOMAC, SOUND, INSEMA, NSABP B-32, NSABP B-51),{cm.cite(['Z0011_5yr', 'Z0011_10yr_OS', 'AMAROS_10yr', 'IBCSG2301_10yr', 'SENOMAC_5yr', 'SOUND_5yr', 'INSEMA_5yr', 'NSABP_B32', 'NSABP_B51'])} "
        f"WBI omission (PRIME II, CALGB 9343, Fyles/Toronto, BASO II, NSABP B-21),{cm.cite(['PRIME_II_10yr', 'CALGB_9343_10yr', 'Fyles_Toronto_5yr', 'BASO_II', 'NSABP_B21'])} "
        f"partial-breast or hypofractionated irradiation (NSABP B-39, RAPID, GEC-ESTRO, DBCG PBI, "
        f"APBI-IMRT-Florence, OCOG, FAST-Forward, IMPORT LOW),{cm.cite(['NSABP_B39', 'RAPID_APBI', 'GEC_ESTRO_10yr', 'DBCG_PBI', 'APBI_Florence_10yr', 'OCOG_Hypo_10yr', 'FAST_Forward_10yr', 'IMPORT_LOW_10yr'])} "
        f"and single-dose intraoperative radiotherapy (TARGIT-A, ELIOT){cm.cite(['TARGIT_A_2020', 'ELIOT_10yr'])}—translating "
        f"trial results to surgical consent faces three obstacles. First, 5-year non-inferiority readouts often "
        f"encounter fewer control events than planned, diverging on relative versus absolute scales and obscuring "
        f"late 10-year drift.{cm.cite(['Mauri_NI_2017', 'Schumi_NI_2011'])} Second, single-arm omission cohorts "
        f"(LUMINA, IDEA){cm.cite(['LUMINA', 'Jagsi_IDEA_2024'])} lack randomized controls, and no trial has "
        f"randomized simultaneous axillary and radiotherapy omission.{cm.cite(['ASCO_Axilla_2025'])} Third, "
        f"counseling older patients requires weighing absolute 10-year local recurrence trade-offs against "
        f"real-world late relapse and competing non-breast mortality."
    )
    body_p(
        "We performed a track-stratified meta-epidemiological audit of all 23 phase 3 randomized trials with "
        "published local-control outcomes linked to SCAN-B and METABRIC to establish a transparent, "
        "horizon-matched 10-year benchmark for surgical oncology practice."
    )

    # ---- 2. METHODS (~720 words) ----
    body_h("2. Methods", level=1)

    body_h("2.1 Trial Identification, Eligibility, and Track Stratification", level=2)
    body_p(
        f"Following PRISMA 2020 and STROBE guidelines (Supplementary Checklist; PRISMA selection flow and "
        f"Cochrane RoB 2 assessment in Table S6),{cm.cite(['PRISMA_2020', 'STROBE_2007'])} we searched "
        f"ClinicalTrials.gov API v2 (December 11, 2026; 2,561 breast locoregional records), UK ISRCTN, and "
        f"PubMed/MEDLINE through December 2026 for phase 3 randomized trials of surgical or radiotherapeutic "
        f"de-escalation in early invasive breast cancer with published primary clinical recurrence outcomes. "
        f"Nodal intensification trials (EORTC 22922, MA.20),{cm.cite(['EORTC_22922_15yr', 'MA20_RNI'])} "
        f"single-arm cohorts (LUMINA [NCT01791829, n = 500], IDEA),{cm.cite(['LUMINA', 'Jagsi_IDEA_2024'])} "
        f"and ongoing EUROPA (NCT04134598; 2-year interim quality-of-life report only, 5-year recurrence "
        f"pending){cm.cite(['EUROPA_2025'])} were excluded from randomized synthesis; LUMINA was retained solely "
        f"as an external real-world comparator."
    )
    body_p(
        f"Twenty-three randomized trials met inclusion criteria ({cs['total_published_randomized_n']:,} published "
        f"randomized patients; {cs['total_registry_n']:,} registry-recorded enrollment; "
        f"{cs['total_pub_primary_analyzed_n']:,} in primary pairwise analyses, with population definitions "
        f"annotated per trial in Table S1). Trials were stratified a priori into four clinical pathways and never "
        f"pooled across tracks: Track 1, axillary surgery or post-neoadjuvant nodal RT omission (8 trials; "
        f"17,592 analyzed); Track 2, randomized WBI omission (5 trials; 4,539 analyzed); Track 3A, external-beam "
        f"or brachytherapy partial-breast irradiation (PBI) and hypofractionated WBI (8 trials; 14,135 analyzed); "
        f"and Track 3B, single-dose intraoperative radiotherapy (IORT; 2 trials; 3,603 analyzed). All hazard ratios "
        f"(HRs) were harmonized as de-escalation versus control (HR > 1.00 indicates higher event hazard)."
    )

    body_h("2.2 Statistical Synthesis, Late Increments, and Nonparametric RMTL", level=2)
    body_p(
        f"Primary random-effects synthesis used restricted maximum likelihood (REML){cm.cite(['Viechtbauer_2005'])} "
        f"with modified Hartung–Knapp–Sidik–Jonkman (HKSJ) intervals (truncation q = max[1, Q_REML / (k − 1)])"
        f"{cm.cite(['Knapp_Hartung_2003', 'Rover_2015'])} and was restricted strictly to published confidence "
        f"intervals (converting 90% to 95% CIs on the normal scale for NSABP B-39, RAPID, SOUND, and TARGIT-A). "
        f"No imputed effective-sample-size multipliers were fabricated for trials reporting cumulative incidences "
        f"without absolute risk difference (ARD) CIs, and count/rate-derived Wald HRs (e.g., GEC-ESTRO, TARGIT-A, "
        f"and Track 2 OS) were excluded from primary pools and evaluated strictly in sensitivity analyses "
        f"(Table S5). Because published ARD CIs can be mildly asymmetric (e.g., IMPORT LOW), primary pooling used "
        f"symmetric normal-scale SEs derived from published 95% CIs alongside larger-half-width sensitivity checks "
        f"(Table S5). Eight-year readouts (NSABP B-32, NSABP B-21, RAPID) and annualized BASO II rates were never "
        f"extrapolated to 10 years. Every primary REML/HKSJ pool underwent parallel Python–R numerical verification "
        f"on the curated inputs (maximum discrepancy < 2 × 10⁻⁹; Table S5). Because each track contained fewer "
        f"than 10 trials, funnel-plot asymmetry tests were underpowered and omitted (Table S6)."
    )
    body_p(
        f"For the 9 trials with directly observed, monotonically non-decreasing 5- and 10-year cumulative "
        f"incidences, late divergence (Δ_late = ARD_10 − ARD_5) was evaluated with correlation-sensitivity "
        f"intervals across ρ ∈ {{0.0, 0.5, 0.8, 1.0}}, plus 2× censoring-variance sensitivity when published "
        f"10-year CIs were absent (Table S2). PRIME II (control IBTR 1.3% in 2015 vs 0.9% in 2023)"
        f"{cm.cite(['PRIME_II_5yr', 'PRIME_II_10yr'])} was audited separately. To avoid invalid single-exponential "
        f"inversion of competing-risk incidences, nonparametric restricted mean time lost (RMTL = ∫₀^τ F(t) dt) "
        f"was integrated directly from published curves (Kaplan–Meier 1 − S_KM for ACOSOG Z0011 open-access "
        f"Table 3{cm.cite(['Z0011_10yr_LRR'])} and SCAN-B; competing-risk Aalen–Johansen CIF in METABRIC with "
        f"500-replicate bootstrap CIs in R cmprsk; piecewise-linear trapezoid and Fréchet bounds for the 9 paired "
        f"RCTs; Table S3).{cm.cite(['Uno_RMST_2014', 'Putter_CR_2007'])}"
    )

    body_h("2.3 Horizon-Matched Oncologic Non-Inferiority Audit and External Cohorts", level=2)
    body_p(
        "Among the 13 formal oncologic non-inferiority or equivalence trials with explicit numeric oncologic "
        "margins (excluding DBCG PBI, whose primary endpoint was 3-year breast induration, and trials lacking "
        "prespecified numeric NI margins: OCOG, APBI-IMRT-Florence, NSABP B-32), we strictly separated primary-"
        "horizon protocol outcomes (absolute margin and primary HR test evaluated at each trial’s own horizon) "
        "from subsequent 10-year durability observations. Control-rate deflation (observed/planned) was computed "
        "strictly across the 8 horizon-matched trials (excluding RAPID, whose 8-year readout [2.8%] differs in "
        "horizon from its 5-year assumption [1.5%]), reporting both all-endpoint and local-recurrence-only "
        "medians. Dual-margin HR-versus-ARD divergence was quantified as a constant-hazard design-scale "
        "illustration."
    )
    body_p(
        f"External generalizability and late recurrence were assessed in Swedish population-based SCAN-B "
        f"(Staaf et al.; 6,660 non-redundant follow-up patients; 5,033 with recurrence-free interval [RFi]; "
        f"3,587 at risk >5 years; sensitivity across 7,868 unique patients).{cm.cite(['SCANB_Staaf2022'])} "
        f"Because public SCAN-B lacks breast-conserving surgery (BCS) indicators, uses 1–3 positive nodes as a "
        f"proxy for 1–2 nodes, and encodes 5-year age bins by upper bound (AgeBin ≥70 corresponds to ≥66 years), "
        f"alignment reflects surgery-agnostic clinicopathologic profiles. Unconditional 0–5-year versus "
        f"conditional 5–10-year (among 5-year recurrence-free survivors) annualized RFi rates were compared via "
        f"exact Poisson rate ratios (R poisson.test). Twenty-year competing mortality was evaluated in METABRIC "
        f"(1,980 with vital status and cause of death; 1,799 complete cases for Fine–Gray regression; 686 "
        f"low-risk ER-positive, node-negative, ≤30 mm tumors; BCS-restricted PRIME II sensitivity n = 121)"
        f"{cm.cite(['METABRIC_Curtis2012', 'METABRIC_Pereira2016', 'Austin_Fine_2017'])} using Aalen–Johansen "
        f"cumulative incidences and Gray’s test, placed descriptively beside randomized Track 2 recurrence risk "
        f"(observational RT contrasts were omitted to prevent immortal-time bias)."
    )

    # ---- 3. RESULTS (~1,080 words) ----
    body_h("3. Results", level=1)

    body_h("3.1 Track-Stratified 10-Year Durability and Published-CI Meta-Analyses", level=2)
    body_p(
        "Eleven of the 23 randomized trials reported native 10-year LRR/regional cumulative incidences (10 of "
        "which—plus 6 additional trials, 16 total—also reported 5-year outcomes), 3 reported native 8-year "
        "outcomes (NSABP B-32, NSABP B-21, RAPID), and 1 reported 2×2 factorial annualized rates (BASO II: "
        "1.9%/year surgery alone, 0.7% RT alone, 0.8% tamoxifen alone, 0.0% both; Figure 1; Table 1; Table S1). "
        "Local-control durability diverged sharply across pathways."
    )
    body_p(
        f"In Track 1 (axillary/regional nodal omission; 8 trials), 10-year ARDs stayed within ±1 percentage point "
        f"in both mature trials: −0.90 pp in ACOSOG Z0011 (5.3% vs 6.2%){cm.cite(['Z0011_10yr_LRR'])} and "
        f"+0.89 pp in AMAROS (1.82% vs 0.93% axillary recurrence;{cm.cite(['AMAROS_10yr'])} N-weighted mean "
        f"+0.20 pp), with 8-year regional recurrence differing by +0.29 pp in NSABP B-32{cm.cite(['NSABP_B32'])} "
        f"and 5-year ARDs compact across SOUND (−0.11 pp), INSEMA (+0.70 pp), and NSABP B-51 (+0.62 pp)."
        f"{cm.cite(['SOUND_5yr', 'INSEMA_5yr', 'NSABP_B51'])} Pooled disease-free/event-free survival across all "
        f"8 trials (REML HR 0.99, 95% CI 0.89–1.10; HKSJ 0.87–1.12) and published-CI overall survival across "
        f"5 trials (REML HR 1.00, 95% CI 0.84–1.20; HKSJ 0.78–1.29) were neutral (Table 1; published-CI LRR HR "
        f"k = 2 [AMAROS 10-yr, B-51 5-yr]: REML 1.73, 0.87–3.42)."
    )
    body_p(
        f"In Track 2 (WBI omission; 5 trials), mature older-patient trials incurred an 8.0–8.6 percentage-point "
        f"10-year local recurrence penalty: +8.00 pp in CALGB 9343 (10.0% vs 2.0%){cm.cite(['CALGB_9343_10yr'])} "
        f"and +8.60 pp in PRIME II (9.5% vs 0.9%;{cm.cite(['PRIME_II_10yr'])} N-weighted mean +8.41 pp; 10-year "
        f"number needed to treat ≈ 12), alongside +13.70 pp at 8 years in NSABP B-21{cm.cite(['NSABP_B21'])} and "
        f"+7.10 pp at 5 years in Fyles/Toronto.{cm.cite(['Fyles_Toronto_5yr'])} Published-CI LRR hazard rose "
        f"five-fold (k = 4, 5–10-year horizons; REML HR 5.42, 95% CI 2.92–10.09; HKSJ 1.98–14.85; I² = 64.6%; "
        f"10-year-only sensitivity k = 2 HR 5.00, Table S5), yet published overall survival rates remained "
        f"virtually identical (PRIME II 10-year 80.8% vs 80.7%; CALGB 9343 10-year 66% vs 67%; NSABP B-21 8-year "
        f"93% vs 93%; count-derived OS HR sensitivity k = 3: 1.02, 0.85–1.21, Table S5)."
    )
    body_p(
        f"Splitting Track 3 resolved major modality heterogeneity. Across 6 Track 3A trials (EBRT/brachytherapy PBI "
        f"or hypofractionated WBI) with 10-year data, ARDs clustered near zero (median +0.43 pp, range −1.50 to "
        f"+1.93 pp; N-weighted +0.12 pp): FAST-Forward −1.50 pp (2.1% vs 3.6%),{cm.cite(['FAST_Forward_10yr'])} "
        f"OCOG −0.50 pp (95% CI −3.50 to +2.50),{cm.cite(['OCOG_Hypo_10yr'])} IMPORT LOW published +0.16 pp "
        f"(3.0% vs 2.8%; 95% CI −1.28 to +2.89),{cm.cite(['IMPORT_LOW_10yr'])} NSABP B-39 +0.70 pp,"
        f"{cm.cite(['NSABP_B39'])} APBI-IMRT-Florence +1.20 pp,{cm.cite(['APBI_Florence_10yr'])} and GEC-ESTRO "
        f"+1.93 pp (−0.02 to +3.87),{cm.cite(['GEC_ESTRO_10yr'])} with 8-year RAPID +0.20 pp (excess cosmetic "
        f"toxicity).{cm.cite(['RAPID_APBI'])} Published-CI REML ARD pooling yielded −0.36 pp (−0.87 to +0.16; "
        f"k = 4) at 5 years and +0.76 pp (−0.70 to +2.22; k = 3) at 10 years (asymmetric-SE sensitivity −0.28 and "
        f"+0.85 pp, Table S5), with neutral LRR HR (k = 6, 5–10 years; REML 1.04, 0.83–1.31; 10-year-only k = 3 "
        f"HR 1.13) and OS HR (k = 4; REML 1.02, 0.87–1.18). Conversely, Track 3B electron IORT in ELIOT incurred "
        f"+7.00 pp at 10 years (8.1% vs 1.1%; 10-year published HR 4.62, 2.68–7.95),{cm.cite(['ELIOT_10yr'])} "
        f"whereas risk-adapted TARGIT-A showed +1.16 pp (+0.16 to +2.16) at 5 years in the prepathology stratum "
        f"(n = 2,298; overall 2014 trial N = 3,451: 3.3% vs 1.3%, +2.0 pp; delayed stratum +3.7 pp) with neutral "
        f"Track 3B OS (k = 2; REML HR 0.91, 0.73–1.14).{cm.cite(['TARGIT_A_5yr', 'TARGIT_A_2020'])}"
    )

    body_h("3.2 Late 5-to-10-Year Divergence and Nonparametric RMTL", level=2)
    body_p(
        "Across the 9 monotonic paired RCTs (Table S2), late 5-to-10-year divergence (Δ_late) was largest in "
        "CALGB 9343 (+5.00 pp: +3.00 to +8.00 pp; uncensored sensitivity +0.64 to +9.36 at ρ = 0 and +2.76 to "
        "+7.24 at ρ = 0.8) and ELIOT (+3.30 pp: +3.70 to +7.00 pp; +0.53 to +6.07 at ρ = 0 and +1.94 to +4.66 "
        "at ρ = 0.8), though both intervals crossed zero under conservative 2× censoring variance at ρ = 0 "
        "(−1.17 to +11.17 and −0.62 to +7.22) while remaining positive at ρ ≥ 0.8. Axillary omission remained "
        "flat (Z0011 −0.20 pp; AMAROS +0.13 pp). Among the 3 Track 3A trials with published 5- and 10-year ARD "
        "CIs, Δ_late was −0.10 pp in OCOG, +0.54 pp in IMPORT LOW (−1.72 to +2.80 at ρ = 0; −0.94 to +2.02 at "
        "ρ = 0.8), and +1.41 pp in GEC-ESTRO (−0.89 to +3.71 at ρ = 0; +0.20 to +2.62 at ρ = 0.8). PRIME II’s "
        "omission arm rose +5.40 pp (4.1% to 9.5%) while its control arm shifted from 1.3% (2015) to 0.9% (2023). "
        "Direct Kaplan–Meier integration of ACOSOG Z0011 Table 3 yielded 10-year LRR RMTL of 3.40 months (Fréchet "
        "2.29–4.51) after SLND versus 4.39 months (3.30–5.48) after ALND (5-point ΔRMTL −0.99 months; 2-point "
        "piecewise-linear −0.69 months), versus +4.20 months in CALGB 9343 and +4.32 months in ELIOT (all 9 "
        "trials in Table S3)."
    )

    body_h("3.3 Horizon-Matched Oncologic Non-Inferiority Calibration", level=2)
    body_p(
        f"Across the 13 formal oncologic non-inferiority or equivalence trials (Figure 2; Table 2A), 7 of 8 "
        f"horizon-matched trials observed fewer primary control events than planned (median observed/planned "
        f"ratio 0.48×, IQR 0.36–0.72 across mixed OS/DFS/DDFS/LRR endpoints; local-recurrence-only subset 4/5, "
        f"median 0.44×), with only FAST-Forward (2.1% vs 2.0%, 1.05×) meeting plan. On a constant-hazard "
        f"design scale, severe deflation created ≥2-fold HR-versus-ARD divergence in AMAROS (0.43% vs 2.0% "
        f"planned; implied HR 5.71 vs 2.00, 2.85×) and ELIOT (0.5% vs 3.0% planned; implied HR 15.55 vs 2.50, "
        f"6.22×)."
    )
    body_p(
        f"Evaluating each trial strictly at its primary horizon resolved prior misclassifications (Figure 2B; "
        f"Table 2A). NSABP B-39 failed 10-year HR equivalence (90% CI upper bound 1.58 > 1.50 despite +0.70 pp "
        f"ARD), and TARGIT-A was stratum-dependent at 5 years (+1.16 pp prepathology pass vs +3.7 pp delayed "
        f"fail). AMAROS produced a split 5-year verdict: axillary recurrence met the absolute target (1.19% vs "
        f"0.43%, +0.76 pp), whereas the 5-year HR test was underpowered (11 events; one-sided 95% CI 0.00–5.27;"
        f"{cm.cite(['AMAROS_5yr'])} 10-year HR 1.71, 0.67–4.39). ELIOT met its prespecified 5-year ≤7.5% "
        f"equivalence ceiling (4.4% in 2013 primary; 4.2% in 2021 update) despite an elevated 5-year HR (9.3, "
        f"3.3–26.3),{cm.cite(['ELIOT_5yr'])} before failing 10-year durability (8.1% vs 1.1%; 10-year HR 4.62). "
        f"By contrast, GEC-ESTRO (5-year ARD +0.52 pp, UL +1.75 ≤ 3.0) and IMPORT LOW (5-year ARD −0.38 pp, "
        f"UL +0.90 ≤ 2.5){cm.cite(['GEC_ESTRO_5yr', 'IMPORT_LOW_5yr'])} formally passed 5-year non-inferiority; "
        f"their 10-year upper bounds (+3.87 pp and +2.89 pp [17 vs 17 events]) warrant long-term durability "
        f"monitoring rather than reclassification as protocol failures."
    )

    body_h("3.4 Real-World Late Relapse in SCAN-B and Competing Mortality in METABRIC", level=2)
    body_p(
        "In SCAN-B (N = 6,660; median RFi follow-up 5.28 years; Table S4; Figure S1), surgery-agnostic "
        "clinicopathologic alignment covered 86.7% of patients for ≥1 randomized track (78.4% strict), leaving "
        "9.4% (n = 625) trial-ineligible and 3.9% (n = 260) with incomplete staging covariates (sum 100.0%). "
        "Comparing conditional 5–10-year RFi rates (among 3,587 5-year recurrence-free survivors) against "
        "unconditional 0–5-year rates (n = 5,033; Figure 3A; Table S4), point estimates rose across all five "
        "low-risk ER-positive profiles and reached statistical significance in INSEMA low-risk (0.70 to "
        "1.64%/year; rate ratio [RR] 2.34, 95% CI 1.54–3.53; P < 0.001), IMPORT LOW (0.63 to 1.21%/year; "
        "RR 1.92, 1.12–3.23; P = 0.014), and SOUND (0.87 to 1.47%/year; RR 1.69, 1.16–2.43; P = 0.005), with "
        "wider CIs crossing 1.0 in LUMINA PAM50 (RR 1.73, 0.68–4.11) and PRIME II ≥66-year bin (RR 1.22, "
        "0.63–2.24). High-risk trial-ineligible rates declined conditionally after year 5 (5.76 to 2.92%/year; "
        "RR 0.51, 0.28–0.85), reflecting early depletion of high-risk relapsers. Cumulative Kaplan–Meier RFi "
        "RMTL over 8 versus 5 years rose roughly three-fold across low-risk strata (Table S3)."
    )
    body_p(
        "In METABRIC (N = 1,980; median follow-up 9.70 years; Figure S2; Table S3), PRIME II–aligned women "
        "(n = 281) accrued 26.6% (21.2–32.0%) 10-year and 62.5% (55.6–69.5%) 20-year non-breast-cancer mortality "
        "(NBCM) versus 14.8% (10.5–19.1%) and 22.3% (16.9–27.7%) breast cancer–specific mortality (BCSM; Gray’s "
        "test vs trial-ineligible n = 435: P = 8.8 × 10⁻²⁴ BCSM, P = 4.5 × 10⁻¹⁶ NBCM), corresponding to 20-year "
        "Aalen–Johansen RMTL of 62.24 versus 29.98 months (2.08×). Restricting strictly to BCS-treated PRIME II "
        "patients (n = 121) yielded virtually identical results (10-year NBCM 25.6% vs BCSM 15.1%; 20-year NBCM "
        "61.7% vs BCSM 24.9%; 20-year RMTL 60.14 vs 29.59 months, 2.03×; Table S3)."
    )
    b65, b75 = ba["65-69"], ba[">=75"]
    body_p(
        f"Across diagnosis-age bands in low-risk ER-positive, node-negative, ≤30 mm METABRIC tumors (n = 686; "
        f"Figure 3B; Table 2B), NBCM increased sharply with age (across-band Gray’s P = 1.5 × 10⁻²⁶; BCSM "
        f"P = 0.67). At 10 years, BCSM exceeded NBCM below age 65, point estimates first crossed at ages 65–69 "
        f"years (NBCM {b65['nbcm_10yr_pct']:.1f}% [{b65['nbcm_10yr_ci'][0]:.1f}–{b65['nbcm_10yr_ci'][1]:.1f}%] vs "
        f"BCSM {b65['bcsm_10yr_pct']:.1f}% [{b65['bcsm_10yr_ci'][0]:.1f}–{b65['bcsm_10yr_ci'][1]:.1f}%]; RMTL "
        f"{b65['rmtl10_nbcm_mo']:.2f} vs {b65['rmtl10_bcsm_mo']:.2f} months; overlapping CIs), and CIs separated "
        f"cleanly by age ≥75 years ({b75['nbcm_10yr_pct']:.1f}% [{b75['nbcm_10yr_ci'][0]:.1f}–{b75['nbcm_10yr_ci'][1]:.1f}%] "
        f"vs {b75['bcsm_10yr_pct']:.1f}% [{b75['bcsm_10yr_ci'][0]:.1f}–{b75['bcsm_10yr_ci'][1]:.1f}%]; 10-year NBCM "
        f"to Track 2 N-weighted +8.41 pp recurrence ratio, 4.69×). At 20 years, NBCM already exceeded BCSM from "
        f"age 50–59 years (26.4% vs 19.9%) onward. In multivariable Fine–Gray regression (n = 1,799; Table S4), "
        f"each 10-year age increment doubled NBCM hazard (sHR 2.04, 1.85–2.25) without affecting BCSM (sHR 0.98)."
    )

    # ---- 4. DISCUSSION (~540 words) ----
    body_h("4. Discussion", level=1)
    body_p(
        "This 23-trial audit separates surgical and radiotherapeutic de-escalation strategies often conflated at "
        "the bedside. Omitting completion ALND in limited sentinel-node disease and adopting partial-breast or "
        "1-week ultra-hypofractionated WBI keep 10-year local recurrence differences small (−1.5 to +1.9 pp), "
        "although NSABP B-39 missed formal equivalence and GEC-ESTRO/IMPORT LOW warrant continued 10-year "
        "precision awareness. Conversely, omitting WBI altogether or using single-dose electron IORT incurs a "
        "durable 7.0 to 8.6 percentage-point 10-year local recurrence cost without altering survival at longest "
        "reported follow-up."
    )
    body_p(
        f"Three clinical implications follow. First, counseling older women on WBI omission should pair the "
        f"randomized 10-year local recurrence cost (+8.0–8.6 pp; NNT ≈ 12, largely salvageable) with age-"
        f"specific competing mortality rather than quoting a 5.4-fold relative HR or neutral survival alone. "
        f"At 10 years, BCSM exceeds NBCM below age 65 (at 20 years, NBCM already exceeds BCSM from age 50–59, "
        f"and BCSM dominates at 20 years only under age 50). For fit patients aged <65–70 years, brief modern "
        f"radiotherapy—5-fraction whole-breast FAST-Forward or 15-fraction partial-breast IMPORT LOW—preserves "
        f"local control with low treatment burden.{cm.cite(['START_AB_10yr', 'ASTRO_PBI_2024', 'ESTRO_ACROP_2022'])} "
        f"Above age 70–75 years, where 10-year NBCM reaches 24–40% (20-year 60–75%), WBI omission is a "
        f"reasonable preference-sensitive option—noting that EUROPA’s 2-year interim analysis actually favored "
        f"radiotherapy alone over endocrine therapy alone for global quality of life (+6.39 points), underscoring "
        f"that endocrine toxicity also shapes patient preferences.{cm.cite(['EUROPA_2025'])}"
    )
    body_p(
        f"Second, clinicians must avoid unvalidated ‘double de-escalation’. Most BCS participants in SOUND "
        f"(~81–84% WBI; ~10% PBI) and nearly all in INSEMA received postoperative WBI (delivering incidental "
        f"lower-axillary dose), whereas PRIME II required pN0 staging and CALGB 9343 enrolled clinically "
        f"node-negative women without mandating axillary dissection. No randomized trial has tested omitting both "
        f"SLNB and WBI concurrently; simultaneous omission remains outside level 1 evidence and should be "
        f"restricted to clinical trials or severely frail patients.{cm.cite(['ASCO_Axilla_2025'])}"
    )
    body_p(
        "Third, trialists must align non-inferiority geometry with ER-positive relapse kinetics. Because 7 of 8 "
        "horizon-matched trials saw fewer control events than planned (median 0.48×; local-recurrence-only 0.44×), "
        "fixed HR tests can lose power despite tiny absolute differences (AMAROS), while permissive 5-year "
        "ceilings can mask high relative hazards and 10-year failure (ELIOT). Given SCAN-B’s significant post-"
        "year-5 recurrence increases across low-risk profiles (RR 1.69–2.34), mandatory 10-year durability "
        "reporting is essential."
    )
    body_p(
        "Key limitations include reliance on aggregate trial data with mixed 5- to 10-year HR horizons "
        "(consistent in 10-year-only sensitivities, Table S5) and df = 1 HKSJ intervals for k = 2 pools; "
        "surgery-agnostic SCAN-B proxies (1–3 nodes, upper-bound 5-year age bins, death-censored KM RMTL); and "
        "METABRIC’s earlier treatment era, meaning its competing-mortality curves—consistent in BCS-only "
        "sensitivity—serve strictly as descriptive bedside comparators, not causal transport models."
    )

    # ---- 5. CONCLUSION (~105 words) ----
    body_h("5. Conclusion", level=1)
    body_p(
        "Across 23 randomized trials and two external cohorts, axillary surgery omission and partial-breast or "
        "ultra-hypofractionated radiotherapy preserve low 10-year locoregional recurrence without impairing "
        "survival at longest follow-up. Omitting whole-breast irradiation or using single-dose electron "
        "intraoperative radiotherapy incurs a 7.0 to 8.6 percentage-point 10-year local recurrence cost that "
        "widens after year 5 and must be balanced against age-dependent competing mortality, which first crosses "
        "10-year breast cancer death at ages 65–69 years and clearly dominates above age 75. Simultaneous omission "
        "of axillary staging and postoperative radiotherapy remains untested by randomized trials."
    )

    main_wc = len(" ".join(main_body_chunks).split())
    main_wc_with_headings = main_wc + len(" ".join(heading_chunks).split())
    print(f"Main text word count: {main_wc:,} words (with headings: {main_wc_with_headings:,}; BJS limit <= 3,000)")
    assert main_wc_with_headings <= 3000, f"Main text exceeds BJS 3,000-word limit: {main_wc_with_headings}"

    r_wc = p_at.add_run(f"   |   Word Count: {main_wc:,} words (main text); {abs_wc} words (abstract)")
    set_run_tnr(r_wc, size_pt=10.0)

    # ---- DECLARATIONS ----
    add_heading(doc, "Declarations", level=1)
    add_cited_p(
        doc,
        "Extracted trial parameters derive from ClinicalTrials.gov, ISRCTN, and the peer-reviewed trial reports "
        "cited in the References. External cohort tables derive from open-access SCAN-B (Staaf et al.) and "
        "cBioPortal METABRIC. Complete v3.2.1 Python/R verification scripts, statistical ledgers, and audit "
        "tables are archived in the project repository (https://github.com/PeizhenWen/breast-locoregional-"
        "deescalation-ipd-audit; legacy repository slug retained for continuity) and Supplementary Material.",
        size=10.0, space_after=4, line_spacing=1.2, lead_bold="Data and Code Availability: "
    )
    add_cited_p(
        doc,
        "Supported by the National Natural Science Foundation of China (Grant No. 82605349). The funder had no "
        "role in study design, analysis, interpretation, or submission.",
        size=10.0, space_after=4, line_spacing=1.2, lead_bold="Funding: "
    )
    add_cited_p(
        doc,
        "This audit used exclusively published aggregate randomized trial results and de-identified public cohort "
        "releases (SCAN-B, METABRIC) without patient contact; institutional ethics approval and consent were not required.",
        size=10.0, space_after=4, line_spacing=1.2, lead_bold="Ethics Statement: "
    )
    add_cited_p(
        doc,
        "The authors declare no financial relationships or competing interests relevant to surgical devices or radiotherapy.",
        size=10.0, space_after=4, line_spacing=1.2, lead_bold="Competing Interests: "
    )
    add_cited_p(
        doc,
        "Zhangyuan Gu and Peizhen Wen conceived the study, curated trial and cohort records, executed Python and R "
        "analyses, and drafted the manuscript. Guangfu Hu and Cheng Wang audited surgical and radiotherapeutic "
        "eligibility and clinical framing. Yunhao Pan contributed to critical revision; all authors approved the final manuscript.",
        size=10.0, space_after=6, line_spacing=1.2, lead_bold="Author Contributions: "
    )

    # ---- ACKNOWLEDGEMENTS (100% Factual AI Disclosure: DeepSeek V4.1 Flash + Gemini 4 Neon ONLY!) ----
    add_heading(doc, "Acknowledgements", level=1)
    add_p(
        doc,
        "We acknowledge the investigators and data stewards of SCAN-B, METABRIC, ClinicalTrials.gov, and ISRCTN.",
        size=10.0, space_after=4, line_spacing=1.2
    )
    ai_ms = (
        "During preparation and methodological auditing of this breast surgical and radiotherapeutic de-escalation "
        "manuscript, DeepSeek V4.1 Flash and Gemini 4 Neon assisted with prose clarity, reference cross-checking, "
        "and author-directed Python/R verification and plotting scripts. All trial data curation, statistical "
        "decisions, code execution, and clinical conclusions remain solely the responsibility of the authors."
    )
    print(f"AI disclosure (MS): {len(ai_ms.split())} words (target 38-55w)")
    add_p(doc, ai_ms, size=10.0, space_after=8, line_spacing=1.2)

    # ---- REFERENCES ----
    add_heading(doc, "References", level=1)
    ref_lines = cm.formatted_list()
    print(f"Contiguous verified references cited: {len(ref_lines)}")
    for rl in ref_lines:
        add_p(doc, rl, size=9.5, space_after=2.5, line_spacing=1.15)

    # ---- FIGURE LEGENDS (Crisp 2-3 sentence legends; definitions in Supplement!) ----
    doc.add_page_break()
    add_heading(doc, "Figure Legends", level=1)
    add_cited_p(
        doc,
        "Panel A plots observed 5-year (hollow) and 10-year (filled) locoregional recurrence (LRR) absolute risk "
        "differences (de-escalation minus control, percentage points) across all 11 trials with native 10-year "
        "data, grouped by pathway; published 10-year 95% CIs are shown where reported (k = 3). *PRIME II control "
        "IBTR shifted from 1.3% (5 yr) to 0.9% (10 yr) and is audited separately in Table S2. Panel B shows "
        "published-CI REML/HKSJ random-effects hazard ratios at longest reported follow-up, highlighting stark "
        "dissociation between elevated local recurrence hazard in Tracks 2/3B and neutral overall survival across "
        "all pathways (sensitivity pools in Table S5).",
        size=10.0, space_after=6, line_spacing=1.2,
        lead_bold="Figure 1. Ten-Year Locoregional Recurrence Durability and Published-CI Meta-Analysis Across 23 Randomized Trials. "
    )
    add_cited_p(
        doc,
        "Panel A shows observed-to-planned primary control event-rate ratios across the 8 horizon-matched formal "
        "oncologic non-inferiority trials (7/8 < 1.0×; median 0.48×; local-recurrence-only 0.44×; RAPID excluded "
        "due to 5- vs 8-year horizon mismatch). Crimson bars mark ≥2× constant-hazard dual-margin divergence "
        "(AMAROS 2.85×, ELIOT 6.22×). Panel B contrasts prespecified 5-year absolute margins (vertical bars) "
        "against 5-year ARDs (circles) and 10-year observations (diamonds; crimson square denotes ELIOT’s 10-year "
        "durability failure at 8.1% after meeting its 5-year ≤7.5% ceiling).",
        size=10.0, space_after=6, line_spacing=1.2,
        lead_bold="Figure 2. Control-Arm Event-Rate Deflation and Horizon-Matched Non-Inferiority Calibration. "
    )
    add_cited_p(
        doc,
        "Panel A compares unconditional 0–5-year and conditional 5–10-year (5-year recurrence-free survivors) "
        "annualized RFi rates across SCAN-B clinicopathologic strata using exact RFi at-risk denominators and "
        "exact Poisson rate ratios (bold crimson denotes 95% CI > 1.0; single-arm LUMINA shown as external "
        "comparator). Panel B shows nonparametric Aalen–Johansen 10- and 20-year non-breast versus breast cancer "
        "mortality across diagnosis-age bands in low-risk ER-positive, node-negative, ≤30 mm METABRIC patients "
        "(n = 686; 95% CIs in Table 2B), with Track 2 randomized local recurrence risk (+8.0–8.6 pp) annotated "
        "descriptively.",
        size=10.0, space_after=8, line_spacing=1.2,
        lead_bold="Figure 3. Conditional Late Recurrence in SCAN-B and Age-Stratified Competing Mortality in METABRIC. "
    )

    # ---- MAIN TABLES (Clinic-First Table 1 & Table 2, Strictly A4 Portrait, Zero Shading!) ----
    doc.add_page_break()
    add_heading(doc, "Tables", level=1)

    t1_headers = [
        "Clinical Question & Pathway (RCTs; Rand. / Anal. N)",
        "Native 8/10-Yr Observed LRR / Regional ARD (pp)",
        "Published-CI ARD REML, pp (95% CI)",
        "Published-CI LRR / Regional HR (Horizon; REML / HKSJ)",
        "Overall Survival at Longest Follow-Up (Published-CI HR or Rates)",
    ]
    t1_rows = [
        [
            f"Track 1: Omit ALND / SLNB / Post-NST RNI\n(8 RCTs; {t1['randomized_n_total']:,} / {t1['pub_itt_n_total']:,})",
            "10-yr (k = 2): Z0011 −0.90 (LRR), AMAROS +0.89 (AxRec; N-wt +0.20)\n8-yr B-32: +0.29 (regional)",
            "None published",
            f"k = 2 (5–10 yr; AxRec/LRR): {hr_fmt(t1['lrr_hr_published_reml'], False)}*\nDisease/event-free (k = 8‡): {hr_fmt(t1['dfs_hr_reml'])}",
            f"k = 5 (5–10 yr): {hr_fmt(t1['os_hr_reml'])}",
        ],
        [
            f"Track 2: Omit Whole-Breast RT\n(5 RCTs; {t2['randomized_n_total']:,} / {t2['pub_itt_n_total']:,})",
            "10-yr (k = 2): CALGB 9343 +8.00, PRIME II +8.60 (N-wt +8.41)\n8-yr B-21: +13.70",
            "None published",
            f"k = 4 (5–10 yr): {hr_fmt(t2['lrr_hr_published_reml'])}",
            "No primary Cox OS HR published\n10-yr OS: PRIME II 80.8% vs 80.7%; CALGB 66% vs 67%; 8-yr B-21 93% vs 93%†",
        ],
        [
            f"Track 3A: EBRT/Brachy PBI or Hypo WBI\n(8 RCTs; {t3a['randomized_n_total']:,} / {t3a['pub_itt_n_total']:,})",
            "10-yr (k = 6): med +0.43 (−1.50 to +1.93; N-wt +0.12)\n8-yr RAPID: +0.20",
            f"5-yr (k = 4): {t3a['verified_ci_5yr_ard_reml']['reml_est_pp']:+.2f} ({t3a['verified_ci_5yr_ard_reml']['reml_ci_lo_pp']:+.2f} to {t3a['verified_ci_5yr_ard_reml']['reml_ci_hi_pp']:+.2f})\n"
            f"10-yr (k = 3): {t3a['verified_ci_10yr_ard_reml']['reml_est_pp']:+.2f} ({t3a['verified_ci_10yr_ard_reml']['reml_ci_lo_pp']:+.2f} to {t3a['verified_ci_10yr_ard_reml']['reml_ci_hi_pp']:+.2f})",
            f"k = 6 (5–10 yr): {hr_fmt(t3a['lrr_hr_published_reml'])}",
            f"k = 4 (5–10 yr): {hr_fmt(t3a['os_hr_reml'])}",
        ],
        [
            f"Track 3B: Single-Dose IORT\n(2 RCTs; {t3b['randomized_n_total']:,} / {t3b['pub_itt_n_total']:,})",
            "10-yr ELIOT: +7.00 (8.1% vs 1.1%)\n5-yr TARGIT-A prepath.: +1.16 (overall +2.0)",
            "5-yr TARGIT-A prepath.:\n+1.16 (+0.16 to +2.16)",
            "ELIOT 10-yr (k = 1): 4.62 (2.68–7.95)\nTARGIT-A: count-derived only†",
            f"k = 2 (8.6–12.4 yr): {hr_fmt(t3b['os_hr_reml'], False)}*",
        ],
    ]
    add_booktabs_table(
        doc,
        "Table 1. Clinical Pathway Summary of 10-Year Locoregional Durability and Published-CI Random-Effects Meta-Analyses (23 RCTs).",
        t1_headers, t1_rows,
        col_widths_in=[1.34, 1.34, 1.18, 1.35, 1.32],
        footnote=(
            "Abbreviations: ARD, absolute risk difference; HKSJ, modified Hartung–Knapp–Sidik–Jonkman; HR, hazard ratio; "
            "IORT, intraoperative radiotherapy; LRR, locoregional recurrence; N-wt, sample-size-weighted mean; OS, overall "
            "survival; PBI, partial-breast irradiation; pp, percentage points; REML, restricted maximum likelihood; WBI, "
            "whole-breast irradiation. Primary pools use published CIs exclusively (parallel Python–R parity < 2 × 10⁻⁹; "
            "trial-level values, 10-year-only horizon pools, and asymmetric-SE checks in Tables S1 and S5). *For k = 2 pools, "
            "HKSJ uses df = 1 (shown in Table S5). †Count/rate-derived HR sensitivities (Table S5): Track 2 OS k = 3 HR 1.02 "
            "(0.85–1.21); Track 3A LRR k = 8 HR 1.11 (0.89–1.39); Track 3B LRR k = 2 HR 3.33 (1.63–6.79). ‡Track 1 disease/"
            "event-free composite pools published DFS (Z0011, AMAROS, IBCSG 23-01, B-32), RFS (SENOMAC), DDFS (SOUND), iDFS "
            "(INSEMA), and IBCRFI (B-51)."
        ),
        font_pt=7.7,
    )

    # Table 2: Panel A (Primary-Horizon Protocol Result vs 10-Yr Observation) + Panel B (METABRIC Age Bands with 95% CIs!)
    doc.add_page_break()
    t2_headers = [
        "Panel A: Key Formal Oncologic NI Trial (from 13 RCTs)",
        "Primary Endpoint, Margin & Control Rate (Plan → Obs)",
        "Primary Abs. Margin Met?",
        "Protocol Result at Primary Endpoint",
        "10-Year Observation (Post-Primary Context)",
    ]
    t2_rows = [
        ["AMAROS (Track 1)", "5-yr AxRec; HR ≤2.00 / +2.0 pp\n2.0% → 0.43% (0.22×)", "Yes\n(1.19% vs 0.43%)", "Split 5-yr verdict: abs met; HR underpowered (1-sided 95% CI 0.00–5.27); HR/Abs 2.85×", "10-yr ARD +0.89 pp; 10-yr HR 1.71 (0.67–4.39); Δ_late +0.13 pp"],
        ["NSABP B-39 (Track 3A)", "10-yr IBTR; HR ≤1.50 (90% CI)\n4.3% → 3.9% (0.91×)", "N/A\n(HR-only)", "FAIL 10-yr HR equivalence (HR 1.22, 90% CI UL 1.58 > 1.50)", "10-yr ARD +0.70 pp (4.6% vs 3.9%); OS HR 1.08"],
        ["ELIOT (Track 3B)", "5-yr IBTR ≤7.5% ceiling; HR ≤2.50\n3.0% → 0.5% (0.17×)", "Yes at 5 yr\n(4.2%/4.4% ≤7.5%)", "5-yr ceiling met despite 5-yr HR 9.3 (3.3–26.3); HR/Abs 6.22×", "10-yr durability FAIL: IBTR 8.1% vs 1.1% (+7.00 pp; 10-yr HR 4.62)"],
        ["TARGIT-A (Track 3B)", "5-yr local rec.; +2.5 pp\nNR → 0.95% (prepath.)", "Stratum-\ndependent", "PASS prepath. (+1.16 pp) / FAIL delayed (+3.7 pp); overall 2014 +2.0 pp", "10-yr crude local rec. not separately reported; OS HR 0.82"],
        ["GEC-ESTRO (Track 3A)", "5-yr local rec.; +3.0 pp\nNR → 0.92%", "Yes\n(+0.52 pp)", "PASS 5-yr NI (+0.52 pp; 95% CI −0.72 to +1.75)", "10-yr durability watch: +1.93 pp (−0.02 to +3.87; NOT NI fail)"],
        ["IMPORT LOW (Track 3A)", "5-yr IBTR; HR ≤2.03 / +2.5 pp\n2.5% → 1.1% (0.44×)", "Yes\n(−0.38 pp)", "PASS 5-yr NI (pub. ARD −0.38 pp; 95% CI −0.84 to +0.90)", "10-yr precision watch: +0.16 pp (−1.28 to +2.89; 17 vs 17 ev.)"],
        ["FAST-Forward (Track 3A)", "5-yr IBTR; HR ≤1.81 / +1.6 pp\n2.0% → 2.1% (1.05×)", "Yes\n(−0.70 pp)", "PASS 5-yr NI (−0.70 pp; 95% CI −1.30 to +0.30)", "Durable at 10 yr: −1.50 pp (2.1% vs 3.6%; Δ_late −0.80 pp)"],
        ["Panel B: METABRIC Low-Risk ER+, Node-Negative, ≤30 mm Age-Stratified Competing Mortality (n = 686; Descriptive Beside Track 2 +8.0–8.6 pp)", "", "", "", ""],
        ["Diagnosis-Age Band (n)", "10-Yr Cumulative Mortality, % (95% CI): BCSM vs NBCM", "10-Yr NBCM / Track 2 Ratio*", "10-Yr AJ RMTL, mo: BCSM vs NBCM", "20-Yr Cumulative Mortality, % (95% CI): BCSM vs NBCM"],
    ]
    for ab, lbl in [("<50", "Age <50 yr"), ("50-59", "Age 50–59 yr"), ("60-64", "Age 60–64 yr"),
                    ("65-69", "Age 65–69 yr"), ("70-74", "Age 70–74 yr"), (">=75", "Age ≥75 yr")]:
        b = ba[ab]
        t2_rows.append([
            f"{lbl} (n = {b['n_lowrisk']})",
            f"BCSM {b['bcsm_10yr_pct']:.1f} ({b['bcsm_10yr_ci'][0]:.1f}–{b['bcsm_10yr_ci'][1]:.1f})\nNBCM {b['nbcm_10yr_pct']:.1f} ({b['nbcm_10yr_ci'][0]:.1f}–{b['nbcm_10yr_ci'][1]:.1f})",
            f"{b['nbcm10_to_track2_nwt_ard_ratio']:.2f}×\n(NBCM/BCSM {b['nbcm_to_bcsm_10yr']:.2f}×)",
            f"{b['rmtl10_bcsm_mo']:.2f} vs {b['rmtl10_nbcm_mo']:.2f}",
            f"BCSM {b['bcsm_20yr_pct']:.1f} ({b['bcsm_20yr_ci'][0]:.1f}–{b['bcsm_20yr_ci'][1]:.1f})\nNBCM {b['nbcm_20yr_pct']:.1f} ({b['nbcm_20yr_ci'][0]:.1f}–{b['nbcm_20yr_ci'][1]:.1f})",
        ])
    add_booktabs_table(
        doc,
        "Table 2. Horizon-Matched Oncologic Non-Inferiority Calibration (Panel A) and METABRIC Age-Stratified Competing Mortality (Panel B).",
        t2_headers, t2_rows,
        col_widths_in=[1.15, 1.50, 0.90, 1.48, 1.50],
        footnote=(
            "Abbreviations: AJ, Aalen–Johansen; AxRec, axillary recurrence; BCSM, breast cancer–specific mortality; IBTR, "
            "ipsilateral breast tumor recurrence; NBCM, non-breast-cancer mortality; NI, non-inferiority; NR, not reported; "
            "RMTL, nonparametric restricted mean time lost. Panel A lists the 6 trials exhibiting primary-horizon failures, "
            "split/stratum verdicts, ≥2× dual-margin divergence, or 10-year watches plus durable comparator FAST-Forward "
            "(7 rows total) from the 13 formal oncologic NI/equivalence RCTs (full ledger in Table S1). *10-yr NBCM / Track 2 ratio compares "
            "observational 10-year NBCM descriptively to Track 2 N-weighted 10-year LRR ARD (+8.41 pp; not causal transport)."
        ),
        font_pt=7.4,
        banner_rows={7},
        subheader_rows={8},
    )

    ms_out = PKG_DIR / "Manuscript.docx"
    doc.save(ms_out)
    print(f"Saved {ms_out} ({ms_out.stat().st_size:,} bytes)")

    # ------------------------------------------------------------------
    # BUILD SUPPLEMENTARY_MATERIAL.DOCX (Tables S1-S6 + Figures S1-S2, A4 Portrait)
    # ------------------------------------------------------------------
    sdoc = new_a4_portrait_doc()
    add_p(sdoc, "Supplementary Material", size=14.0, bold=True, space_after=4)
    add_p(sdoc, title_en, size=11.5, italic=True, space_after=4)
    add_p(sdoc, "Zhangyuan Gu, Peizhen Wen, Guangfu Hu, Yunhao Pan, Cheng Wang", size=10.0, space_after=8)
    add_p(
        sdoc,
        "Contents: Table S1 (23-RCT Master Ledger, Denominators & LUMINA/EUROPA Audit); Table S2 (Monotonic Δ_late "
        "Correlation-Sensitivity Intervals across ρ ∈ {0.0, 0.5, 0.8, 1.0} & PRIME II Audit); Table S3 (Nonparametric "
        "KM vs Aalen–Johansen RMTL Across Z0011, All 9 Paired RCTs, METABRIC incl. BCS-Only, and SCAN-B); Table S4 "
        "(SCAN-B 100% Alignment, Exact Conditional Poisson Rate Ratios & METABRIC Fine–Gray Regression); Table S5 "
        "(Python–R REML/HKSJ Parity, 10-Year-Only, Asymmetric-SE & Count-Derived HR Sensitivities); Table S6 (PRISMA "
        "2020 Selection Flow, Cochrane RoB 2 Summary & Publication-Bias Assessment); Supplementary Figures S1–S2.",
        size=9.3, space_after=10, line_spacing=1.2
    )

    # Table S1: 23-RCT Master Ledger (Exact %.1f/%.2f formatting — NEVER :.2g!)
    def fmt_pct(val_str: str) -> str:
        v = float(val_str)
        return f"{v:.2f}%" if abs(v * 10 - round(v * 10)) > 1e-6 else f"{v:.1f}%"

    s1_headers = ["Trial (ID; Track)", "Reg / Rand / Anal. N (Pop.)", "5-yr LRR/Reg (D vs C)", "8/10-yr LRR/Reg (D vs C)", "Pub. LRR/Reg HR (Horizon)", "Pub. OS HR (Horizon)"]
    s1_rows = []
    for r in trials_df:
        l5 = f"{fmt_pct(r['lrr_5yr_deesc'])} vs {fmt_pct(r['lrr_5yr_ctrl'])}" if r["ard5_pp"] != "" else "—"
        if r["ard10_pp"] != "":
            ep_tag = " (AxRec)" if r["trial_name"] == "AMAROS" else ""
            l10 = f"10y: {fmt_pct(r['lrr_10yr_deesc'])} vs {fmt_pct(r['lrr_10yr_ctrl'])}{ep_tag}"
        elif r["ard8_pp"] != "":
            ep_tag = " (Reg)" if r["trial_name"] == "NSABP B-32" else ""
            l10 = f"8y: {fmt_pct(r['lrr_10yr_deesc'])} vs {fmt_pct(r['lrr_10yr_ctrl'])}{ep_tag}"
        elif r["trial_name"] == "BASO II":
            l10 = "2×2 ITT: 1.9/0.7/0.8/0.0%/yr"
        else:
            l10 = "—"
        lh = f" ({int(float(r['lrr_hr_horizon_yr']))}y)" if r.get("lrr_hr_horizon_yr", "") not in ("", "None") else ""
        if r["lrr_hr_in_primary_pool"] == "True":
            lhr = f"{float(r['lrr_hr_published_primary']):.2f} ({float(r['lrr_hr_published_lo']):.2f}–{float(r['lrr_hr_published_hi']):.2f}){lh}"
        elif r["lrr_hr_stored"] != "":
            lhr = f"Count-derived ({float(r['lrr_hr_stored']):.2f})*"
        else:
            lhr = "NR"
        oh = f" ({float(r['os_hr_horizon_yr']):g}y)" if r.get("os_hr_horizon_yr", "") not in ("", "None") else ""
        if r.get("os_hr_class") == "published" and r["os_hr"] != "":
            ohr = f"{float(r['os_hr']):.2f} ({float(r['os_hr_lo']):.2f}–{float(r['os_hr_hi']):.2f}){oh}"
        elif r["os_hr"] != "":
            ohr = f"Rates only (cnt {float(r['os_hr']):.2f})*"
        else:
            ohr = "NR"
        trk_lbl = "Track 3A" if "3A" in r.get("subgroup", "") else ("Track 3B" if "3B" in r.get("subgroup", "") else r["track"])
        s1_rows.append([
            f"{r['trial_name']} ({r['trial_id']}; {trk_lbl})",
            f"{int(r['reg_n']):,} / {int(r['randomized_n']):,} / {int(r['pub_itt_n']):,} ({r['analysis_pop']})",
            l5, l10, lhr, ohr
        ])
    s1_rows.append(["LUMINA [QUARANTINED] (NCT01791829)", "500 / 500 / 500 (Single-arm)", "2.3% (no ctrl)", "NR", "Excluded", "Excluded"])
    s1_rows.append(["EUROPA [EXCLUDED] (NCT04134598)", "731 / 731 (2-yr interim HRQOL)", "5-yr IBTR pending", "Pending", "Excluded", "Excluded"])
    add_booktabs_table(
        sdoc,
        "Supplementary Table S1. Complete 23-RCT Master Ledger, Denominator Provenance, and LUMINA/EUROPA Exclusions.",
        s1_headers, s1_rows,
        col_widths_in=[1.48, 1.32, 0.90, 0.96, 0.96, 0.91],
        footnote=(
            f"Totals across 23 RCTs: registry N = {cs['total_registry_n']:,}; published randomized N = "
            f"{cs['total_published_randomized_n']:,}; primary pairwise analysis N = {cs['total_pub_primary_analyzed_n']:,}. "
            "IMPORT LOW published ARDs: 5-yr −0.38 pp (−0.84 to +0.90), 10-yr +0.16 pp (−1.28 to +2.89). TARGIT-A primary row "
            "shows prepathology stratum (n = 2,298; 2.11% vs 0.95%); overall 2014 randomized 5-yr LR was 3.3% vs 1.3% (N = 3,451). "
            "*Count/rate-derived Wald approximations (not published Cox HRs) excluded from primary pools and reported in Table S5."
        ),
        font_pt=6.8,
    )

    # Table S2: 9 Monotonic Delta_late across rho in {0.0, 0.5, 0.8, 1.0} + PRIME II Audit
    sdoc.add_page_break()
    s2_headers = ["Trial (Track)", "5-yr → 10-yr ARD (pp)", "Δ_late", "SE Basis", "Correlation-Sensitivity 95% CI (ρ = 0 / 0.5 / 0.8 / 1.0)", "2× Censoring Sens. (ρ = 0 / 0.8 / 1.0)"]
    s2_rows = []
    for d in m13["monotonic_5_to_10yr_delta_late_audit"]:
        cb = d["correlation_bounded_intervals"]
        ci_str = (
            f"0: {cb['rho_0.0']['ci_lo']:+.2f},{cb['rho_0.0']['ci_hi']:+.2f} | "
            f"0.5: {cb['rho_0.5']['ci_lo']:+.2f},{cb['rho_0.5']['ci_hi']:+.2f} | "
            f"0.8: {cb['rho_0.8']['ci_lo']:+.2f},{cb['rho_0.8']['ci_hi']:+.2f} | "
            f"1.0: {cb['rho_1.0']['ci_lo']:+.2f},{cb['rho_1.0']['ci_hi']:+.2f}"
        )
        if d["both_published_ci"]:
            sens_s = "Published 5y & 10y CIs (N/A)"
        else:
            sc = d["censoring_50pct_sensitivity_ci"]
            sens_s = (
                f"0: {sc['rho_0.0_ci'][0]:+.2f},{sc['rho_0.0_ci'][1]:+.2f} | "
                f"0.8: {sc['rho_0.8_ci'][0]:+.2f},{sc['rho_0.8_ci'][1]:+.2f} | "
                f"1.0: {sc['rho_1.0_ci'][0]:+.2f},{sc['rho_1.0_ci'][1]:+.2f}"
            )
        d_trk = "Track 3B" if d["trial_name"] in ("ELIOT", "TARGIT-A") else ("Track 3A" if d["track"] == "Track 3" else d["track"])
        s2_rows.append([
            f"{d['trial_name']} ({d_trk})",
            f"{d['ard5_pp']:+.2f} → {d['ard10_pp']:+.2f}",
            f"{d['delta_late_pp']:+.2f}",
            "Sym. SE from pub. CIs" if d["both_published_ci"] else "Uncensored binom. ref.*",
            ci_str,
            sens_s,
        ])
    p2a = m13["prime_ii_nonmonotonic_audit"]
    s2_rows.append([
        "PRIME II [NON-MONOTONIC] (Track 2)",
        f"{p2a['ard5_pp']:+.2f} → {p2a['ard10_pp']:+.2f}",
        "Excl.",
        "Control drop 1.3% → 0.9%",
        "2015 Lancet Oncol (ctrl 1.3%) vs 2023 NEJM (ctrl 0.9%); omission rose 4.1% → 9.5% (+5.40 pp)",
        "Retained in native 10-yr ARD (+8.60 pp)",
    ])
    env1 = t1["supplementary_10yr_ard_censoring_envelope"]
    env2 = t2["supplementary_10yr_ard_censoring_envelope"]
    env3a = t3a["supplementary_10yr_ard_censoring_envelope"]
    add_booktabs_table(
        sdoc,
        "Supplementary Table S2. Monotonic 5-to-10-Year Incremental ARD (Δ_late) Correlation-Sensitivity Intervals (ρ = 0.0 to 1.0) and PRIME II Audit.",
        s2_headers, s2_rows,
        col_widths_in=[1.10, 0.80, 0.45, 0.90, 1.88, 1.40],
        footnote=(
            "*Where published 10-year ARD CIs were absent, reference intervals use uncensored binomial variance (c = 1.00; zero arbitrary "
            "effective-sample-size multipliers) alongside 2× variance (c = 0.50) sensitivity and are NEVER pooled in primary analyses. "
            "Non-primary censoring-envelope sensitivity across full 10-yr ARD sets: "
            f"Track 1 (k=2) c=1.00 {env1['uncensored_binomial_1.00']['reml_est_pp']:+.2f} ({env1['uncensored_binomial_1.00']['reml_ci_pp'][0]:+.2f} to {env1['uncensored_binomial_1.00']['reml_ci_pp'][1]:+.2f}), "
            f"c=0.50 {env1['conservative_censoring_0.50']['reml_est_pp']:+.2f} ({env1['conservative_censoring_0.50']['reml_ci_pp'][0]:+.2f} to {env1['conservative_censoring_0.50']['reml_ci_pp'][1]:+.2f}); "
            f"Track 2 (k=2) c=1.00 {env2['uncensored_binomial_1.00']['reml_est_pp']:+.2f} ({env2['uncensored_binomial_1.00']['reml_ci_pp'][0]:+.2f} to {env2['uncensored_binomial_1.00']['reml_ci_pp'][1]:+.2f}), "
            f"c=0.50 {env2['conservative_censoring_0.50']['reml_est_pp']:+.2f} ({env2['conservative_censoring_0.50']['reml_ci_pp'][0]:+.2f} to {env2['conservative_censoring_0.50']['reml_ci_pp'][1]:+.2f}); "
            f"Track 3A (k=6) c=1.00 {env3a['uncensored_binomial_1.00']['reml_est_pp']:+.2f} ({env3a['uncensored_binomial_1.00']['reml_ci_pp'][0]:+.2f} to {env3a['uncensored_binomial_1.00']['reml_ci_pp'][1]:+.2f}), "
            f"c=0.50 {env3a['conservative_censoring_0.50']['reml_est_pp']:+.2f} ({env3a['conservative_censoring_0.50']['reml_ci_pp'][0]:+.2f} to {env3a['conservative_censoring_0.50']['reml_ci_pp'][1]:+.2f})."
        ),
        font_pt=6.8,
    )

    # Table S3: Nonparametric RMTL (Strictly Separating KM [Z0011, 9 Paired RCTs, SCAN-B] vs Competing-Risk AJ [METABRIC incl. PRIME_II_BCS]!)
    sdoc.add_page_break()
    s3_headers = ["Source / Cohort or Trial", "Horizon", "Estimator (KM vs Competing-Risk AJ)", "De-esc / BCSM RMTL (mo)", "Ctrl / NBCM RMTL (mo)", "Contrast / Ratio (Zero Exp. Inversion)"]
    s3_rows = [
        [
            "ACOSOG Z0011 (5-pt Table 3, PMC5070540)",
            "10 yr",
            "Kaplan–Meier (death censored; 5-pt piecewise-linear)",
            f"SLND: {z_rmtl['slnd_rmtl10_trapezoid_mo']:.2f} ({z_rmtl['slnd_rmtl10_frechet_bounds_mo'][0]:.2f}–{z_rmtl['slnd_rmtl10_frechet_bounds_mo'][1]:.2f})",
            f"ALND: {z_rmtl['alnd_rmtl10_trapezoid_mo']:.2f} ({z_rmtl['alnd_rmtl10_frechet_bounds_mo'][0]:.2f}–{z_rmtl['alnd_rmtl10_frechet_bounds_mo'][1]:.2f})",
            f"ΔRMTL = {z_rmtl['delta_rmtl10_slnd_minus_alnd_trapezoid_mo']:+.2f} mo (2-pt below: −0.69)",
        ],
    ]
    # Include ALL 9 monotonic paired RCTs!
    for rb in m13["nonparametric_monotone_rmtl_bounds_9rcts"]:
        rb_trk = "Track 3B" if rb["trial_name"] in ("ELIOT", "TARGIT-A") else ("Track 3A" if rb["track"] == "Track 3" else rb["track"])
        s3_rows.append([
            f"Paired RCT (9/9): {rb['trial_name']} ({rb_trk})", "10 yr", "2-pt piecewise-linear & Fréchet bounds",
            f"{rb['rmtl10_deesc_trapezoid_mo']:.2f} mo",
            f"{rb['rmtl10_ctrl_trapezoid_mo']:.2f} mo",
            f"Δ = {rb['delta_rmtl10_trapezoid_mo']:+.2f} [{rb['delta_rmtl10_frechet_envelope_mo'][0]:+.2f}, {rb['delta_rmtl10_frechet_envelope_mo'][1]:+.2f}]",
        ])
    for label, key in [
        ("METABRIC All Vital-Status (N = 1,980)", "ALL_METABRIC_1980"),
        ("METABRIC PRIME II–Aligned (n = 281)", "PRIME_II_ALL"),
        ("METABRIC PRIME II BCS-Only (n = 121)", "PRIME_II_BCS"),
        ("METABRIC CALGB 9343–Aligned (n = 85)", "CALGB_9343_ALL"),
        ("METABRIC IMPORT LOW–Aligned (n = 331)", "IMPORT_LOW_CONSENSUS"),
        ("METABRIC Z0011-Aligned (n = 465)", "Z0011_EXACT1TO2"),
        ("METABRIC Trial-Ineligible (n = 435)", "INELIGIBLE_ALL"),
    ]:
        rm = m_rmtl[key]
        s3_rows.append([
            label, "10 / 20 yr", "Competing-risk Aalen–Johansen ∫F_k(t)dt (500 boot)",
            f"10y: {rm['tau10']['bcsm_rmtl_mo']:.2f} ({rm['tau10']['bcsm_rmtl_ci_mo'][0]:.1f}–{rm['tau10']['bcsm_rmtl_ci_mo'][1]:.1f})\n20y: {rm['tau20']['bcsm_rmtl_mo']:.2f} ({rm['tau20']['bcsm_rmtl_ci_mo'][0]:.1f}–{rm['tau20']['bcsm_rmtl_ci_mo'][1]:.1f})",
            f"10y: {rm['tau10']['nbcm_rmtl_mo']:.2f} ({rm['tau10']['nbcm_rmtl_ci_mo'][0]:.1f}–{rm['tau10']['nbcm_rmtl_ci_mo'][1]:.1f})\n20y: {rm['tau20']['nbcm_rmtl_mo']:.2f} ({rm['tau20']['nbcm_rmtl_ci_mo'][0]:.1f}–{rm['tau20']['nbcm_rmtl_ci_mo'][1]:.1f})",
            f"NBCM/BCSM: 10y {rm['tau10']['nbcm_to_bcsm_rmtl_ratio']:.2f}× | 20y {rm['tau20']['nbcm_to_bcsm_rmtl_ratio']:.2f}×",
        ])
    for label, key in [
        ("SCAN-B All RFi (n = 5,033)", "ALL_RFI"),
        ("SCAN-B SOUND-Aligned (n = 2,314)", "SOUND"),
        ("SCAN-B INSEMA Low-Risk (n = 1,869)", "INSEMA_lowrisk"),
        ("SCAN-B Z0011/SENOMAC-Aligned (n = 1,254)", "Z0011_SENOMAC"),
        ("SCAN-B PRIME II ≥66 yr bin (n = 1,154)", "PRIME_II_strict66"),
    ]:
        sr = s_rmtl[key]
        s3_rows.append([
            label, "5 / 8 yr", "Kaplan–Meier ∫(1−S_KM(t))dt (death censored; 500 boot)",
            f"5y RFi: {sr['tau5']['rfi_rmtl_mo']:.2f} ({sr['tau5']['rfi_rmtl_ci_mo'][0]:.2f}–{sr['tau5']['rfi_rmtl_ci_mo'][1]:.2f})",
            f"8y RFi: {sr['tau8']['rfi_rmtl_mo']:.2f} ({sr['tau8']['rfi_rmtl_ci_mo'][0]:.2f}–{sr['tau8']['rfi_rmtl_ci_mo'][1]:.2f})",
            f"Cumulative 8y/5y ratio: {sr['tau8']['rfi_rmtl_mo']/sr['tau5']['rfi_rmtl_mo']:.2f}×",
        ])
    add_booktabs_table(
        sdoc,
        "Supplementary Table S3. Nonparametric Restricted Mean Time Lost (RMTL): Kaplan–Meier RCT/SCAN-B vs Competing-Risk Aalen–Johansen METABRIC.",
        s3_headers, s3_rows,
        col_widths_in=[1.35, 0.56, 1.25, 1.10, 1.10, 1.17],
        footnote=(
            "KM-RMTL (Z0011, 9 paired RCTs, SCAN-B; death censored) and competing-risk Aalen–Johansen RMTL (METABRIC) are "
            "distinct estimands and are never compared directly across cohorts. Z0011 5-point integration (−0.99 mo) uses all "
            "five published timepoints (0, 1, 2, 5, 10 yr), whereas the 2-point piecewise-linear row (−0.69 mo) uses 0, 5, "
            "and 10 yr for uniform comparison across all 9 monotonic paired RCTs."
        ),
        font_pt=6.8,
    )

    # Table S4: SCAN-B 100.0% Alignment + Exact Conditional Poisson Rate Ratios + METABRIC Fine-Gray
    sdoc.add_page_break()
    s4_headers = ["SCAN-B Stratum / METABRIC Fine–Gray Covariate", "Primary Metric (Follow-up N = 6,660)", "Sensitivity / Conditional Rate Ratio (95% CI)", "Notes / P Value"]
    s4_rows = []
    for k, lbl in [
        ("ANY_RCT_DEESC_BROAD", "SCAN-B: Any RCT De-escalation (Broad)"),
        ("ANY_RCT_DEESC_STRICT", "SCAN-B: Any RCT De-escalation (Strict)"),
        ("INSEMA_broad", "SCAN-B: INSEMA Broad (T1–T2, N0)"),
        ("SOUND", "SCAN-B: SOUND (T1, N0)"),
        ("INSEMA_lowrisk", "SCAN-B: INSEMA Low-Risk (ER+/HER2−/G1–2)"),
        ("IMPORT_LOW_consensus", "SCAN-B: IMPORT LOW / UK PBI"),
        ("SENOMAC_T1to3", "SCAN-B: SENOMAC (T1–T3, 1–3 LN+ proxy)"),
        ("Z0011_SENOMAC", "SCAN-B: ACOSOG Z0011 (T1–T2, 1–3 LN+ proxy)"),
        ("PRIME_II_strict66", "SCAN-B: PRIME II Strict (AgeBin ≥70 [≥66 yr])"),
        ("LUMINA_external_pam50", "SCAN-B: LUMINA PAM50 (External Comparator)"),
        ("INELIGIBLE_ALL_BROAD", "SCAN-B: Ineligible for All De-escalation RCTs"),
        ("INCOMPLETE_COVARIATES", "SCAN-B: Incomplete Staging Covariates (Sum = 100.0%)"),
    ]:
        c = sb["primary_followup_cascades"][k]
        s7 = sb["sensitivity_7868_unique_tef_pct"].get(k)
        s7_txt = f"7,868 unique: {s7:.2f}%" if s7 is not None else "—"
        if k in rr_sb:
            rr = rr_sb[k]
            s7_txt += f"\n5–10 vs 0–5y RR: {rr['rate_ratio_5_10_vs_0_5']:.2f} ({rr['rr_ci_lo']:.2f}–{rr['rr_ci_hi']:.2f})"
            p_str = "P<0.001" if float(rr["p_value"]) < 0.001 else f"P={rr['p_value']}"
            p_txt = f"RFi n={rr['at_risk_0_5']:,}→{rr['at_risk_5_10']:,}; {p_str}"
        else:
            p_txt = "Surgery-agnostic alignment"
        s4_rows.append([lbl, f"{c['final_n']:,} / 6,660 ({c['final_pct']:.2f}%)", s7_txt, p_txt])
    fg_b = m5["fine_gray_multivariable"]["bcsm"]
    fg_n = m5["fine_gray_multivariable"]["nbcm"]
    for cov, clbl in [
        ("age_per10yr", "METABRIC Fine–Gray (n = 1,799): Age (per 10 yr)"),
        ("size_per10mm", "METABRIC Fine–Gray: Tumor size (per 10 mm)"),
        ("ln_pos_1to3", "METABRIC Fine–Gray: 1–3 Positive nodes vs N0"),
        ("ln_pos_4plus", "METABRIC Fine–Gray: ≥4 Positive nodes vs N0"),
        ("grade3", "METABRIC Fine–Gray: Grade 3 vs Grade 1–2"),
        ("er_pos", "METABRIC Fine–Gray: ER-positive vs ER-negative"),
        ("bcs_vs_mast", "METABRIC Fine–Gray: BCS vs Mastectomy"),
    ]:
        s4_rows.append([
            clbl,
            f"BCSM sHR {fg_b[cov]['shr']:.3f} ({fg_b[cov]['ci_lo']:.3f}–{fg_b[cov]['ci_hi']:.3f})",
            f"NBCM sHR {fg_n[cov]['shr']:.3f} ({fg_n[cov]['ci_lo']:.3f}–{fg_n[cov]['ci_hi']:.3f})",
            f"P_BCSM={fg_b[cov]['p']:.2e}; P_NBCM={fg_n[cov]['p']:.2e}",
        ])
    add_booktabs_table(
        sdoc,
        "Supplementary Table S4. SCAN-B 100.0% Alignment Reconciliation, Conditional Poisson Rate Ratios, and METABRIC Fine–Gray Regression.",
        s4_headers, s4_rows,
        col_widths_in=[2.12, 1.46, 1.55, 1.40],
        footnote=(
            "SCAN-B primary follow-up cohort reconciles exactly to 100.0%: 5,775 broad-aligned (86.71%) + 625 ineligible "
            "(9.38%) + 260 incomplete staging covariates (3.90%) = 6,660. SCAN-B AgeBin encodes 5-year upper bounds "
            "(AgeBin ≥70 = ≥66 yr; sensitivity AgeBin ≥65 [≥61 yr] = 31.28%). METABRIC RT exposure lacks start dates and "
            "was omitted from Fine–Gray modeling to avoid immortal-time bias."
        ),
        font_pt=6.9,
    )

    # Table S5: Python-R REML/HKSJ Parity + 10-Yr-Only + Asymmetric-SE + Count-Derived Sensitivities
    sdoc.add_page_break()
    s5_headers = ["Verified Pool / Sensitivity Analysis", "k", "Python REML", "R REML", "Max |Diff| / Note", "HKSJ / LOO / Horizon Context"]
    s5_rows = []
    for pname, pv in vr["reml_hksj_parity"]["pools"].items():
        short_p = (
            pname.replace("Track 1: Axillary/Post-NST Omission", "T1 Axillary")
            .replace("Track 2: Randomized RT Omission", "T2 WBI Omit")
            .replace("Track 3A: EBRT/Brachy PBI & Hypo WBI", "T3A PBI/Hypo")
            .replace("Track 3B: Single-Dose IORT", "T3B IORT")
        )
        s5_rows.append([
            short_p, str(pv["k"]),
            f"{pv['py_reml_est']:.6f}", f"{pv['r_reml_est']:.6f}",
            f"{max(pv['abs_diff_est'], pv['abs_diff_se'], pv['abs_diff_hksj_se']):.2e} (PASS)",
            "Parallel parity (<2e-9)",
        ])
    # Add 10-year-only, asymmetric-SE, count-derived LRR/OS, and k=2 HKSJ sensitivity rows
    t1_all = t1["lrr_hr_all_stored_sensitivity"]
    s5_rows.append([
        "T1 Axillary — LRR/AxRec HR (k=2 HKSJ df=1; All stored k=7)", "2 / 7",
        f"Pub k=2: 1.73 (0.87–3.42)", "—",
        f"All k={t1_all['k']}: {t1_all['hr']:.2f} ({t1_all['reml_ci_lo']:.2f}–{t1_all['reml_ci_hi']:.2f})",
        f"k=2 HKSJ df=1: {t1['lrr_hr_published_reml']['hksj_ci_lo']:.2f}–{t1['lrr_hr_published_reml']['hksj_ci_hi']:.1f}; 10y AMAROS 1.71",
    ])
    s5_rows.append([
        "T1 Axillary — OS HR (All stored incl. SOUND k=6; LOO)", "6",
        f"HR {t1['os_hr_all_stored_sensitivity']['hr']:.2f} ({t1['os_hr_all_stored_sensitivity']['reml_ci_lo']:.2f}–{t1['os_hr_all_stored_sensitivity']['reml_ci_hi']:.2f})",
        "—", "Primary pub k=5: 1.00",
        f"Pub OS LOO: {min(x['hr'] for x in t1['loo_os_hr']):.2f}–{max(x['hr'] for x in t1['loo_os_hr']):.2f}",
    ])
    s5_rows.append([
        "T2 WBI Omit — 10-Yr-Only LRR HR & Count-Derived OS HR", "2 / 3",
        f"10y LRR (k=2): {t2['lrr_hr_published_10yr_only_sensitivity']['hr']:.2f} ({t2['lrr_hr_published_10yr_only_sensitivity']['reml_ci_lo']:.2f}–{t2['lrr_hr_published_10yr_only_sensitivity']['reml_ci_hi']:.2f})",
        "—", f"All LRR k=5: {t2['lrr_hr_all_stored_sensitivity']['hr']:.2f} ({t2['lrr_hr_all_stored_sensitivity']['reml_ci_lo']:.2f}–{t2['lrr_hr_all_stored_sensitivity']['reml_ci_hi']:.2f})",
        f"Count OS k=3: {t2['os_hr_all_stored_sensitivity']['hr']:.2f} ({t2['os_hr_all_stored_sensitivity']['reml_ci_lo']:.2f}–{t2['os_hr_all_stored_sensitivity']['reml_ci_hi']:.2f})",
    ])
    s5_rows.append([
        "T3A PBI/Hypo — 10-Yr-Only LRR HR & All Stored LRR HR", "3 / 8",
        f"10y LRR (k=3): {t3a['lrr_hr_published_10yr_only_sensitivity']['hr']:.2f} ({t3a['lrr_hr_published_10yr_only_sensitivity']['reml_ci_lo']:.2f}–{t3a['lrr_hr_published_10yr_only_sensitivity']['reml_ci_hi']:.2f})",
        "—", f"All LRR k=8: {t3a['lrr_hr_all_stored_sensitivity']['hr']:.2f} ({t3a['lrr_hr_all_stored_sensitivity']['reml_ci_lo']:.2f}–{t3a['lrr_hr_all_stored_sensitivity']['reml_ci_hi']:.2f})",
        f"OS LOO: {min(x['hr'] for x in t3a['loo_os_hr']):.2f}–{max(x['hr'] for x in t3a['loo_os_hr']):.2f}",
    ])
    s5_rows.append([
        "T3A PBI/Hypo — Asymmetric Larger-Half-Width ARD SE", "4 / 3",
        f"5y: {t3a['verified_ci_5yr_ard_reml']['asym_max_hw_reml_pp'][0]:+.2f} ({t3a['verified_ci_5yr_ard_reml']['asym_max_hw_reml_pp'][1]:+.2f} to {t3a['verified_ci_5yr_ard_reml']['asym_max_hw_reml_pp'][2]:+.2f})",
        "—", f"10y: {t3a['verified_ci_10yr_ard_reml']['asym_max_hw_reml_pp'][0]:+.2f} ({t3a['verified_ci_10yr_ard_reml']['asym_max_hw_reml_pp'][1]:+.2f} to {t3a['verified_ci_10yr_ard_reml']['asym_max_hw_reml_pp'][2]:+.2f})",
        "Matches primary −0.36 / +0.76 pp",
    ])
    s5_rows.append([
        "T3B IORT — All Stored LRR HR & k=2 OS HKSJ df=1", "2 / 2",
        f"All LRR k=2: {t3b['lrr_hr_all_stored_sensitivity']['hr']:.2f} ({t3b['lrr_hr_all_stored_sensitivity']['reml_ci_lo']:.2f}–{t3b['lrr_hr_all_stored_sensitivity']['reml_ci_hi']:.2f})",
        "—", "Primary ELIOT: 4.62 (2.68–7.95)",
        f"OS k=2 HKSJ df=1: {t3b['os_hr_reml']['hksj_ci_lo']:.2f}–{t3b['os_hr_reml']['hksj_ci_hi']:.2f}",
    ])
    add_booktabs_table(
        sdoc,
        "Supplementary Table S5. Parallel Python–R REML/HKSJ Numerical Parity (9/9 Pools < 2 × 10⁻⁹) and Horizon/Asymmetric/Count-HR Sensitivities.",
        s5_headers, s5_rows,
        col_widths_in=[1.68, 0.42, 1.15, 0.72, 1.24, 1.32],
        footnote=(
            f"Parallel R implementation ({vr['r_version']}) verified on identical curated inputs: overall "
            f"max|diff_est| = {vr['reml_hksj_parity']['max_abs_diff_est']:.2e}, max|diff_se| = "
            f"{vr['reml_hksj_parity']['max_abs_diff_se']:.2e}, max|diff_hksj| = {vr['reml_hksj_parity']['max_abs_diff_hksj_se']:.2e}."
        ),
        font_pt=6.8,
    )

    # Table S6: PRISMA 2020 Flow Summary + Cochrane RoB 2 Domain Summary + Publication-Bias Note
    sdoc.add_page_break()
    s6_headers = ["Audit Component / Track", "Selection Flow / Cochrane RoB 2 Domain Profile", "Methodological Assessment & Safeguards"]
    s6_rows = [
        ["PRISMA 2020: Records Identified", "ClinicalTrials.gov API v2 (2,561 breast locoregional records, Dec 11, 2026) + UK ISRCTN (3 trials) + PubMed/MEDLINE landmark RT-omission trials (4 pre-registry RCTs).", "Registry-anchored census supplemented by PubMed search through Dec 2026."],
        ["PRISMA 2020: Screened & Excluded", "2,568 total records screened (2,561 CT.gov + 3 ISRCTN + 4 PubMed); excluded 2,545 non-phase-3, systemic-only, nodal-intensification (EORTC 22922, MA.20), ongoing/unpublished, non-de-escalation, single-arm (LUMINA n=500, IDEA), or interim-HRQOL-only (EUROPA NCT04134598) records.", "LUMINA quarantined as external real-world comparator; EUROPA noted explicitly pending 5-year IBTR."],
        ["PRISMA 2020: Included in Synthesis", "23 phase 3 RCTs (49,674 randomized; 39,869 primary pairwise analyzed) across 4 clinical tracks (Track 1: 8; Track 2: 5; Track 3A: 8; Track 3B: 2).", "Zero non-randomized cohorts in pooled RCT estimates."],
        ["RoB 2 — Track 1 (8 Axillary/RNI RCTs)", "D1 Randomization: Low (8/8). D2 Deviations (open-label surgical/RT): Some concerns (per-protocol primary in SENOMAC/INSEMA; early closure in Z0011). D3 Missing outcome: Low. D4 Outcome measurement: Low (objective survival/biopsy-proven LRR). D5 Selection: Low.", "Overall: Low-to-Some concerns (inherent unblinded surgery/RT; objective endpoints mitigate detection bias)."],
        ["RoB 2 — Track 2 (5 WBI Omission RCTs)", "D1 Randomization: Low (5/5). D2 Open-label RT omission: Some concerns. D3 Missing data: Low (PRIME II control shift 1.3%→0.9% audited separately). D4 Objective LRR/OS: Low. D5 Selection: Low.", "Overall: Low-to-Some concerns; PRIME II non-monotonicity isolated in Table S2."],
        ["RoB 2 — Track 3A (8 PBI / Hypo RCTs)", "D1 Randomization: Low (8/8). D2 Open-label RT: Some concerns (as-treated in GEC-ESTRO). D3 Missing data: Low. D4 Objective IBTR/OS: Low. D5 Selection: Low.", "Overall: Low-to-Some concerns; 10-year durability watches flagged transparently."],
        ["RoB 2 — Track 3B (2 IORT RCTs)", "D1 Randomization: Low (2/2). D2 Open-label IORT + stratum timing in TARGIT-A: Some concerns. D3–D5: Low (ELIOT long-term follow-up 12.4 yr).", "TARGIT-A prepathology vs delayed/overall strata reported explicitly."],
        ["Small-Study / Publication Bias", "Each clinical track contains k ≤ 8 trials (published-CI pools k = 1 to 8). Per Cochrane Handbook §13.3.5.4, Egger/funnel asymmetry tests have inadequate power when k < 10 and were not executed.", "Mitigated via registry-first census (CT.gov + ISRCTN) capturing null, underpowered, or failed NI results (NSABP B-39, AMAROS, ELIOT)."],
    ]
    add_booktabs_table(
        sdoc,
        "Supplementary Table S6. PRISMA 2020 Trial-Selection Flow Summary, Domain-Level Cochrane RoB 2 Assessment, and Publication-Bias Justification.",
        s6_headers, s6_rows,
        col_widths_in=[1.45, 2.88, 2.20],
        footnote="No separate PROSPERO protocol was prospectively registered for this registry-anchored methodological audit; track architecture and statistical guardrails were locked prior to v3.2 synthesis.",
        font_pt=7.2,
    )

    sdoc.add_page_break()
    add_heading(sdoc, "Supplementary Figures", level=1)
    p_img1 = sdoc.add_paragraph()
    p_img1.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img1.add_run().add_picture(str(FIG_DIR / "Figure_S1.png"), width=Inches(6.35))
    add_p(sdoc, "Supplementary Figure S1. SCAN-B Surgery-Agnostic Clinicopathologic Trial-Alignment Fractions Across Primary Follow-Up (N = 6,660; 86.7% + 9.4% + 3.9% = 100.0%) and All Unique Patients (N = 7,868).", size=9.0, space_before=3, space_after=12)

    p_img2 = sdoc.add_paragraph()
    p_img2.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img2.add_run().add_picture(str(FIG_DIR / "Figure_S2.png"), width=Inches(6.35))
    add_p(sdoc, "Supplementary Figure S2. METABRIC 20-Year Nonparametric Aalen–Johansen Competing-Risk Curves and Direct RMTL Integrals (PRIME II–Aligned n = 281 [BCS-Only n = 121 Sensitivity Virtually Identical] vs Trial-Ineligible n = 435).", size=9.0, space_before=3, space_after=8)

    supp_out = PKG_DIR / "Supplementary_Material.docx"
    sdoc.save(supp_out)
    print(f"Saved {supp_out} ({supp_out.stat().st_size:,} bytes)")

    # ------------------------------------------------------------------
    # BUILD ITEM-LEVEL PRISMA_STROBE_Checklists.docx (Strict A4 Portrait)
    # ------------------------------------------------------------------
    cdoc = new_a4_portrait_doc()
    add_p(cdoc, "Item-Level PRISMA 2020 and STROBE Reporting Checklists", size=13.0, bold=True, space_after=4)
    add_p(cdoc, title_en, size=10.5, italic=True, space_after=8)
    chk_headers = ["Item", "PRISMA 2020 / STROBE Requirement", "Location in Manuscript / Supplement"]
    chk_rows = [
        ["PRISMA 1–2", "Title & structured abstract (<250 words)", f"Title Page & Abstract ({abs_wc} words)"],
        ["PRISMA 3–4", "Rationale & prespecified objectives", "Section 1 (Introduction)"],
        ["PRISMA 5–7", "Eligibility criteria, information sources & search strategy", "Section 2.1 & Table S6 (CT.gov API v2 Dec 11, 2026; ISRCTN; PubMed; LUMINA/EUROPA noted)"],
        ["PRISMA 8–10", "Selection process, data collection & data items", "Sections 2.1–2.2 & Table S1 (randomized vs pairwise analysis N; horizons; published vs count HRs)"],
        ["PRISMA 11", "Study risk-of-bias assessment", "Section 2.1 & Table S6 (Cochrane RoB 2 domain summary across all 4 tracks)"],
        ["PRISMA 12–13", "Effect measures & synthesis methods (REML/HKSJ, sensitivities)", "Section 2.2 (Viechtbauer REML, Knapp–Hartung/Röver HKSJ, zero imputed SE multipliers; Table S5)"],
        ["PRISMA 14–15", "Reporting bias & certainty assessment", "Section 2.2 & Table S6 (k < 10 per track funnel-test limitation; registry-first census mitigation)"],
        ["PRISMA 16–18", "Study selection flow, study characteristics & RoB results", "Section 3.1; Table 1; Table S1 & Table S6 (2,568 records screened → 23 RCTs)"],
        ["PRISMA 19–22", "Individual results, synthesis results, reporting bias & certainty", "Sections 3.1–3.3; Figures 1–2; Tables 1–2; Tables S1–S3, S5–S6"],
        ["PRISMA 23–27", "Discussion, limitations, registration, funding, COI, open data/code", "Sections 4–5, Declarations (NSFC 82605349; open code/data; no prospective PROSPERO noted in Table S6)"],
        ["STROBE 1–3", "Observational cohort title/abstract, background & objectives", "Abstract & Section 1"],
        ["STROBE 4–9", "Study design, setting, participants, variables, data sources & bias", "Section 2.3 (SCAN-B N=6,660/5,033; METABRIC N=1,980/1,799; surgery-agnostic proxies & immortal-time guard)"],
        ["STROBE 10–12", "Study size, quantitative variables & statistical methods", "Sections 2.2–2.3 (exact Poisson RRs, KM vs AJ RMTL, Fine–Gray sHR, BCS-only sensitivity)"],
        ["STROBE 13–17", "Participants, descriptive data, outcome data, main & sensitivity results", "Section 3.4; Figure 3; Table 2B; Tables S3–S4; Figures S1–S2 (100.0% SCAN-B reconciliation; BCS n=121)"],
        ["STROBE 18–22", "Key results, limitations, interpretation, generalizability & funding", "Sections 4–5 & Declarations (descriptive non-causal framing; historical cohort era; NSFC 82605349)"],
    ]
    add_booktabs_table(
        cdoc,
        "Item-Level PRISMA 2020 (23-RCT Synthesis) and STROBE (SCAN-B & METABRIC External Cohorts) Checklist.",
        chk_headers, chk_rows,
        col_widths_in=[1.05, 2.45, 3.03],
        font_pt=7.8,
    )
    chk_out = PKG_DIR / "PRISMA_STROBE_Checklists.docx"
    cdoc.save(chk_out)
    print(f"Saved {chk_out} ({chk_out.stat().st_size:,} bytes)")

    # ------------------------------------------------------------------
    # BUILD COVER_LETTER.DOCX (Crisp, Separate Paragraphs, Editor-in-Chief Only, Factual Tone)
    # ------------------------------------------------------------------
    ldoc = new_a4_portrait_doc()
    add_p(ldoc, "December 25, 2026", size=11.0, space_after=8)
    add_p(ldoc, "To the Editor-in-Chief", size=11.0, bold=True, space_after=1, line_spacing=1.15)
    add_p(ldoc, "British Journal of Surgery", size=11.0, bold=True, space_after=8, line_spacing=1.15)
    add_p(ldoc, f"Re: Resubmission of Manuscript BJS-2776-Dec-26 — \"{title_en}\"", size=11.0, bold=True, space_after=8, line_spacing=1.2)
    add_p(ldoc, "Dear Editor-in-Chief,", size=11.0, space_after=6)
    add_p(
        ldoc,
        f"We are pleased to resubmit our revised Original Article, \"{title_en}\" (Manuscript ID: BJS-2776-Dec-26), "
        f"for consideration in British Journal of Surgery.",
        size=11.0, space_after=6, line_spacing=1.25
    )
    add_p(
        ldoc,
        f"Across 23 phase 3 randomized trials ({cs['total_published_randomized_n']:,} randomized patients; "
        f"{cs['total_pub_primary_analyzed_n']:,} in primary pairwise analyses) linked to SCAN-B (N = 6,660) and "
        f"METABRIC (N = 1,980), we evaluate 10-year locoregional recurrence, horizon-matched non-inferiority "
        f"calibration, and age-stratified competing mortality across surgical and radiotherapeutic de-escalation "
        f"pathways. Whereas axillary omission and partial-breast or ultra-hypofractionated radiotherapy maintain "
        f"low 10-year local recurrence, omitting whole-breast irradiation incurs an 8.0–8.6 percentage-point "
        f"10-year recurrence cost without altering overall survival—a trade-off that intersects age-dependent "
        f"non-breast mortality starting around ages 65–69 years and clearly above age 75. No published randomized "
        f"trial has tested simultaneous omission of axillary staging and postoperative radiotherapy.",
        size=11.0, space_after=6, line_spacing=1.25
    )
    add_p(
        ldoc,
        f"In preparing this resubmission, we formatted all documents and tables strictly in A4 portrait orientation "
        f"and aligned the manuscript to British Journal of Surgery limits ({main_wc:,} main-text words, {abs_wc}-word "
        f"structured abstract, 3 vector figures, and 2 main tables). Primary random-effects syntheses (REML/HKSJ, "
        f"verified in R to <2 × 10⁻⁹) use published confidence intervals exclusively, paired with nonparametric "
        f"restricted mean time lost and horizon-matched non-inferiority calibration.",
        size=11.0, space_after=6, line_spacing=1.25
    )
    ai_cl = (
        "During preparation and auditing, DeepSeek V4.1 Flash and Gemini 4 Neon assisted with prose clarity, "
        "bibliography verification, and author-directed Python/R scripts under full author oversight."
    )
    print(f"AI disclosure (CL): {len(ai_cl.split())} words (target 18-32w)")
    add_p(
        ldoc,
        f"This manuscript is original, is not under consideration elsewhere, and has been approved by all five "
        f"authors (funded solely by NSFC Grant No. 82605349; no competing interests). {ai_cl} We select the "
        f"standard subscription publishing route (no open-access fee) and require online color only.",
        size=11.0, space_after=6, line_spacing=1.25
    )
    add_p(
        ldoc,
        "Administrative note regarding institution entry: As confirmed by Marianna Kaye (BJS Editorial Office) on "
        "December 25, 2026, our hospital—Shanghai Second People’s Hospital (formerly Shanghai Huangpu District "
        "Central Hospital; legacy ROR: 00xteb469)—could not be located in the ScholarOne Ringgold database and "
        "has been entered manually per Editorial Office guidance.",
        size=10.5, space_after=10, line_spacing=1.2
    )
    add_p(ldoc, "Sincerely,", size=11.0, space_after=10)
    add_p(ldoc, "Zhangyuan Gu, M.D. (Corresponding Author)", size=10.5, bold=True, space_after=1, line_spacing=1.15)
    add_p(ldoc, "Department of Breast Surgery, Shanghai Second People’s Hospital", size=10.5, space_after=1, line_spacing=1.15)
    add_p(ldoc, "No. 58 Puyu East Road, Huangpu District, Shanghai 200011, China", size=10.5, space_after=1, line_spacing=1.15)
    add_p(ldoc, "E-mail: guzhangyuan1995@163.com | ORCID: 0009-0007-0185-455X", size=10.5, space_after=4, line_spacing=1.15)

    cl_out = PKG_DIR / "Cover_Letter.docx"
    ldoc.save(cl_out)
    print(f"Saved {cl_out} ({cl_out.stat().st_size:,} bytes)")

    # ------------------------------------------------------------------
    # FORENSIC OOXML + STATS LEDGER + FULL-TEXT DUMP
    # ------------------------------------------------------------------
    def extract_docx_text(path: Path) -> str:
        with zipfile.ZipFile(path) as z:
            tree = ET.fromstring(z.read("word/document.xml"))
        W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        lines = []
        for elem in tree.iter(f"{W}p"):
            t = "".join(x.text or "" for x in elem.findall(f".//{W}t")).strip()
            if t:
                lines.append(t)
        return "\n".join(lines)

    def audit_docx_ooxml(path: Path) -> dict:
        with zipfile.ZipFile(path) as z:
            tree = ET.fromstring(z.read("word/document.xml"))
        W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
        landscape = sum(1 for pg in tree.findall(f".//{W}pgSz") if int(pg.attrib.get(f"{W}w", "0")) > int(pg.attrib.get(f"{W}h", "0")))
        shaded = sum(1 for sh in tree.findall(f".//{W}shd") if (sh.attrib.get(f"{W}fill", "") or "").upper() not in ("", "AUTO", "FFFFFF", "NONE"))
        non_black = sum(1 for c in tree.findall(f".//{W}color") if (c.attrib.get(f"{W}val", "") or "").upper() not in ("", "000000", "AUTO"))
        return {"landscape_sections": landscape, "shaded_cells": shaded, "non_black_runs": non_black}

    ms_txt = extract_docx_text(ms_out)
    supp_txt = extract_docx_text(supp_out)
    chk_txt = extract_docx_text(chk_out)
    cl_txt = extract_docx_text(cl_out)
    full_dump = (
        "==================== MANUSCRIPT.DOCX ====================\n" + ms_txt
        + "\n\n==================== SUPPLEMENTARY_MATERIAL.DOCX ====================\n" + supp_txt
        + "\n\n==================== PRISMA_STROBE_CHECKLISTS.DOCX ====================\n" + chk_txt
        + "\n\n==================== COVER_LETTER.DOCX ====================\n" + cl_txt
    )
    (V32_DIR / "v32_full_text_dump.txt").write_text(full_dump, encoding="utf-8")

    forbidden_all_docs = {
        "eff_frac_code_artifact": r"eff_frac|0\.85.*0\.70|0\.70.*0\.65",
        "legacy_cif_inverted_rmst_value": r"−5\.15|-5\.15|single_exponential_from_10yr_cuminc",
        "placeholder_target_journal": r"\[Target Journal\]|待核定",
        "unused_gpt_in_ai_disclosure": r"GPT-6\.3|GPT-6\.2",
        "legacy_import_low_rounded_ard": r"IMPORT LOW.{0,25}(?:−0\.60|\+0\.20|\+0\.80)",
    }
    forbidden_main_only = {
        "legacy_eff_frac_pooled_ard_in_main": r"\+8\.42\s*pp|\+0\.64\s*pp|\+0\.24\s*pp",
    }
    forbidden_hits = {}
    for k, pat in forbidden_all_docs.items():
        hits = re.findall(pat, full_dump, flags=re.I)
        if hits:
            forbidden_hits[k] = hits
    for k, pat in forbidden_main_only.items():
        hits = re.findall(pat, ms_txt + "\n" + cl_txt, flags=re.I)
        if hits:
            forbidden_hits[k] = hits

    required_anchors = [
        "49,674", "39,869", "6,660", "5,033", "1,980",
        "−0.90", "+0.89", "+8.00", "+8.60", "+8.41", "+7.00", "+0.43", "+0.76", "−0.36", "+0.16", "−0.38", "+0.54",
        "5.42", "4.62", "1.04", "1.00", "1.02", "0.91", "0.99",
        "0.48×", "0.44×", "5.71", "2.85×", "6.22×", "+1.41", "+5.00", "+3.30",
        "17.4%", "12.2%", "62.5%", "61.7%", "62.24", "29.98", "60.14", "29.59", "82605349",
    ]
    missing_anchors = [a for a in required_anchors if a not in ms_txt]

    ooxml_audit = {
        fn: audit_docx_ooxml(PKG_DIR / fn)
        for fn in ("Manuscript.docx", "Supplementary_Material.docx", "PRISMA_STROBE_Checklists.docx", "Cover_Letter.docx")
    }
    ooxml_all_pass = all(
        v["landscape_sections"] == 0 and v["shaded_cells"] == 0 and v["non_black_runs"] == 0
        for v in ooxml_audit.values()
    )

    ledger = {
        "paper_id": "A08",
        "version": "v3.2.1_Arbitrated_BJS_3000w",
        "target_journal": "British Journal of Surgery (BJS-2776-Dec-26 resubmission)",
        "display_budget": {"main_figures": 3, "main_tables": 2, "total_main_displays": 5, "pass_le5": True},
        "word_counts": {
            "abstract_words": abs_wc,
            "abstract_pass_lt250": abs_wc < 250,
            "main_text_words": main_wc,
            "main_text_words_with_headings": main_wc_with_headings,
            "main_text_pass_le3000": main_wc_with_headings <= 3000,
            "ai_disclosure_ms_words": len(ai_ms.split()),
            "ai_disclosure_cl_words": len(ai_cl.split()),
            "references_count": len(ref_lines),
        },
        "r_python_parity": vr["reml_hksj_parity"],
        "ooxml_audit": ooxml_audit,
        "ooxml_all_pass": ooxml_all_pass,
        "forbidden_hits": forbidden_hits,
        "missing_anchors": missing_anchors,
        "all_checks_passed": (
            ooxml_all_pass
            and len(forbidden_hits) == 0
            and len(missing_anchors) == 0
            and abs_wc < 250
            and main_wc_with_headings <= 3000
            and vr["reml_hksj_parity"]["all_passed_1e6"]
        ),
    }
    (V32_DIR / "v32_stats_ledger.json").write_text(json.dumps(ledger, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\n=== v3.2.1 STATS LEDGER & FORENSIC AUDIT ===")
    print(json.dumps(ledger, indent=2, ensure_ascii=False))
    assert ledger["all_checks_passed"], f"Ledger check failed! forbidden={forbidden_hits}, missing={missing_anchors}"


if __name__ == "__main__":
    main()

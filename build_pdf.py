"""Compile PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.md into a typeset 300-DPI preprint PDF."""

from __future__ import annotations

import base64
import re
import shutil
import subprocess
import sys
from pathlib import Path

import markdown

BASE_DIR = Path(__file__).resolve().parent
MD_PATH = BASE_DIR / "PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.md"
PDF_PATH = BASE_DIR / "PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.pdf"
TMP_HTML = BASE_DIR / ".cache" / "manuscript_build.html"
TMP_HTML.parent.mkdir(parents=True, exist_ok=True)

CHROME_CANDIDATES = [
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    shutil.which("google-chrome"),
    shutil.which("chromium"),
    shutil.which("chromium-browser"),
]

FIGURE_CAPTIONS = {
    "figures/Figure1_LRRK2_2026_Allosteric_Switch_and_SNCA_Fibrils.png": (
        "Figure 1. Full-Length LRRK2 ROC-GTPase Allosteric Activation Seesaw (Cell Oct 2026, PMID:42575089), ClinVar Variant Remodeling, "
        "and Nov–Dec 2026 α-Synuclein Fibril Polymorph Divergence vs. Human Brain Lewy Fold (8A9L). (A) 160-point Shrake–Rupley two-sided "
        "inter-domain BSAs and RC-KW Cα RMSD vs. autoinhibited 9OM2 across 10 cryo-EM structures: LRR–(Kinase+WD40) drops from "
        "1,231.04–1,365.94 Å² (9OM2/9YGT) to NA* (unresolved/disordered LRR in 9YBP/9Y7I/9YCD/8TZC/8TZE/8FO7; 9Y7A models only 9/344 LRR aa, 0.00 Å²; "
        "8TZE ROC unresolved NA*), ROC–COR weakens (3,272.32 → 2,416.90/2,549.26 Å²), and MLi-2 co-stabilized active states (9Y7I/9YCD) expand "
        "COR-B–Kinase (+795 Å² to 3,117 Å², paralleling Type I LRRK2-IN-1 8FO7 3,376.53 Å²), whereas inhibitor-free active 9YBP/9YC8 (1,999/2,025 Å²) "
        "and Type II GZD-824 (8TZE, 2,371.79 Å²) do not. (B) ClinVar LRRK2 variant ΔSASA separating ROC–COR clamp breakers (WT Arg1441 +62.1 Å² breaking "
        "2.35 Å Trp1791(COR-B); Rost–Sander RSA 12.8% → 37.8% WT vs. 26.2% mutant Cys1441 in 9YCD; N1437H +20.3 Å²; Y1699C −38.2/−47.4 Å²) from DFG-loop "
        "G2019S (−50.8/−49.2 Å²). (C) Full shared-core (13.95–16.93 Å) and NAC 61–95 (7.28–9.83 Å) Cα RMSD of six Nov–Dec 2026 α-synuclein fibrils vs. "
        "brain Lewy fold (8A9L, 5-rung stack via deposited _pdbx_struct_oper_list operators: 4.76 Å rise, +0.86° twist). (D) 2.4–5.0× hyper-exposure of 36GVLYVGS42 across all four 7/7-resolved Dec 2026 "
        "polymorphs (24.0–51.0 vs. 10.1 Å²/res; matched-residue ratios 5.61× for 9R9F 1/7 and 1.97× for 9RAB 4/7) plus −100.0% inward burial of Gln83 in 31DJ (91.8 → 0.0 Å²)."
    ),
    "figures/Figure2_PD_MultiCohort_Transcriptomics_Subtypes.png": (
        "Figure 2. Multi-Cohort DESeq2 Covariate-Adjusted Human Postmortem PD Nigrostriatal–Cortical Transcriptomics (GSE114517, GSE205450, "
        "GSE68719; n = 286 Regional Profiles Across 185 Within-Study Donors) and Control-Standardized Pathway Stratification. (A) 31-gene differential "
        "expression heatmap (HC3-robust covariate-adjusted log2FC; *q < 0.05, **q < 0.01, ***q < 0.001 BH-FDR, ·nominal p < 0.05) across Substantia Nigra "
        "(n = 29), Putamen (n = 75: 35 PD / 40 Ctrl, age+sex+PMI+RIN), Caudate (n = 75: 35/40, age+sex+PMI+RIN), Prefrontal Cortex BA9 (n = 73; HC3-adjusted "
        "vs. Unadj† demonstrating collapse of 17/31 age/RIN/PMI-confounded cortical hits to 0/31), and Amygdala (n = 16). Bulk LRRK2 mRNA is flat/null, "
        "whereas its activator RAB29 is induced in Putamen (+0.42**) and Caudate (+0.42***) alongside NFE2L2 (+0.34* SN, +0.41** Caudate), HMOX1 (+0.70* Caudate), "
        "nigral PPARGC1A collapse (−0.74*), and putaminal SNCA reduction (−0.55**). (B) Control-standardized donor scatter (Control μ = 0.0, σ = 1.0; all 35 "
        "Putamen PD donors plotted unclipped) highlighting discordant DA-Depleted / LRRK2-Low donors (40% Putamen; 24% SN). (C) Bounded 0–100% subtype "
        "prevalences across all four circuit nodes showing LRRK2/Lyso-High (Z > +1.0) in only 17.6–20.7% of idiopathic PD donors."
    ),
    "figures/Figure3_PD_FAERS_Safety_and_DDI_Forest.png": (
        "Figure 3. Deduplicated 39-Quarter Official FDA FAERS QDE (2017Q1–2026Q3; N = 13,781,596 Global; N = 107,194 Exact PD-Stratified) "
        "Dual-Stratum Suspect Disproportionality and Exact Two-Sided Fisher DDI Contrasts. (A) Dual-stratum Suspect ROR (log-Wald 95% CI, log scale) "
        "comparing Global FAERS (open diamonds) vs. PD-Stratified Report-Level Suspect (solid blue circles; co-medications permitted): PD stratification "
        "de-inflates disease-confounded signals (pramipexole ICD 182.16 → 24.95; opicapone dyskinesia 106.20 → 2.79; istradefylline dyskinesia 55.73 → 1.37) "
        "while unmasking entacapone Diarrhoea/Colitis (Global 1.16 null → PD 2.85, IC025 +1.02); small-cell safinamide Broad DILI (4/4 Japan, AllRoles IC025 −0.02) "
        "and opicapone/levodopa Melanoma are fragile across strata. (B) Exact two-sided Fisher DDI Odds Ratios (log-Wald 95% CIs; full-precision BH-FDR) in N = 107,194 "
        "PD reports (All Roles): MAO-B + Serotonergic AD elevates Serotonin Syndrome (OR 5.83, PR 5.69, q = 7.5e-17; surviving demographic duplicate-cluster collapse "
        "at p = 1.2e-11, whereas safinamide+SeroAD collapses 5 → 3 clusters, p = 0.0865 NS); strict FDA-labeled Rasagiline + Systemic CYP1A2i (amiodarone and non-systemic products excluded) "
        "is null across all endpoints (OH/Syncope 1/38 vs. 332/5,951, OR 0.46, p = 0.72); Levodopa + DA strongly amplifies ICD (OR 4.92), Hallucinations (OR 1.93), "
        "Sleep Attacks (OR 1.57), and Orthostasis (OR 1.33); Opicapone vs. Entacapone on levodopa shows higher Hallucinations (OR 1.28, q = 0.0057)."
    ),
    "figures/Figure4_PD_LRRK2_CNS_MPO_and_2D_Structures.png": (
        "Figure 4. RDKit Exact Wager (2010) Table 1 (HBD 0.5/3.5; Smooth Henderson–Hasselbalch cLogD7.4*) Proxy Pfizer CNS MPO Benchmarking Across "
        "10 Benchmarks (7 Clinical/FDA + 3 Preclinical Probes) and Six Zero-PAINS/Zero-Brenk Untested 2D Hypotheses. (A) TPSA vs. Crippen cLogP mapping "
        "clinical LRRK2 inhibitors (BIIB122 CID 132232498 MPO 3.71; DNL201 4.91), 3 preclinical LRRK2 probes (MLi-2 4.63; GNE-7915 4.12; PF-06447475 5.67), "
        "clinical PD comparators (minzasolmin 3.97; peripherally restricted opicapone TPSA 149.46 Å²; istradefylline 5.76; safinamide 5.47; rasagiline 4.83), "
        "and six untested 2D hypotheses relative to the exact Wager (2010) full-desirability zone (TPSA 40–90 Å², cLogP ≤ 3.0). (B) Stacked 6-component proxy "
        "CNS MPO breakdown (0–6 scale; *SMARTS-tier proxy; [P:x/B:y] = PAINS/Brenk alerts) illustrating the additive-MPO paradox where peripheral opicapone (3.98) "
        "outscores brain-penetrant BIIB122 (3.71). (C) Proper SO(2)-rotated RDKit rdCoordGen 2D structures of anchors BIIB122 & MLi-2 alongside zero-alert "
        "untested 2D hypotheses LRRK2-KIN-1..3 (MPO 5.06–5.60) and LRRK2-ROC-1..3 (MPO 5.04–6.00; QED 0.78–0.90)."
    ),
}


def img_to_data_uri(rel_path: str) -> str:
    b64 = base64.b64encode((BASE_DIR / rel_path).read_bytes()).decode("ascii")
    return f"data:image/png;base64,{b64}"


def make_figure_html(rel_path: str, max_h_in: float) -> str:
    cap = FIGURE_CAPTIONS[rel_path]
    return (
        f'<figure class="pub-fig">\n'
        f'  <img src="{img_to_data_uri(rel_path)}" style="max-height:{max_h_in}in;" alt="{cap[:60]}" />\n'
        f'  <figcaption>{cap}</figcaption>\n'
        f'</figure>\n'
    )


def inject_figures(html: str) -> str:
    """Inject 300-DPI figures cleanly, floating Figures 2-4 like LaTeX [t] floats past one
    short prose block so every page fills densely with zero >2-in dead whitespace gaps."""
    # Remove markdown placeholder lines first and assert exact presence of all 4
    placeholders = [
        (
            "fig1",
            r"<p><em>\(See <strong>Figure 1</strong>, <a[^>]*>Figure1_LRRK2_2026_Allosteric_Switch_and_SNCA_Fibrils\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure1_LRRK2_2026_Allosteric_Switch_and_SNCA_Fibrils.png", 4.15),
        ),
        (
            "fig2",
            r"<p><em>\(See <strong>Figure 2</strong>, <a[^>]*>Figure2_PD_MultiCohort_Transcriptomics_Subtypes\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure2_PD_MultiCohort_Transcriptomics_Subtypes.png", 4.30),
        ),
        (
            "fig3",
            r"<p><em>\(See <strong>Figure 3</strong>, <a[^>]*>Figure3_PD_FAERS_Safety_and_DDI_Forest\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure3_PD_FAERS_Safety_and_DDI_Forest.png", 5.25),
        ),
        (
            "fig4",
            r"<p><em>\(See <strong>Figure 4</strong>, <a[^>]*>Figure4_PD_LRRK2_CNS_MPO_and_2D_Structures\.png</a>\.\)</em></p>",
            make_figure_html("figures/Figure4_PD_LRRK2_CNS_MPO_and_2D_Structures.png", 4.65),
        ),
    ]
    figs = {}
    for key, pat, fhtml in placeholders:
        figs[key] = fhtml
        if key == "fig1":
            # Figure 1 sits directly at top of Page 7 right after Table 3 with zero dead gap!
            html, n = re.subn(pat, fhtml, html)
            assert n == 1, f"Expected 1 match for {key}, got {n}"
        else:
            html, n = re.subn(pat, "", html)
            assert n == 1, f"Expected 1 match for {key}, got {n}"

    # Float Figure 2 after the opening two paragraphs of Section 3.3 so Page 8 fills cleanly to bottom
    m2 = re.search(r"(<h3>3\.3 .*?</h3>\s*<p>.*?</p>\s*<p>.*?</p>)", html, flags=re.S)
    assert m2 is not None, "Could not locate Figure 2 float anchor in Section 3.3"
    html = html[:m2.end()] + "\n" + figs["fig2"] + "\n" + html[m2.end():]

    # Float Figure 3 after the LRRK2-KIN-1..3 paragraph so Page 11 fills to ~80% AND
    # LRRK2-ROC-1..3 fills beneath Figure 3 on Page 12 (zero >2-in dead whitespace gaps!)
    m3 = re.search(r"(<h3>3\.4 .*?</h3>\s*<p>.*?</p>\s*<p>.*?</p>\s*<p>.*?</p>)", html, flags=re.S)
    assert m3 is not None, "Could not locate Figure 3 float anchor in Section 3.4"
    html = html[:m3.end()] + "\n" + figs["fig3"] + "\n" + html[m3.end():]

    # Float Figure 4 after Section 4.2 so Table 6 + Section 4.1 + Section 4.2 fill Page 13 cleanly!
    m4 = re.search(r"(<h3>4\.2 .*?</h3>\s*<p>.*?</p>)", html, flags=re.S)
    assert m4 is not None, "Could not locate Figure 4 float anchor in Section 4.2"
    html = html[:m4.end()] + "\n" + figs["fig4"] + "\n" + html[m4.end():]
    return html


def postprocess_html(html: str) -> str:
    html = re.sub(r"(</h1>\s*)<p>", r'\1<p class="meta-block">', html, count=1)
    html = re.sub(r"<p>(<strong>Table \d+\.)", r'<p class="table-title">\1', html)
    html = re.sub(r"<p><em>(?:Note:|\*)", lambda m: f'<p class="table-footnote"><em>{m.group(0)[7:]}', html)
    html = re.sub(r"(<h2>6\. References</h2>\s*)<ol>", r'\1<ol class="ref-list">', html, count=1)

    idx = [0]

    def repl_tbl(_):
        idx[0] += 1
        return f'<table class="tbl tbl-{idx[0]}">'

    html = re.sub(r"<table>", repl_tbl, html)

    # Merge Table 5 section-divider subheader rows cleanly into colspan="7"
    html = re.sub(
        r"<tr>\s*<td>(<strong>[^<]+(?:<code>[^<]+</code>[^<]*)*</strong>)</td>\s*<td[^>]*></td>\s*<td[^>]*></td>\s*<td[^>]*></td>\s*<td[^>]*></td>\s*<td[^>]*></td>\s*<td[^>]*></td>\s*</tr>",
        r'<tr class="subhead-row"><td colspan="7">\1</td></tr>',
        html,
    )

    nowrap_patterns = [
        r"(\b(?:p|q|OR|PR|ROR|HR|IC025|ρ)(?:\s*[=≤<]\s*|\s+)[+−\-]?\d+(?:\.\d+)?(?:\s*×\s*10[⁻−][⁰¹²³⁴⁵⁶⁷⁸⁹]+|×)?)",
        r"(\(\d+(?:,\d+)*(?:\.\d+)?–\d+(?:,\d+)*(?:\.\d+)?\)|\[\d+(?:,\d+)*(?:\.\d+)?–\d+(?:,\d+)*(?:\.\d+)?\])",
        r"((?<!class=\"nw\">)\d+\.\d+\s*×\s*10[⁻−\d⁰¹²³⁴⁵⁶⁷⁸⁹]+|(?<!×\s)10[⁻−][⁰¹²³⁴⁵⁶⁷⁸⁹]+)",
        r"(\d+(?:\.\d+)?(?:–\d+(?:\.\d+)?)?\s*Å²?)",
    ]

    def _apply_outside_tags(src: str, pattern: str) -> str:
        parts = re.split(r"(<[^>]+>)", src)
        for i in range(0, len(parts), 2):
            parts[i] = re.sub(pattern, r'<span class="nw">\1</span>', parts[i])
        return "".join(parts)

    for pat in nowrap_patterns:
        html = _apply_outside_tags(html, pat)

    num_range_re = re.compile(r"^[+−\-]?\d[\d,\.]*(?:[–\-][+−\-]?\d[\d,\.]*)?%?(?:d)?$")
    short_stat_re = re.compile(r"^(?:IC025|OR|PR|ROR|HR|p|q|n)\s*[=≤<]?\s*[+−\-]?\d[\d,\.\s×⁻−⁰¹²³⁴⁵⁶⁷⁸⁹–\-/]*$")

    def wrap_short_code(m):
        inner = m.group(1)
        plain = re.sub(r"<[^>]+>", "", inner).strip()
        if num_range_re.match(plain) or short_stat_re.match(plain):
            return f'<code class="nowrap">{plain}</code>'
        if len(plain) <= 20 and " " not in plain.replace("\u00a0", "") and "/" not in plain:
            return f'<code class="nowrap">{plain}</code>'
        return f"<code>{inner}</code>"

    html = re.sub(r"<code>(.*?)</code>", wrap_short_code, html)
    return html


CSS = """
@page {
  size: letter;
  margin: 0.52in 0.52in 0.56in 0.52in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8pt;
    color: #64748b;
  }
}
* { box-sizing: border-box; }
body {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", "Segoe UI", Arial, sans-serif;
  font-size: 8.35pt;
  line-height: 1.34;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-size: 11.8pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 5.5pt 0;
  padding-bottom: 4.5pt;
  border-bottom: 1.5pt solid #1d4ed8;
}
h2 {
  font-size: 10.1pt;
  color: #0f172a;
  margin: 8.5pt 0 4.0pt 0;
  padding-bottom: 1.8pt;
  border-bottom: 0.75pt solid #cbd5e1;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 9.05pt;
  color: #1e3a8a;
  margin: 7.0pt 0 2.8pt 0;
  break-after: avoid;
  page-break-after: avoid;
}
p { margin: 0 0 4.8pt 0; text-align: justify; hyphens: none; }
p.meta-block { text-align: left; hyphens: none; line-height: 1.38; font-size: 7.75pt; }
p.meta-block a { white-space: nowrap; }
p.table-title { margin: 6.8pt 0 2.2pt 0; break-after: avoid; page-break-after: avoid; text-align: left; hyphens: none; font-size: 7.9pt; }
p.table-footnote { font-size: 6.75pt; line-height: 1.25; color: #334155; text-align: left; hyphens: none; margin: -4.0pt 0 6.2pt 0; }
hr { border: none; border-top: 0.75pt solid #e2e8f0; margin: 6.0pt 0; }
ul, ol { margin: 2.2pt 0 4.8pt 0; padding-left: 14.5pt; }
li { margin-bottom: 2.2pt; text-align: left; hyphens: none; }
ol.ref-list { font-size: 7.20pt; line-height: 1.24; }
ol.ref-list li { margin-bottom: 1.4pt; }
span.nw { white-space: nowrap; }
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 6.85pt;
  background: #f1f5f9;
  padding: 0.25pt 1.0pt;
  border-radius: 1.8pt;
  color: #0f172a;
  overflow-wrap: anywhere;
  hyphens: none;
}
code.nowrap, table.tbl td code.nowrap {
  white-space: nowrap;
  overflow-wrap: normal;
  word-break: normal;
}
a { color: #1d4ed8; text-decoration: none; }
table.tbl {
  width: 100%;
  border-collapse: collapse;
  margin: 3.2pt 0 6.8pt 0;
  font-size: 6.15pt;
  line-height: 1.20;
  table-layout: fixed;
}
table.tbl thead { display: table-header-group; }
table.tbl th {
  background: #f1f5f9;
  color: #0f172a;
  font-weight: 700;
  text-align: left;
  padding: 2.5pt 2.6pt;
  border-top: 1.1pt solid #334155;
  border-bottom: 0.85pt solid #475569;
  vertical-align: bottom;
  overflow-wrap: break-word;
  hyphens: none;
}
table.tbl th code, table.tbl th code.nowrap { white-space: normal; overflow-wrap: anywhere; }
table.tbl td {
  padding: 2.1pt 2.6pt;
  border-bottom: 0.5pt solid #cbd5e1;
  vertical-align: top;
  overflow-wrap: anywhere;
  word-break: break-word;
  hyphens: none;
}
table.tbl tr { break-inside: avoid; page-break-inside: avoid; }
table.tbl tbody tr:nth-child(even) { background: #f8fafc; }
table.tbl tr.subhead-row { break-after: avoid; page-break-after: avoid; }
table.tbl tr.subhead-row td {
  background: #e8eef7 !important;
  color: #0f172a;
  font-weight: 700;
  padding: 2.8pt 3.5pt;
  border-top: 0.8pt solid #94a3b8;
  border-bottom: 0.7pt solid #94a3b8;
  text-align: left;
}
table.tbl code { font-size: 5.75pt; background: transparent; padding: 0; }

/* Table 1: 9 cols (LRRK2 12 structures) */
table.tbl-1 { font-size: 5.95pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-1 th:nth-child(1) { width: 6.5%; }
table.tbl-1 th:nth-child(2) { width: 23.0%; }
table.tbl-1 th:nth-child(3) { width: 6.2%; text-align: right; }
table.tbl-1 th:nth-child(4) { width: 9.8%; }
table.tbl-1 th:nth-child(5) { width: 9.5%; text-align: right; }
table.tbl-1 th:nth-child(6) { width: 9.5%; text-align: right; }
table.tbl-1 th:nth-child(7) { width: 9.5%; text-align: right; }
table.tbl-1 th:nth-child(8) { width: 15.5%; }
table.tbl-1 th:nth-child(9) { width: 10.5%; text-align: right; }

/* Table 2: 8 cols (16 ClinVar variants) */
table.tbl-2 { font-size: 5.80pt; }
table.tbl-2 th:nth-child(1) { width: 6.5%; }
table.tbl-2 th:nth-child(2) { width: 7.5%; }
table.tbl-2 th:nth-child(3) { width: 11.5%; }
table.tbl-2 th:nth-child(4) { width: 17.5%; }
table.tbl-2 th:nth-child(5) { width: 9.5%; text-align: right; }
table.tbl-2 th:nth-child(6) { width: 11.0%; }
table.tbl-2 th:nth-child(7) { width: 7.5%; text-align: right; }
table.tbl-2 th:nth-child(8) { width: 29.0%; }

/* Table 3: 11 cols (8 SNCA fibrils) */
table.tbl-3 { font-size: 5.65pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-3 th:nth-child(1) { width: 5.8%; }
table.tbl-3 th:nth-child(2) { width: 21.2%; }
table.tbl-3 th:nth-child(3) { width: 5.5%; text-align: right; }
table.tbl-3 th:nth-child(4) { width: 8.8%; }
table.tbl-3 th:nth-child(5) { width: 9.0%; }
table.tbl-3 th:nth-child(6) { width: 7.8%; text-align: right; }
table.tbl-3 th:nth-child(7) { width: 8.8%; text-align: right; }
table.tbl-3 th:nth-child(8) { width: 8.0%; text-align: right; }
table.tbl-3 th:nth-child(9) { width: 7.4%; text-align: right; }
table.tbl-3 th:nth-child(10) { width: 6.7%; text-align: right; }
table.tbl-3 th:nth-child(11) { width: 11.0%; text-align: right; }

/* Table 4: 11 cols (GEO cohorts) */
table.tbl-4 { font-size: 5.60pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-4 th:nth-child(1) { width: 11.0%; }
table.tbl-4 th:nth-child(2) { width: 12.2%; }
table.tbl-4 th:nth-child(3) { width: 6.4%; text-align: right; }
table.tbl-4 th:nth-child(4) { width: 6.6%; text-align: right; }
table.tbl-4 th:nth-child(5) { width: 9.4%; }
table.tbl-4 th:nth-child(6) { width: 12.0%; }
table.tbl-4 th:nth-child(7) { width: 8.4%; text-align: right; }
table.tbl-4 th:nth-child(8) { width: 9.0%; text-align: right; }
table.tbl-4 th:nth-child(9) { width: 8.0%; text-align: right; }
table.tbl-4 th:nth-child(10) { width: 8.2%; text-align: right; }
table.tbl-4 th:nth-child(11) { width: 8.8%; text-align: right; }

/* Table 5: 7 cols (FAERS & DDIs) */
table.tbl-5 { font-size: 5.95pt; }
table.tbl-5 th:nth-child(1) { width: 21.5%; }
table.tbl-5 th:nth-child(2) { width: 18.0%; }
table.tbl-5 th:nth-child(3) { width: 14.5%; text-align: right; }
table.tbl-5 th:nth-child(4) { width: 13.5%; text-align: right; }
table.tbl-5 th:nth-child(5) { width: 15.0%; text-align: right; }
table.tbl-5 th:nth-child(6) { width: 7.5%; text-align: right; }
table.tbl-5 th:nth-child(7) { width: 10.0%; text-align: right; }

/* Table 6: 12 cols (RDKit CNS MPO) */
table.tbl-6 { font-size: 5.70pt; break-inside: avoid; page-break-inside: avoid; }
table.tbl-6 th:nth-child(1) { width: 12.8%; }
table.tbl-6 th:nth-child(2) { width: 16.5%; }
table.tbl-6 th:nth-child(3) { width: 7.0%; text-align: right; }
table.tbl-6 th:nth-child(4) { width: 6.0%; text-align: right; }
table.tbl-6 th:nth-child(5) { width: 7.0%; text-align: right; }
table.tbl-6 th:nth-child(6) { width: 7.2%; text-align: right; }
table.tbl-6 th:nth-child(7) { width: 4.5%; text-align: right; }
table.tbl-6 th:nth-child(8) { width: 5.2%; text-align: right; }
table.tbl-6 th:nth-child(9) { width: 6.0%; text-align: right; }
table.tbl-6 th:nth-child(10) { width: 12.5%; text-align: right; }
table.tbl-6 th:nth-child(11) { width: 7.3%; text-align: right; }
table.tbl-6 th:nth-child(12) { width: 8.0%; text-align: right; }

figure.pub-fig {
  margin: 5.2pt 0 6.8pt 0;
  padding: 4.0pt 5.0pt;
  border: 0.6pt solid #e2e8f0;
  border-radius: 3pt;
  background: #ffffff;
  text-align: center;
  break-inside: avoid;
  page-break-inside: avoid;
}
figure.pub-fig img { max-width: 100%; height: auto; display: block; margin: 0 auto 3.5pt auto; }
figure.pub-fig figcaption { font-size: 6.85pt; line-height: 1.25; color: #334155; text-align: left; hyphens: none; }
"""


def find_chrome() -> str:
    for c in CHROME_CANDIDATES:
        if c and Path(c).exists():
            return str(c)
    raise FileNotFoundError("Google Chrome / Chromium not found.")


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "fenced_code", "sane_lists"])
    body = postprocess_html(body)
    body = inject_figures(body)
    TMP_HTML.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8" />'
        f"<title>LRRK2 and Alpha-Synuclein Parkinson's Disease Translational Audit Preprint</title>"
        f"<style>{CSS}</style></head><body>{body}</body></html>",
        encoding="utf-8",
    )
    cmd = [
        find_chrome(), "--headless=new", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer", f"--print-to-pdf={PDF_PATH}", TMP_HTML.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(res.stdout, res.stderr, file=sys.stderr)
        sys.exit(1)
    print(f"Compiled PDF: {PDF_PATH.name} ({PDF_PATH.stat().st_size // 1024} KB)")


if __name__ == "__main__":
    main()

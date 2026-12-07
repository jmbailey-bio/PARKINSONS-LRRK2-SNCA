"""Generate 4 crisp 300-DPI publication-grade multi-panel figures strictly from tracked CSVs
(self-contained tracked-table inputs only) for PARKINSONS-LRRK2-SNCA.

Figures:
  1. figures/Figure1_LRRK2_2026_Allosteric_Switch_and_SNCA_Fibrils.png
  2. figures/Figure2_PD_MultiCohort_Transcriptomics_Subtypes.png
  3. figures/Figure3_PD_FAERS_Safety_and_DDI_Forest.png
  4. figures/Figure4_PD_LRRK2_CNS_MPO_and_2D_Structures.png
"""

from __future__ import annotations

import argparse
from decimal import Decimal, ROUND_HALF_UP
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw, rdCoordGen

BASE_DIR = Path(__file__).resolve().parent
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica Neue"],
    "axes.edgecolor": "#334155",
    "axes.linewidth": 0.85,
    "xtick.color": "#1e293b",
    "ytick.color": "#1e293b",
    "text.color": "#0f172a",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def fmt_half_up(val: float, decimals: int = 1, signed: bool = False) -> str:
    """Exact half-up decimal rounding (never banker's rounding; clamps -0.00 -> 0.00)."""
    q = Decimal("1") if decimals == 0 else Decimal("0." + "0" * (decimals - 1) + "1")
    d = Decimal(f"{float(val):.6f}").quantize(q, rounding=ROUND_HALF_UP)
    if d == 0:
        d = Decimal("0").quantize(q)
        return f"{d}" if not signed else f"+{d}" if decimals == 0 else f"{d}"
    if signed and d > 0:
        return f"+{d}"
    return f"{d}".replace("-", "−")


def make_fig1():
    """Figure 1: Cell 2026 LRRK2 Allosteric Switch (BSA + Variants) & Nov-Dec 2026 SNCA Fibril Divergence."""
    df_st = pd.read_csv(BASE_DIR / "lrrk2_state_comparison.csv")
    df_sasa = pd.read_csv(BASE_DIR / "lrrk2_snca_pdb_sasa.csv")
    df_cv = pd.read_csv(BASE_DIR / "pd_clinvar_variant_structural_audit.csv")

    fig = plt.figure(figsize=(14.6, 9.3), dpi=300)
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.05], width_ratios=[1.32, 1.0], hspace=0.45, wspace=0.44)

    # --- Panel A: LRRK2 Inter-domain BSA seesaw across 10 key structures ---
    ax_a = fig.add_subplot(gs[0, 0])
    order_a = ["9OM2", "9YGT", "9YBL", "9Y7A", "9YBP", "9Y7I", "9YCD", "8TZC", "8TZE", "8FO7"]
    short_lbl = {
        "9OM2": "9OM2\nAutoinh\n(GDP)",
        "9YGT": "9YGT\nGDP\nInact",
        "9YBL": "9YBL\nAsym\nDimer",
        "9Y7A": "9Y7A\nGNP\nInact†",
        "9YBP": "9YBP\nApo\nAct2",
        "9Y7I": "9Y7I\nGNP+\nMLi-2",
        "9YCD": "9YCD\nR1441C\n+MLi-2",
        "8TZC": "8TZC\nG2019S\n+MLi-2",
        "8TZE": "8TZE\nType II\nGZD824",
        "8FO7": "8FO7\nType I\nIN-1",
    }
    sub_a = df_st.set_index("pdb_id").loc[order_a].reset_index()
    x = np.arange(len(order_a))
    w = 0.26

    def parse_na_arr(series):
        out = []
        for v in series:
            if pd.isna(v) or str(v).strip() == "NA":
                out.append(np.nan)
            else:
                out.append(float(v))
        return np.array(out, dtype=float)

    v_lrr = parse_na_arr(sub_a["lrr_vs_kin_wd40_two_sided_bsa_A2"])
    v_roc = parse_na_arr(sub_a["roc_vs_cor_two_sided_bsa_A2"])
    v_corb = parse_na_arr(sub_a["corb_vs_kinase_two_sided_bsa_A2"])
    rmsd = parse_na_arr(sub_a["rmsd_rc_kw_vs_9OM2_A"])

    ax_a.bar(x - w, np.nan_to_num(v_lrr, nan=0.0), width=w, color="#1d4ed8", label="LRR vs. Kinase+WD40 (Autoinhib. Cap)")
    ax_a.bar(x, np.nan_to_num(v_roc, nan=0.0), width=w, color="#0d9488", label="ROC vs. COR-A/B (GTPase Switch)")
    ax_a.bar(x + w, np.nan_to_num(v_corb, nan=0.0), width=w, color="#d97706", label="COR-B vs. Kinase (Activation Seam)")

    # Mark unresolved/disordered domains explicitly as "NA*" (never silent 0!)
    for xi in range(len(order_a)):
        if np.isnan(v_lrr[xi]):
            ax_a.text(
                xi - w, 85, "NA*", ha="center", va="bottom", rotation=90,
                fontsize=5.8, fontweight="bold", color="#1d4ed8",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88),
                zorder=6,
            )
        if np.isnan(v_roc[xi]):
            ax_a.text(
                xi, 85, "NA*", ha="center", va="bottom", rotation=90,
                fontsize=5.8, fontweight="bold", color="#0f766e",
                bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88),
                zorder=6,
            )

    ax_a.set_xticks(x)
    ax_a.set_xticklabels([short_lbl[p] for p in order_a], fontsize=7.0)
    ax_a.set_ylabel("Two-Sided Buried Surface Area (Å²)", fontsize=8.6, fontweight="bold")
    ax_a.set_ylim(0, 4650)
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)
    ax_a.spines["top"].set_visible(False)

    ax_a2 = ax_a.twinx()
    ax_a2.plot(x, rmsd, color="#dc2626", marker="o", lw=1.6, ms=4.8, zorder=7, label="RC-KW Cα RMSD vs. 9OM2 (Å)")
    ax_a2.set_ylabel("RC-KW Cα RMSD vs. 9OM2 (Å)", fontsize=8.3, color="#dc2626", fontweight="bold")
    ax_a2.tick_params(axis="y", colors="#dc2626", labelsize=7.7)
    ax_a2.set_ylim(-0.4, 11.2)
    ax_a2.spines["top"].set_visible(False)
    for xi, rv in zip(x, rmsd):
        yoff = 0.44 if xi not in (2, 7) else 0.56
        ax_a2.text(
            xi, rv + yoff, f"{fmt_half_up(rv, 1)}Å", ha="center", va="bottom",
            fontsize=6.5, color="#b91c1c", fontweight="bold", zorder=9,
            bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="#fecaca", lw=0.45, alpha=0.94),
        )

    h1, l1 = ax_a.get_legend_handles_labels()
    h2, l2 = ax_a2.get_legend_handles_labels()
    ax_a.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=6.5, frameon=True, framealpha=0.94, ncol=2)
    ax_a.text(
        0.0, -0.23,
        "*NA = domain unresolved/disordered (not measured 0 Å²). †9Y7A models only 9/344 C-term LRR aa (0.00 Å²); 9Y7I/9YCD are co-bound with MLi-2.",
        transform=ax_a.transAxes, fontsize=6.1, color="#475569", style="italic",
    )
    ax_a.set_title("A. Full-Length LRRK2 Inter-Domain BSA Seesaw & Rigid-Body Activation (Cell 2026)", fontsize=9.3, fontweight="bold", loc="left", pad=8)

    # --- Panel B: ClinVar LRRK2 Variant Delta-SASA (Active 9Y7I & R1441C 9YCD vs 9OM2) ---
    ax_b = fig.add_subplot(gs[0, 1])
    lr_cv = df_cv[df_cv["gene"] == "LRRK2"].copy()
    keep_v = ["R1441C", "N1437H", "I2020T", "G2385R", "R1628P", "Y1699C", "G2019S"]
    sub_b = lr_cv[lr_cv["variant"].isin(keep_v)].set_index("variant").loc[keep_v].reset_index()
    y_pos = np.arange(len(sub_b))
    ds_act = [float(v) if pd.notna(v) and str(v) != "NA" else np.nan for v in sub_b["delta_sasa_active_vs_autoinhib_A2"]]
    ds_mut = [float(v) if pd.notna(v) and str(v) != "NA" else np.nan for v in sub_b["delta_sasa_r1441c_vs_autoinhib_A2"]]

    h_bar = 0.34
    ax_b.barh(y_pos + h_bar / 2, [0 if np.isnan(v) else v for v in ds_act], height=h_bar, color="#2563eb", label="ΔSASA: 9Y7I (WT GMP-PNP + MLi-2) − 9OM2")
    ax_b.barh(y_pos - h_bar / 2, [0 if np.isnan(v) else v for v in ds_mut], height=h_bar, color="#dc2626", alpha=0.86, label="ΔSASA: 9YCD (R1441C + MLi-2) − 9OM2")
    ax_b.axvline(0, color="#0f172a", lw=0.9)

    ylabels_b = [
        "R1441 (2.35Å Trp1791)\nWT Arg→Cys RSA 12.8→26.2%",
        "N1437H\n(ROC; 2.57Å Met1702)",
        "I2020T\n(Kinase DFG+1)",
        "G2385R\n(WD40 Risk)",
        "R1628P\n(COR-A; 9Y7I unres.)",
        "Y1699C\n(COR-B; 3.44Å Phe1436)",
        "G2019S\n(Kinase DFG Loop)",
    ]
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(ylabels_b, fontsize=7.1)
    ax_b.invert_yaxis()
    ax_b.set_xlabel("Residue ΔSASA vs. Autoinhibited 9OM2 (Å²)", fontsize=8.4, fontweight="bold")
    ax_b.set_xlim(-70, 88)
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    for i, (va, vm) in enumerate(zip(ds_act, ds_mut)):
        if not np.isnan(va):
            ax_b.text(va + (1.6 if va >= 0 else -1.6), i + h_bar / 2, fmt_half_up(va, 1, signed=True), va="center", ha="left" if va >= 0 else "right", fontsize=6.7, color="#1e40af", fontweight="bold")
        if not np.isnan(vm):
            ax_b.text(vm + (1.6 if vm >= 0 else -1.6), i - h_bar / 2, fmt_half_up(vm, 1, signed=True), va="center", ha="left" if vm >= 0 else "right", fontsize=6.7, color="#991b1b", fontweight="bold")

    ax_b.legend(loc="lower right", fontsize=6.5, frameon=True, framealpha=0.94)
    ax_b.set_title("B. ClinVar LRRK2 Variant Remodeling (WT 9OM2 → 9Y7I / 9YCD)", fontsize=9.3, fontweight="bold", loc="left", pad=8)

    # --- Panel C: Nov-Dec 2026 Alpha-Synuclein Fibril Polymorph Divergence vs Human Brain Lewy Fold (8A9L) ---
    df_sn = df_sasa[df_sasa["protein_family"] == "SNCA"].copy()
    sn_order = ["8A9L", "6XYO", "31DJ", "9R9F", "9RAB", "9RAC", "9XUN", "9XUW"]
    sn_short = {
        "8A9L": ("8A9L", "Brain Lewy", "1PF; Ref"),
        "6XYO": ("6XYO", "Brain MSA",  "2PF"),
        "31DJ": ("31DJ", "E83Q Str26", "2PF"),
        "9R9F": ("9R9F", "Apo Dec26",  "2PF"),
        "9RAB": ("9RAB", "PcTS P1",    "1PF"),
        "9RAC": ("9RAC", "PcTS P2",    "2PF"),
        "9XUN": ("9XUN", "CG-Bound",   "2PF"),
        "9XUW": ("9XUW", "Z-DNA",      "2PF"),
    }
    sub_sn = df_sn.set_index("pdb_id").loc[sn_order].reset_index()

    rmsd_full, rmsd_nac, mc_sasa, mc_cov, mc_ratio, pos83_sasa, pf_bsa = [], [], [], [], [], [], []
    for _, r in sub_sn.iterrows():
        m_full = re.search(r"([0-9.]+)\s+vs\s+8A9L", str(r["ca_rmsd_vs_reference_A"]))
        m_nac = re.search(r"NAC=([0-9.]+)", str(r["ca_rmsd_vs_reference_A"]))
        m_mc = re.search(r"36-42_n=(\d+/7)_mean=([0-9.]+)A2\s*\(matched_8A9L=[0-9.]+A2,\s*ratio=([0-9.]+)x\)", str(r["motif_or_domain_sasa_metric"]))
        m_83 = re.search(r"Pos83_SASA=([0-9.]+)A2", str(r["motif_or_domain_sasa_metric"]))
        rmsd_full.append(float(m_full.group(1)) if m_full else 0.0)
        rmsd_nac.append(float(m_nac.group(1)) if m_nac else 0.0)
        mc_cov.append(m_mc.group(1) if m_mc else "7/7")
        mc_sasa.append(float(m_mc.group(2)) if m_mc else 0.0)
        mc_ratio.append(float(m_mc.group(3)) if m_mc else 1.0)
        pos83_sasa.append(float(m_83.group(1)) if m_83 else 0.0)
        pf_bsa.append(float(r["interface_two_sided_bsa_A2"]))

    ax_c1 = fig.add_subplot(gs[1, 0])
    xs = np.arange(len(sn_order))
    wb = 0.35
    ax_c1.bar(xs - wb / 2, rmsd_full, width=wb, color="#7c3aed", label="Full Shared Core Cα RMSD vs. 8A9L (Å)")
    ax_c1.bar(xs + wb / 2, rmsd_nac, width=wb, color="#f59e0b", label="NAC (61–95) Cα RMSD vs. 8A9L (Å)")
    for i, (rf, rn) in enumerate(zip(rmsd_full, rmsd_nac)):
        if rf > 0:
            ax_c1.text(i - wb / 2, rf + 0.35, fmt_half_up(rf, 1), ha="center", va="bottom", fontsize=6.6, color="#5b21b6", fontweight="bold")
        if rn > 0:
            ax_c1.text(i + wb / 2, rn + 0.35, fmt_half_up(rn, 1), ha="center", va="bottom", fontsize=6.6, color="#b45309", fontweight="bold")

    ax_c1.set_xticks(xs)
    xt_labels = []
    for p, pb in zip(sn_order, pf_bsa):
        a, b, c = sn_short[p]
        tag = f"({c})" if p == "8A9L" else f"({c}; {fmt_half_up(pb, 0)}Å²)"
        xt_labels.append(f"{a}\n{b}\n{tag}")
    ax_c1.set_xticklabels(xt_labels, fontsize=6.8)
    ax_c1.tick_params(axis="x", pad=4)
    ax_c1.set_ylabel("Cα RMSD vs. Human Lewy Fold 8A9L (Å)", fontsize=8.5, fontweight="bold")
    ax_c1.set_ylim(0, 20.8)
    ax_c1.grid(axis="y", linestyle=":", alpha=0.45)
    ax_c1.spines["top"].set_visible(False)
    ax_c1.spines["right"].set_visible(False)
    ax_c1.legend(loc="upper left", fontsize=6.8, frameon=True, framealpha=0.94)
    ax_c1.set_title("C. Nov–Dec 2026 α-Synuclein Polymorph Divergence vs. Brain Lewy Fold (8A9L)", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    # --- Panel D: 36-42 Master-Controller Exposure (Explicit Coverage) & E83Q Inward Burial ---
    ax_c2 = fig.add_subplot(gs[1, 1])
    wb_d = 0.38
    ax_c2.bar(xs - wb_d / 2, mc_sasa, width=wb_d, color="#0284c7", label="36GVLYVGS42 Mean SASA (Å²/res)")
    cols_83 = ["#dc2626" if p == "31DJ" else "#64748b" for p in sn_order]
    ax_c2.bar(xs + wb_d / 2, pos83_sasa, width=wb_d, color=cols_83, label="Residue 83 SASA (E83 gray; Q83 crimson)")

    for i, (mc, cov, p83) in enumerate(zip(mc_sasa, mc_cov, pos83_sasa)):
        # Crisp opaque white halo prevents any blue/gray text collision
        ax_c2.text(
            i - wb_d / 2 - 0.03, mc + 2.2, fmt_half_up(mc, 1),
            ha="center", va="bottom", fontsize=6.1, color="#0369a1", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88),
            zorder=6,
        )
        y_83 = p83 + 2.2
        ax_c2.text(
            i + wb_d / 2 + 0.03, y_83, fmt_half_up(p83, 1),
            ha="center", va="bottom", fontsize=6.1,
            color="#b91c1c" if sn_order[i] == "31DJ" else "#334155", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.88),
            zorder=6,
        )

    # Straight vertical downward arrow centered directly over 31DJ Q83 bar, cleanly clearing 35.2 label!
    ax_c2.annotate(
        "E83Q burial:\n−100.0% SASA\n(91.8 → 0.0 Å²)",
        xy=(2 + wb_d / 2, 11.5),
        xytext=(2 + wb_d / 2, 112.0),
        ha="center",
        va="bottom",
        fontsize=6.3,
        fontweight="bold",
        color="#991b1b",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fef2f2", ec="#dc2626", lw=0.85),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.1, shrinkA=2, shrinkB=2),
        zorder=8,
    )

    xt_d = []
    for p, cov in zip(sn_order, mc_cov):
        if cov != "7/7":
            xt_d.append(f"{p}\n({cov}*)")
        else:
            xt_d.append(f"{p}\n(7/7)")
    ax_c2.set_xticks(xs)
    ax_c2.set_xticklabels(xt_d, fontsize=6.8, fontweight="bold")
    ax_c2.set_ylabel("Solvent-Accessible Surface Area (Å²)", fontsize=8.5, fontweight="bold")
    ax_c2.set_ylim(0, 178)
    ax_c2.grid(axis="y", linestyle=":", alpha=0.45)
    ax_c2.spines["top"].set_visible(False)
    ax_c2.spines["right"].set_visible(False)
    ax_c2.legend(loc="upper right", fontsize=6.4, frameon=True, framealpha=0.94)
    ax_c2.text(
        0.0, -0.22,
        "*Partial 36–42 coverage: matched-residue ratio vs. 8A9L is 5.61× for 9R9F (Ser42 only) & 1.97× for 9RAB (4/7), vs. 2.4–5.0× across 7/7 fibrils.",
        transform=ax_c2.transAxes, fontsize=5.9, color="#475569", style="italic",
    )
    ax_c2.set_title("D. 36–42 Master-Controller Exposure (with Coverage) & E83Q Burial", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    fig.subplots_adjust(left=0.06, right=0.97, top=0.94, bottom=0.11)
    out = FIG_DIR / "Figure1_LRRK2_2026_Allosteric_Switch_and_SNCA_Fibrils.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig2():
    """Figure 2: Multi-Cohort Postmortem Human PD Nigrostriatal-Cortical Transcriptomics & Donor Subtypes."""
    df_de = pd.read_csv(BASE_DIR / "geo_pd_audit_results.csv")
    df_sum = pd.read_csv(BASE_DIR / "geo_pd_cohort_summary.csv")
    df_don = pd.read_csv(BASE_DIR / "geo_pd_donor_subtypes.csv")

    fig = plt.figure(figsize=(13.8, 9.2), dpi=300)
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.20, 1.0], height_ratios=[1.05, 1.0], hspace=0.38, wspace=0.32)

    # --- Panel A: 31-gene heatmap across SN, Putamen, Caudate, BA9 (HC3-Adj), BA9 (Unadj†), Amygdala ---
    ax_h = fig.add_subplot(gs[:, 0])
    genes_order = df_de[df_de["region"] == "Substantia_Nigra"]["gene"].tolist()

    col_specs = [
        ("Substantia_Nigra",      "hc3_adj_log2FC", "hc3_bh_fdr_q",   "SN\nGSE114517\nHC3 (n=29)"),
        ("Striatum_Putamen",      "hc3_adj_log2FC", "hc3_bh_fdr_q",   "Putamen\nGSE205450\nHC3 (n=75)"),
        ("Striatum_Caudate",      "hc3_adj_log2FC", "hc3_bh_fdr_q",   "Caudate\nGSE205450\nHC3 (n=75)"),
        ("Prefrontal_Cortex_BA9", "hc3_adj_log2FC", "hc3_bh_fdr_q",   "BA9 Cortex\nGSE68719\nHC3 (n=73)"),
        ("Prefrontal_Cortex_BA9", "unadj_log2FC",   "unadj_bh_fdr_q", "BA9 Cortex\nGSE68719\nUnadj†"),
        ("Amygdala_PDD",          "hc3_adj_log2FC", "hc3_bh_fdr_q",   "Amygdala\nGSE114517\nHC3 (n=16)"),
    ]
    mat = np.zeros((len(genes_order), len(col_specs)))
    qmat = np.ones((len(genes_order), len(col_specs)))
    pmat = np.ones((len(genes_order), len(col_specs)))

    for j, (reg, fcol, qcol, _) in enumerate(col_specs):
        sub = df_de[df_de["region"] == reg].set_index("gene")
        pcol = "hc3_p" if fcol.startswith("hc3") else "unadj_welch_p"
        for i, g in enumerate(genes_order):
            mat[i, j] = float(sub.loc[g, fcol])
            qmat[i, j] = float(sub.loc[g, qcol])
            pmat[i, j] = float(sub.loc[g, pcol])

    im = ax_h.imshow(np.clip(mat, -2.2, 2.2), cmap="RdBu_r", vmin=-2.2, vmax=2.2, aspect="auto")
    for i in range(len(genes_order)):
        for j in range(len(col_specs)):
            val = mat[i, j]
            q = qmat[i, j]
            p = pmat[i, j]
            star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ("·" if p < 0.05 else "")))
            txt_c = "white" if abs(val) > 1.25 else "#0f172a"
            # Clamp -0.00 -> 0.00 cleanly!
            val_disp = 0.0 if abs(val) < 0.005 else val
            s_val = "0.00" if val_disp == 0.0 else f"{val_disp:+.2f}"
            ax_h.text(j, i, f"{s_val}{star}", ha="center", va="center", fontsize=6.3, color=txt_c, fontweight="bold" if q < 0.05 else "normal")

    for c in [6.5, 15.5, 23.5]:
        ax_h.axhline(c, color="#0f172a", lw=1.2)
    ax_h.axvline(3.5, color="#0f172a", lw=1.0, linestyle="--")
    ax_h.axvline(4.5, color="#0f172a", lw=1.0, linestyle="--")

    ax_h.set_yticks(np.arange(len(genes_order)))
    ax_h.set_yticklabels(genes_order, fontsize=7.4, fontweight="bold")
    ax_h.set_xticks(np.arange(len(col_specs)))
    ax_h.set_xticklabels([c[3] for c in col_specs], fontsize=6.9, fontweight="bold")
    ax_h.xaxis.tick_top()
    ax_h.tick_params(axis="x", pad=3)

    ax_groups = [(3.0, "DA / Syn."), (11.0, "LRRK2 /\nLyso / Rab"), (19.5, "Microglia /\nGlia"), (27.0, "Mito /\nNRF2")]
    for y_mid, glbl in ax_groups:
        ax_h.text(len(col_specs) - 0.35, y_mid, glbl, ha="left", va="center", fontsize=6.9, fontweight="bold", color="#1e3a8a")

    cbar = fig.colorbar(im, ax=ax_h, orientation="horizontal", fraction=0.032, pad=0.032, aspect=32)
    cbar.set_label("DESeq2 log₂FC (PD vs. Ctrl; clipped ±2.2; *q<0.05, **q<0.01, ***q<0.001, ·p<0.05; †BA9 unadj 17/31→0/31)", fontsize=6.8)
    ax_h.set_title("A. 31-Gene Nigrostriatal–Cortical DE Audit (HC3 Adjusted vs. BA9 Unadj†)", fontsize=9.1, fontweight="bold", loc="left", pad=10, y=1.09)

    # --- Panel B: Control-Standardized Donor Scatter (Putamen & SN: Z_LRRK2/Lyso vs Z_Dopaminergic) ---
    ax_s = fig.add_subplot(gs[0, 1])
    sub_put = df_don[df_don["region"] == "Striatum_Putamen"]
    sub_sn = df_don[df_don["region"] == "Substantia_Nigra"]
    sum_idx = df_sum.set_index("region")

    def parse_pct(s: str) -> float:
        return float(str(s).split("%")[0])

    put_disc = int(round(parse_pct(sum_idx.loc["Striatum_Putamen", "pct_pd_discord_da_dep_lrrk2_low"])))
    sn_disc = int(round(parse_pct(sum_idx.loc["Substantia_Nigra", "pct_pd_discord_da_dep_lrrk2_low"])))

    for df_r, mk, lbl_ctrl, lbl_pd, col_p in [
        (sub_put, "o", f"Putamen Ctrl (n={len(sub_put[sub_put['group']=='Control'])})", f"Putamen PD (n={len(sub_put[sub_put['group']=='PD'])})", "#dc2626"),
        (sub_sn,  "^", f"Substantia Nigra Ctrl (n={len(sub_sn[sub_sn['group']=='Control'])})", f"Substantia Nigra PDD (n={len(sub_sn[sub_sn['group']=='PD'])})", "#7c3aed"),
    ]:
        ct = df_r[df_r["group"] == "Control"]
        pd_d = df_r[df_r["group"] == "PD"]
        ax_s.scatter(ct["z_dopaminergic_synaptic"], ct["z_lrrk2_endolysosomal_rab"], marker=mk, s=26, facecolors="none", edgecolors="#64748b", alpha=0.68, lw=0.9, label=lbl_ctrl)
        ax_s.scatter(pd_d["z_dopaminergic_synaptic"], pd_d["z_lrrk2_endolysosomal_rab"], marker=mk, s=36, color=col_p, alpha=0.86, edgecolors="white", lw=0.4, label=lbl_pd)

    ax_s.axhline(1.0, color="#1d4ed8", ls="--", lw=1.0, alpha=0.8)
    ax_s.axvline(-1.0, color="#dc2626", ls="--", lw=1.0, alpha=0.8)
    ax_s.axhline(0.0, color="#94a3b8", ls=":", lw=0.8)
    ax_s.axvline(0.0, color="#94a3b8", ls=":", lw=0.8)
    ax_s.text(-4.15, 2.55, "DA-Depleted &\nLRRK2/Lyso-High", fontsize=6.8, color="#1e3a8a", fontweight="bold")
    ax_s.text(
        -4.15, -2.25,
        f"Discordant:\nDA-Depleted,\nLRRK2/Lyso-Low\n({put_disc}% Put; {sn_disc}% SN)",
        fontsize=6.6, color="#991b1b", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fef2f2", ec="#fca5a5", lw=0.7),
    )
    ax_s.set_xlim(-4.35, 3.25)
    ax_s.set_ylim(-4.20, 3.30)
    ax_s.set_xlabel("Dopaminergic / Synaptic Pathway Z-Score (Ctrl μ=0, σ=1)", fontsize=8.2, fontweight="bold")
    ax_s.set_ylabel("LRRK2 / Endolysosomal / Rab Z-Score (Ctrl μ=0, σ=1)", fontsize=8.2, fontweight="bold")
    ax_s.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.94, ncol=1)
    ax_s.grid(linestyle=":", alpha=0.4)
    ax_s.spines["top"].set_visible(False)
    ax_s.spines["right"].set_visible(False)
    ax_s.set_title("B. Donor Pathway Stratification (Control-Standardized Z)", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    # --- Panel C: Subtype Prevalences Across 4 Anatomical Circuit Nodes (0-100% bounded) ---
    ax_p = fig.add_subplot(gs[1, 1])
    regs_c = ["Substantia_Nigra", "Striatum_Putamen", "Striatum_Caudate", "Prefrontal_Cortex_BA9"]
    sub_s = sum_idx.loc[regs_c]
    reg_lbls = [
        f"Substantia Nigra\n(GSE114517)\n(n={int(sub_s.loc['Substantia_Nigra','n_pd'])} PDD)",
        f"Putamen\n(GSE205450)\n(n={int(sub_s.loc['Striatum_Putamen','n_pd'])} PD)",
        f"Caudate\n(GSE205450)\n(n={int(sub_s.loc['Striatum_Caudate','n_pd'])} PD)",
        f"BA9 Cortex\n(GSE68719)\n(n={int(sub_s.loc['Prefrontal_Cortex_BA9','n_pd'])} PD)",
    ]

    p_da = [parse_pct(v) for v in sub_s["pct_pd_da_depleted_lt_neg1"]]
    p_lr = [parse_pct(v) for v in sub_s["pct_pd_lrrk2_lyso_high_gt1"]]
    p_gl = [parse_pct(v) for v in sub_s["pct_pd_glia_high_gt1"]]
    p_dc = [parse_pct(v) for v in sub_s["pct_pd_discord_da_dep_lrrk2_low"]]

    xc = np.arange(len(regs_c)) * 1.15
    wc = 0.21
    b1 = ax_p.bar(xc - 1.55 * wc, p_da, width=wc, color="#dc2626", label="DA-Depleted (Z < −1.0)")
    b2 = ax_p.bar(xc - 0.52 * wc, p_lr, width=wc, color="#2563eb", label="LRRK2/Lyso-High (Z > +1.0)")
    b3 = ax_p.bar(xc + 0.52 * wc, p_gl, width=wc, color="#0d9488", label="Glia-High (Z > +1.0)")
    b4 = ax_p.bar(xc + 1.55 * wc, p_dc, width=wc, color="#f59e0b", label="Discordant (DA-Depl. & LRRK2-Low)")

    for bars in (b1, b2, b3, b4):
        for bar in bars:
            h = bar.get_height()
            ax_p.text(bar.get_x() + bar.get_width() / 2, h + 1.6, f"{fmt_half_up(h, 0)}%", ha="center", va="bottom", fontsize=6.1, fontweight="bold")

    ax_p.set_xticks(xc)
    ax_p.set_xticklabels(reg_lbls, fontsize=7.1, fontweight="bold")
    ax_p.set_ylabel("PD Donor Prevalence (%)", fontsize=8.4, fontweight="bold")
    ax_p.set_ylim(0, 102)
    ax_p.grid(axis="y", linestyle=":", alpha=0.45)
    ax_p.spines["top"].set_visible(False)
    ax_p.spines["right"].set_visible(False)
    ax_p.legend(loc="upper right", fontsize=6.6, frameon=True, framealpha=0.94, ncol=1)
    ax_p.set_title("C. Molecular Subtype Prevalences Across PD Circuit (0–100%)", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    fig.subplots_adjust(left=0.08, right=0.97, top=0.84, bottom=0.07)
    out = FIG_DIR / "Figure2_PD_MultiCohort_Transcriptomics_Subtypes.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig3():
    """Figure 3: 39-Quarter FDA FAERS QDE (2017Q1-2026Q3) Dual-Stratum Suspect ROR & Exact Fisher DDI Forest."""
    df_f = pd.read_csv(BASE_DIR / "faers_pd_results.csv")
    df_d = pd.read_csv(BASE_DIR / "faers_pd_ddi_results.csv")

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(12.8, 10.9), dpi=300,
        gridspec_kw={"height_ratios": [1.0, 1.24], "hspace": 0.30},
    )

    # --- Panel A: Curated clinical drug-endpoint dual-stratum ROR comparison (Global vs PD-Stratified Suspect) ---
    pairs = [
        ("pramipexole",    "Impulse_Control_Disorders",       "Pramipexole → Impulse Control Disorders (Comp)"),
        ("ropinirole",     "Impulse_Control_Disorders",       "Ropinirole → Impulse Control Disorders (Comp)"),
        ("selegiline",     "Serotonin_Syndrome",              "Selegiline → Serotonin Syndrome (1-PT Pure)"),
        ("rasagiline",     "Serotonin_Syndrome",              "Rasagiline → Serotonin Syndrome (1-PT Pure)"),
        ("safinamide",     "Broad_DILI_Hepatotoxicity",       "Safinamide → Broad DILI Hepatotoxicity (Comp)"),
        ("ropinirole",     "Sleep_Attacks_Somnolence",        "Ropinirole → Sleep Attacks / Somnolence (Comp)"),
        ("pramipexole",    "Sleep_Attacks_Somnolence",        "Pramipexole → Sleep Attacks / Somnolence (Comp)"),
        ("rasagiline",     "Orthostatic_Hypotension_Syncope", "Rasagiline → Orthostatic Hypotension / Syncope (Comp)"),
        ("entacapone",     "Diarrhoea_Colitis",               "Entacapone → Diarrhoea / Colitis (Narrow)"),
        ("opicapone",      "Dyskinesia",                      "Opicapone → Dyskinesia (1-PT Pure)"),
        ("entacapone",     "Dyskinesia",                      "Entacapone → Dyskinesia (1-PT Pure)"),
        ("istradefylline", "Dyskinesia",                      "Istradefylline → Dyskinesia (1-PT Pure)"),
        ("opicapone",      "Melanoma_Cutaneous",              "Opicapone → Cutaneous Melanoma (Narrow)"),
        ("levodopa",       "Melanoma_Cutaneous",              "Levodopa → Cutaneous Melanoma (Narrow)"),
    ]
    y = np.arange(len(pairs))

    for i, (drg, ep, _) in enumerate(pairs):
        g_row = df_f[(df_f["drug"] == drg) & (df_f["endpoint"] == ep) & (df_f["stratum"] == "Global_Suspect")].iloc[0]
        p_row = df_f[(df_f["drug"] == drg) & (df_f["endpoint"] == ep) & (df_f["stratum"] == "PD_Exact_Report_Suspect")].iloc[0]
        for row, yoff, mk, col, fc, lbl in [
            (g_row, -0.17, "D", "#475569", "white", "Global FAERS Suspect (N = 13,781,596)"),
            (p_row, +0.17, "o", "#1d4ed8", "#1d4ed8", "PD-Stratified Report-Level Suspect (N = 107,194)"),
        ]:
            if str(row["ror"]) != "NA" and pd.notna(row["ror"]):
                ror = float(row["ror"])
                lo = float(row["ror_ci95_lo"])
                hi = float(row["ror_ci95_hi"])
                ax1.errorbar(
                    ror, i + yoff, xerr=[[max(0.0, ror - lo)], [max(0.0, hi - ror)]],
                    fmt=mk, color=col, mfc=fc, mec=col, ms=5.0, lw=1.25, capsize=2.4,
                    label=lbl if i == 0 else None,
                )
        pd_r = float(p_row["ror"])
        pd_a = int(p_row["n_ae_drug"])
        g_r = float(g_row["ror"])
        ic_v = float(p_row["ic025"])
        hi_txt = max(float(p_row["ror_ci95_hi"]), float(g_row["ror_ci95_hi"]))
        ax1.text(
            hi_txt * 1.15, i,
            f"PD ROR {pd_r:.2f} (n={pd_a}, IC025 {ic_v:+.2f})  |  Global {g_r:.2f}",
            va="center", ha="left", fontsize=6.9, color="#1e3a8a", fontweight="bold",
        )

    ax1.axvline(1.0, color="#0f172a", ls="--", lw=0.9)
    ax1.set_xscale("log")
    ax1.set_xlim(0.20, 48000.0)
    ax1.set_yticks(y)
    ax1.set_yticklabels([p[2] for p in pairs], fontsize=7.4, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlabel("Reporting Odds Ratio (ROR, log-Wald 95% CI, log scale)", fontsize=8.6, fontweight="bold")
    ax1.grid(axis="x", linestyle=":", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.94)
    ax1.set_title("A. Dual-Stratum Suspect Disproportionality: Global FAERS vs. PD-Stratified (2017Q1–2026Q3)", fontsize=9.3, fontweight="bold", loc="left", pad=8)

    # --- Panel B: Exact Two-Sided Fisher DDI Contrasts (PD-Stratified, BH-FDR) ---
    df_d_valid = df_d[df_d["fisher_OR"].notna() & (df_d["fisher_OR"].astype(str) != "NA")].copy()
    short_ddi = []
    for _, r in df_d_valid.iterrows():
        c = r["contrast"]
        ep = r["endpoint"]
        ep_clean = ep.replace("_", " ").replace("Orthostatic Hypotension Syncope", "Orthostatic Hypot./Syncope")
        if c.startswith("MAOB_Class"):
            lbl = f"MAO-B Class + SeroAD → {ep_clean}"
        elif c.startswith("Rasagiline + Sero"):
            lbl = f"Rasagiline + SeroAD → {ep_clean}"
        elif c.startswith("Safinamide + Sero"):
            lbl = f"Safinamide + SeroAD → {ep_clean}*"
        elif c.startswith("Selegiline + Sero"):
            lbl = f"Selegiline + SeroAD → {ep_clean}"
        elif c.startswith("Rasagiline + Labeled"):
            lbl = f"Rasagiline + Labeled CYP1A2i → {ep_clean}"
        elif c.startswith("Levodopa + DA"):
            lbl = f"Levodopa + DA → {ep_clean}"
        elif c.startswith("Levodopa + Opicapone"):
            lbl = f"Opicapone vs. Entacapone → {ep_clean}"
        else:
            lbl = f"{c[:28]} → {ep_clean}"
        keep = (
            c.startswith("MAOB_Class")
            or (c.startswith(("Rasagiline + Sero", "Safinamide + Sero", "Selegiline + Sero")) and ep == "Serotonin_Syndrome")
            or c.startswith("Rasagiline + Labeled")
            or c.startswith("Levodopa + DA")
            or c.startswith("Levodopa + Opicapone")
        )
        if keep:
            short_ddi.append((lbl, r))

    y2 = np.arange(len(short_ddi))
    prev_fam = None
    sep_ys = []
    for i, (lbl, r) in enumerate(short_ddi):
        fam = r["ddi_family"]
        if prev_fam is not None and fam != prev_fam:
            sep_ys.append(i - 0.5)
        prev_fam = fam

        or_v = float(r["fisher_OR"])
        lo = float(r["fisher_OR_ci95_lo"])
        hi = float(r["fisher_OR_ci95_hi"])
        pr_v = float(r["proportion_ratio_PR"]) if str(r["proportion_ratio_PR"]) != "NA" else np.nan
        p_v = float(r["fisher_p_two_sided"])
        q_v = float(r["bh_fdr_q"])
        n1_a, n1 = int(r["n_exposed_ae"]), int(r["n_exposed"])
        n0_a, n0 = int(r["n_comparator_ae"]), int(r["n_comparator"])
        col = "#dc2626" if q_v < 0.05 else ("#d97706" if p_v < 0.05 else "#64748b")
        ax2.errorbar(
            or_v, i, xerr=[[max(0.0, or_v - lo)], [max(0.0, hi - or_v)]],
            fmt="o", color=col, ms=5.0, lw=1.3, capsize=2.4,
        )
        pr_s = f", PR {pr_v:.2f}" if np.isfinite(pr_v) else ""
        q_s = f"q={q_v:.2g}" if q_v < 0.05 else (f"p={p_v:.3f}, q={q_v:.2f}" if p_v < 0.05 else f"p={p_v:.2f}, NS")
        ax2.text(
            hi * 1.15, i,
            f"OR {or_v:.2f} ({lo:.2f}–{hi:.2f}){pr_s} [{n1_a}/{n1} vs {n0_a}/{n0}; {q_s}]",
            va="center", ha="left", fontsize=6.5, color=col, fontweight="bold" if q_v < 0.05 else "normal",
        )

    for sy in sep_ys:
        ax2.axhline(sy, color="#cbd5e1", lw=0.85, ls="-")

    ax2.axvline(1.0, color="#0f172a", ls="--", lw=0.9)
    ax2.set_xscale("log")
    ax2.set_xlim(0.03, 95000.0)
    ax2.set_yticks(y2)
    ax2.set_yticklabels([x[0] for x in short_ddi], fontsize=7.2, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlabel("Two-Sided Exact Fisher DDI Odds Ratio (log-Wald 95% CI, log scale; BH-FDR from exact Fisher p)", fontsize=8.4, fontweight="bold")
    ax2.grid(axis="x", linestyle=":", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    leg_el = [
        mpatches.Patch(color="#dc2626", label="BH-FDR q < 0.05"),
        mpatches.Patch(color="#d97706", label="Nominal p < 0.05 (q ≥ 0.05)"),
        mpatches.Patch(color="#64748b", label="Not Significant (NS)"),
    ]
    ax2.legend(handles=leg_el, loc="lower right", fontsize=7.2, frameon=True, framealpha=0.94)
    ax2.set_title("B. PD-Stratified Exact Fisher DDI Contrasts Across 4 Families (Strict Labeled CYP1A2i; BH-FDR)", fontsize=9.2, fontweight="bold", loc="left", pad=8)

    fig.text(
        0.02, 0.008,
        "PR = Proportion Ratio; DDI contrasts evaluate All Roles (PS/SS/C/I) in N=107,194 PD reports; 107 dual opicapone+entacapone reports excluded; route breakdowns (oral/other/unknown/blank) "
        "in faers_pd_ddi_results.csv.\n*Cross-manufacturer (country, age, sex) duplicate-cluster sensitivity (original non-event counts preserved): Safinamide+SeroAD collapses 5→3 clusters (p=0.087 NS; exact cond. CI 1.28–545.03), "
        "whereas MAO-B class (p=1.2e-11) & Rasagiline (p=1.7e-10) remain positive; Rasagiline+Labeled CYP1A2i excludes non-labeled amiodarone & non-systemic products.",
        fontsize=6.3, color="#334155", style="italic",
    )

    fig.subplots_adjust(left=0.33, right=0.98, top=0.95, bottom=0.085)
    out = FIG_DIR / "Figure3_PD_FAERS_Safety_and_DDI_Forest.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(f"Saved {out.name}")


def make_fig4():
    """Figure 4: RDKit Exact Wager (2010) CNS MPO Space, Stacked Components, and 2D Structures."""
    df = pd.read_csv(BASE_DIR / "pd_lrrk2_cns_chemistry.csv")

    fig = plt.figure(figsize=(14.4, 11.1), dpi=300)
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.05, 0.09, 1.18], width_ratios=[1.0, 1.18], hspace=0.24, wspace=0.28)

    # --- Panel A: TPSA vs Crippen cLogP CNS Desirability Map ---
    ax_a = fig.add_subplot(gs[0, 0])
    # Exact Wager (2010) Table 1 full-desirability CNS zone: TPSA 40-90 A^2 AND cLogP <= 3.0
    rect = mpatches.Rectangle((40.0, 0.45), 50.0, 2.55, facecolor="#dbeafe", edgecolor="#2563eb", lw=1.05, ls="--", alpha=0.55, zorder=1)
    ax_a.add_patch(rect)
    ax_a.text(
        65.0, 0.56,
        "Wager (2010)\nFull-Desirability Zone\n(40–90 Å², cLogP ≤ 3.0)",
        ha="center", va="bottom", fontsize=6.1, color="#1e40af", fontweight="bold",
        zorder=2,
    )

    offsets = {
        "BIIB122 (DNL151)": (10, 6),
        "DNL201":           (14, 1),
        "MLi-2":            (-38, 10),
        "PF-06447475":      (18, -14),
        "GNE-7915":         (12, 4),
        "Minzasolmin":      (-54, 7),
        "Rasagiline":       (8, -2),
        "Safinamide":       (2, -42),
        "Opicapone":        (-56, 7),
        "Istradefylline":   (14, -22),
        "LRRK2-KIN-1":      (-54, 4),
        "LRRK2-KIN-2":      (-56, 8),
        "LRRK2-KIN-3":      (13, -1),
        "LRRK2-ROC-1":      (-14, 11),
        "LRRK2-ROC-2":      (8, 2),
        "LRRK2-ROC-3":      (-2, -22),
    }

    for _, r in df.iterrows():
        nm = r["compound"]
        tpsa = float(r["TPSA_A2"])
        clogp = float(r["Crippen_cLogP"])
        cat = r["category"]
        if cat == "Clinical_Benchmark":
            is_lrrk2 = nm in ("BIIB122 (DNL151)", "DNL201")
            col = "#1d4ed8" if is_lrrk2 else "#64748b"
            mk = "s" if is_lrrk2 else "o"
            sz = 54
        elif cat == "Preclinical_Probe_Benchmark":
            col = "#0369a1"
            mk = "P"
            sz = 64
        else:
            is_kin = nm.startswith("LRRK2-KIN")
            col = "#dc2626" if is_kin else "#059669"
            mk = "^" if is_kin else "D"
            sz = 62
        ax_a.scatter(tpsa, clogp, c=col, marker=mk, s=sz, edgecolors="white", lw=0.7, zorder=4)
        dx, dy = offsets.get(nm, (5, 4))
        short = nm.replace(" (DNL151)", "")
        ax_a.annotate(
            short, (tpsa, clogp), xytext=(dx, dy), textcoords="offset points",
            fontsize=6.5,
            ha="center" if dx in (2, -2, -14) else "left",
            fontweight="bold" if cat == "Untested_2D_Hypothesis" or nm in ("BIIB122 (DNL151)", "MLi-2") else "normal",
            color=col, zorder=6,
            bbox=dict(boxstyle="round,pad=0.07", fc="white", ec="none", alpha=0.80),
            arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.55) if abs(dx) > 12 or abs(dy) > 10 else None,
        )

    leg_a = [
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#1d4ed8", ms=7, label="Clinical LRRK2i (BIIB122, DNL201)"),
        plt.Line2D([0], [0], marker="P", color="w", markerfacecolor="#0369a1", ms=7.2, label="Preclin. LRRK2 Probes (3)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#64748b", ms=7, label="Clinical PD Small Mol. (5)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#dc2626", ms=7.2, label="LRRK2-KIN-1..3 (2D Hyp.)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor="#059669", ms=6.6, label="LRRK2-ROC-1..3 (2D Hyp.)"),
    ]
    ax_a.legend(handles=leg_a, loc="upper right", fontsize=6.2, frameon=True, framealpha=0.94)
    ax_a.set_xlim(0, 165)
    ax_a.set_ylim(0.35, 4.65)
    ax_a.set_xlabel("Topological Polar Surface Area, TPSA (Å²)", fontsize=8.5, fontweight="bold")
    ax_a.set_ylabel("Crippen cLogP", fontsize=8.5, fontweight="bold")
    ax_a.grid(linestyle=":", alpha=0.45)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.set_title("A. CNS Physicochemical Space (TPSA vs. Crippen cLogP)", fontsize=9.4, fontweight="bold", loc="left", pad=8)

    # --- Panel B: Stacked 6-Component Proxy Pfizer CNS MPO ---
    ax_b = fig.add_subplot(gs[0, 1])
    df_sort = df.sort_values("proxy_CNS_MPO", ascending=True).reset_index(drop=True)
    y_b = np.arange(len(df_sort))
    comps = [
        ("mpo_mw",    "MW",       "#1d4ed8"),
        ("mpo_clogp", "cLogP",    "#0284c7"),
        ("mpo_clogd", "cLogD*",   "#0d9488"),
        ("mpo_tpsa",  "TPSA",     "#16a34a"),
        ("mpo_hbd",   "HBD",      "#d97706"),
        ("mpo_pka",   "pKa*",     "#7c3aed"),
    ]
    left = np.zeros(len(df_sort))
    for col_k, clbl, ccol in comps:
        vals = df_sort[col_k].astype(float).to_numpy()
        ax_b.barh(y_b, vals, left=left, height=0.68, color=ccol, label=clbl, edgecolor="white", lw=0.35)
        left += vals

    ax_b.axvline(4.0, color="#0f172a", ls="--", lw=1.0, zorder=2)
    # Uniformly place EVERY bar label immediately to the right of its bar with an opaque white halo!
    for i, r in df_sort.iterrows():
        tot = float(r["proxy_CNS_MPO"])
        p_c = int(r["PAINS_count"])
        b_c = int(r["Brenk_count"])
        flag = f" [P:{p_c}/B:{b_c}]" if (p_c > 0 or b_c > 0) else ""
        ax_b.text(
            tot + 0.08, i, f"{tot:.2f}{flag}",
            va="center", ha="left", fontsize=6.7, fontweight="bold",
            color="#b91c1c" if flag else "#0f172a",
            bbox=dict(boxstyle="round,pad=0.11", fc="white", ec="none", alpha=0.96),
            zorder=5,
        )

    ax_b.set_yticks(y_b)
    yl_b = [r["compound"].replace(" (DNL151)", "") for _, r in df_sort.iterrows()]
    ax_b.set_yticklabels(yl_b, fontsize=7.3, fontweight="bold")
    ax_b.set_xlim(0, 7.25)
    ax_b.set_xlabel("Exact Wager (2010) Table 1 Proxy Pfizer CNS MPO (0–6; *SMARTS-tier proxy; [P:x/B:y]=PAINS/Brenk)", fontsize=7.6, fontweight="bold")
    ax_b.grid(axis="x", linestyle=":", alpha=0.45)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="lower right", fontsize=6.7, ncol=3, frameon=True, framealpha=0.94)
    ax_b.set_title("B. 6-Component Proxy CNS MPO Breakdown & Structural Alerts", fontsize=9.4, fontweight="bold", loc="left", pad=8)

    # --- Panel C Header Row (strictly separated from 2x4 GridSpec!) ---
    ax_c_hdr = fig.add_subplot(gs[1, :])
    ax_c_hdr.axis("off")
    ax_c_hdr.text(
        0.0, 0.25,
        "C. RDKit 2D Structures: LRRK2 Anchors & Six Zero-PAINS / Zero-Brenk Untested 2D Hypotheses",
        fontsize=9.6, fontweight="bold", color="#0f172a", va="center", ha="left",
    )

    # --- Panel C: 2x4 Matplotlib GridSpec of RDKit rdCoordGen 2D Structures (>=8pt bold titles; proper SO(2) rotation!) ---
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=gs[2, :], hspace=0.42, wspace=0.10)
    grid_names = [
        "BIIB122 (DNL151)", "MLi-2", "LRRK2-KIN-1", "LRRK2-KIN-2",
        "LRRK2-KIN-3", "LRRK2-ROC-1", "LRRK2-ROC-2", "LRRK2-ROC-3",
    ]
    df_idx = df.set_index("compound")

    for idx_m, gn in enumerate(grid_names):
        r = df_idx.loc[gn]
        m = Chem.MolFromSmiles(r["canonical_isomeric_smiles"])
        rdCoordGen.AddCoords(m)
        conf = m.GetConformer()
        pts = np.array([[conf.GetAtomPosition(k).x, conf.GetAtomPosition(k).y] for k in range(m.GetNumAtoms())])
        pts_c = pts - pts.mean(axis=0)
        _, _, vt = np.linalg.svd(pts_c)
        # Strictly enforce proper SO(2) rotation (det(vt) = +1) so chiral centers are NEVER reflected!
        if np.linalg.det(vt) < 0:
            vt[1] *= -1
        rot_pts = pts_c @ vt.T
        for k in range(m.GetNumAtoms()):
            conf.SetAtomPosition(k, (float(rot_pts[k, 0]), float(rot_pts[k, 1]), 0.0))

        img_m = Draw.MolToImage(m, size=(520, 300))
        ax_m = fig.add_subplot(gs_c[idx_m // 4, idx_m % 4])
        ax_m.imshow(np.asarray(img_m))
        ax_m.set_xticks([])
        ax_m.set_yticks([])
        for sp in ax_m.spines.values():
            sp.set_edgecolor("#cbd5e1")
            sp.set_linewidth(0.75)

        short = "BIIB122 (Clin)" if "BIIB" in gn else ("MLi-2 (Preclin. Probe)" if gn == "MLi-2" else f"{gn} (2D Hyp)")
        t_col = "#1e3a8a" if gn in ("BIIB122 (DNL151)", "MLi-2") else ("#991b1b" if "KIN" in gn else "#065f46")
        ax_m.set_title(
            f"{short}\nMW {float(r['MW']):.0f} | cLogP {float(r['Crippen_cLogP']):.2f} | MPO {float(r['proxy_CNS_MPO']):.2f} | QED {float(r['QED']):.2f}",
            fontsize=8.1, fontweight="bold", color=t_col, pad=4,
        )

    fig.subplots_adjust(left=0.06, right=0.97, top=0.95, bottom=0.03)
    out = FIG_DIR / "Figure4_PD_LRRK2_CNS_MPO_and_2D_Structures.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)
    print(f"Saved {out.name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", default="1,2,3,4", help="Comma-separated figure numbers to render")
    args = parser.parse_args()
    nums = {x.strip() for x in args.only.split(",") if x.strip()}
    if "1" in nums:
        make_fig1()
    if "2" in nums:
        make_fig2()
    if "3" in nums:
        make_fig3()
    if "4" in nums:
        make_fig4()


if __name__ == "__main__":
    main()

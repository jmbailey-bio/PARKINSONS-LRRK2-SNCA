"""Module 2: Multi-Cohort Postmortem Human Parkinson's Disease Brain Transcriptomics across
the Complete Nigrostriatal-Cortical Circuit (Substantia Nigra, Striatum Caudate/Putamen,
Prefrontal Cortex BA9, plus Limbic/Cortical PDD Comparators).

Three Public Cohorts (n = 286 Regional RNA-Seq Profiles Across 185 Within-Study Donors;
no cross-study donor key is available to exclude potential donor overlap across US brain banks):
  1. GSE68719 (Dumitriu et al., BMC Med Genomics 2016, PMID:26793951):
     Prefrontal Cortex BA9, n = 73 (29 PD vs 44 Controls, all male; Banner Sun Health /
     Harvard-McLean / West LA VA), NCBI GRCh38.p13 raw counts; covariates: age at death, PMI, RIN.
  2. GSE114517 (Simchovitz et al., Aging Cell 2020, PMID:32080970; Netherlands Brain Bank):
     37 within-study donors across 63 NCBI GRCh38.p13 counted profiles (per PMC7059180 Table S1:
     17 single-region, 14 two-region, 6 three-region; 7/23 Amygdala and 5/23 MTG series-matrix
     samples are absent from the 63-column NCBI count matrix): Substantia Nigra primary cohort
     (n = 29: 17 PD+Dementia vs 12 Non-Demented Controls), Amygdala (n = 16), and Medial Temporal
     Gyrus (n = 18); GEO series-matrix covariates: age, sex, RIN (PMI omitted from GEO series
     matrix; PMC7059180 Table S1 PMI sensitivity documented in manuscript).
  3. GSE205450 (Irmady et al., Nat Commun 2023, PMID:37407548; NIH NeuroBioBank):
     Striatum (paired Caudate n = 75 and Putamen n = 75 across 75 unique donors: 35 PD / 40 Ctrl
     in each region after reconciling GEO series-matrix typo GSM6212998 [2634_PD_PUT, patient
     PD_10, age at disease onset 68, confirmed PD in paired Caudate GSM6212997 and PMC10322907
     Supplementary Data S1]; analyzed separately per region so n = 1 sample per donor), full
     author raw count matrix (25,186 genes); covariates: age at death, sex, PMI, RIN.

Methodological rigor:
  - Exact default DESeq2 median-of-ratios size-factor normalization using strictly positive
    ubiquitous genes across all samples in each anatomical cohort.
  - HC3-robust OLS covariate-adjusted differential expression + unadjusted Welch sensitivity
    with Benjamini-Hochberg FDR across all 31 canonical PD mechanistic genes.
  - Covariate-residualized, strictly Control-standardized composite pathway Z-scores
    (programmatically asserted: Control mean = 0.0 +/- 1e-9, Control SD = 1.0 +/- 1e-6)
    across four PD axes: Dopaminergic_Synaptic, LRRK2_Endolysosomal_Rab,
    Microglial_Neuroinflammation, and Mitochondrial_Oxidative.
  - Live ClinicalTrials.gov v2 API verification of 2024-2026 disease-modifying PD trials
    (NCT05348785 LUMA, NCT05418673 LIGHTHOUSE, NCT04658186 ORCHESTRA, NCT04777331 PADOVA,
    NCT07174310 PARAISO).

Exports:
  - geo_pd_audit_results.csv
  - geo_pd_cohort_summary.csv
  - geo_pd_donor_subtypes.csv
  - pd_clinical_trials_2026.csv
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import requests
import statsmodels.api as sm
from scipy.stats import spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "geo"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

URLS = {
    "GSE68719_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68719/matrix/GSE68719_series_matrix.txt.gz",
    "GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz": "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE68719&format=file&file=GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "GSE114517_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114517/matrix/GSE114517_series_matrix.txt.gz",
    "GSE114517_raw_counts_GRCh38.p13_NCBI.tsv.gz": "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE114517&format=file&file=GSE114517_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "GSE205450_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205450/matrix/GSE205450_series_matrix.txt.gz",
    "GSE205450_counts.table.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205450/suppl/GSE205450_counts.table.txt.gz",
    "ACEL-19-e13115-s002.xlsx": "https://pmc-oa-opendata.s3.amazonaws.com/PMC7059180.1/ACEL-19-e13115-s002.xlsx",
}

# 31-gene PD mechanistic panel across 4 axes: (canonical_symbol, entrez_id, gse205450_symbol, axis)
PANEL_GENES: List[Tuple[str, str, str, str]] = [
    # Axis 1: Dopaminergic & Synaptic Integrity
    ("TH",       "7054",   "TH",       "Dopaminergic_Synaptic"),
    ("SLC6A3",   "6531",   "SLC6A3",   "Dopaminergic_Synaptic"),
    ("DDC",      "1644",   "DDC",      "Dopaminergic_Synaptic"),
    ("NR4A2",    "4929",   "NR4A2",    "Dopaminergic_Synaptic"),
    ("SLC18A2",  "6571",   "SLC18A2",  "Dopaminergic_Synaptic"),
    ("SNCA",     "6622",   "SNCA",     "Dopaminergic_Synaptic"),
    ("SYN1",     "6853",   "SYN1",     "Dopaminergic_Synaptic"),
    # Axis 2: LRRK2 / Endolysosomal / Rab Signaling
    ("LRRK2",    "120892", "LRRK2",    "LRRK2_Endolysosomal_Rab"),
    ("GBA1",     "2629",   "GBA",      "LRRK2_Endolysosomal_Rab"),
    ("RAB10",    "10890",  "RAB10",    "LRRK2_Endolysosomal_Rab"),
    ("RAB8A",    "4218",   "RAB8A",    "LRRK2_Endolysosomal_Rab"),
    ("RAB29",    "8934",   "RAB29",    "LRRK2_Endolysosomal_Rab"),
    ("VPS35",    "55737",  "VPS35",    "LRRK2_Endolysosomal_Rab"),
    ("LAMP1",    "3916",   "LAMP1",    "LRRK2_Endolysosomal_Rab"),
    ("CTSD",     "1509",   "CTSD",     "LRRK2_Endolysosomal_Rab"),
    ("GPNMB",    "10457",  "GPNMB",    "LRRK2_Endolysosomal_Rab"),
    # Axis 3: Microglial & Neuroinflammatory Activation
    ("TREM2",    "54209",  "TREM2",    "Microglial_Neuroinflammation"),
    ("TYROBP",   "7305",   "TYROBP",   "Microglial_Neuroinflammation"),
    ("CD68",     "968",    "CD68",     "Microglial_Neuroinflammation"),
    ("AIF1",     "199",    "AIF1",     "Microglial_Neuroinflammation"),
    ("C1QA",     "712",    "C1QA",     "Microglial_Neuroinflammation"),
    ("C1QB",     "713",    "C1QB",     "Microglial_Neuroinflammation"),
    ("HLA-DRA",  "3122",   "HLA-DRA",  "Microglial_Neuroinflammation"),
    ("P2RY12",   "64805",  "P2RY12",   "Microglial_Neuroinflammation"),
    # Axis 4: Mitochondrial Quality Control & Oxidative Stress
    ("PINK1",    "65018",  "PINK1",    "Mitochondrial_Oxidative"),
    ("PRKN",     "5071",   "PRKN",     "Mitochondrial_Oxidative"),
    ("PARK7",    "11315",  "PARK7",    "Mitochondrial_Oxidative"),
    ("PPARGC1A", "10891",  "PPARGC1A", "Mitochondrial_Oxidative"),
    ("NFE2L2",   "4780",   "NFE2L2",   "Mitochondrial_Oxidative"),
    ("HMOX1",    "3162",   "HMOX1",    "Mitochondrial_Oxidative"),
    ("SOD2",     "6648",   "SOD2",     "Mitochondrial_Oxidative"),
]

AXES = [
    "Dopaminergic_Synaptic",
    "LRRK2_Endolysosomal_Rab",
    "Microglial_Neuroinflammation",
    "Mitochondrial_Oxidative",
]
AXIS_GENES = {ax: [g[0] for g in PANEL_GENES if g[3] == ax] for ax in AXES}


def ensure_file(fn: str) -> Path:
    fp = CACHE_DIR / fn
    if not fp.exists():
        print(f"  Downloading {fn}...")
        r = requests.get(URLS[fn], timeout=180, stream=True)
        r.raise_for_status()
        with fp.open("wb") as fh:
            for chunk in r.iter_content(1024 * 1024):
                fh.write(chunk)
    return fp


def parse_series_matrix(fp: Path) -> pd.DataFrame:
    txt = gzip.decompress(fp.read_bytes()).decode("utf-8", errors="replace")
    rows: Dict[str, List[str]] = {}
    chars: List[List[str]] = []
    for ln in txt.splitlines():
        if ln.startswith("!Sample_geo_accession"):
            rows["gsm"] = [x.strip('"') for x in ln.split("\t")[1:]]
        elif ln.startswith("!Sample_title"):
            rows["title"] = [x.strip('"') for x in ln.split("\t")[1:]]
        elif ln.startswith("!Sample_source_name_ch1"):
            rows["source"] = [x.strip('"') for x in ln.split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip('"') for x in ln.split("\t")[1:]])
        elif ln.startswith("!series_matrix_table_begin"):
            break
    n = len(rows["gsm"])
    recs = []
    for i in range(n):
        d: Dict[str, str] = {
            "gsm": rows["gsm"][i],
            "title": rows["title"][i],
            "source": rows["source"][i],
        }
        for ch in chars:
            val = ch[i] if i < len(ch) else ""
            if ":" in val:
                k, v = val.rsplit(":", 1)
                kl = k.strip().lower()
                if kl not in d or not d[kl]:
                    d[kl] = v.strip()
        recs.append(d)
    return pd.DataFrame(recs)


def to_float_or_nan(val) -> float:
    try:
        s = str(val).strip()
        if s == "" or s.upper() in ("NA", "N/A", "UK", "CTRL", "NONE", "NAN"):
            return float("nan")
        return float(s)
    except Exception:
        return float("nan")


def deseq2_median_of_ratios(counts_df: pd.DataFrame) -> Tuple[pd.DataFrame, int]:
    """Exact default DESeq2 median-of-ratios size-factor normalization
    (strictly positive genes across all samples -> geometric mean -> median ratio -> log2(norm + 1))."""
    arr = counts_df.to_numpy(dtype=np.float64)
    pos_mask = np.all(arr > 0.0, axis=1)
    n_pos = int(pos_mask.sum())
    assert n_pos >= 1000, f"Too few strictly positive genes ({n_pos}) for DESeq2 size factors"
    log_pos = np.log(arr[pos_mask, :])
    log_geo = log_pos.mean(axis=1, keepdims=True)
    log_ratios = log_pos - log_geo
    size_factors = np.exp(np.median(log_ratios, axis=0))
    assert np.all(np.isfinite(size_factors)) and np.all(size_factors > 0), "Invalid DESeq2 size factors"
    norm = arr / size_factors[None, :]
    log2_norm = np.log2(norm + 1.0)
    return pd.DataFrame(log2_norm, index=counts_df.index, columns=counts_df.columns), n_pos


def run_cohort_region(
    cohort_id: str,
    region_label: str,
    pmid: str,
    brain_bank: str,
    raw_counts: pd.DataFrame,
    meta: pd.DataFrame,
    id_col_in_counts: str,
    panel_key_type: str,
    cov_cols: List[str],
) -> Tuple[List[dict], dict, List[dict]]:
    """Run exact DESeq2 normalization, HC3-robust covariate-adjusted OLS, unadjusted Welch
    sensitivity, and Control-standardized pathway Z-scores on one anatomical region."""
    sample_ids = [s for s in meta[id_col_in_counts].tolist() if s in raw_counts.columns]
    meta_sub = meta[meta[id_col_in_counts].isin(sample_ids)].copy()
    meta_sub = meta_sub.set_index(id_col_in_counts).loc[sample_ids].reset_index()
    assert meta_sub["donor_id"].nunique() == len(meta_sub), f"Duplicate donors inside {cohort_id} {region_label}!"

    sub_counts = raw_counts[sample_ids]
    log2_df, n_pos = deseq2_median_of_ratios(sub_counts)

    # Extract 31-gene panel matrix (samples x 31 genes)
    panel_expr = pd.DataFrame(index=sample_ids)
    for sym, eid, sym205, _ in PANEL_GENES:
        key = eid if panel_key_type == "entrez" else sym205
        assert key in log2_df.index, f"Gene {sym} (key={key}) missing in {cohort_id} {region_label}"
        panel_expr[sym] = log2_df.loc[key, sample_ids].to_numpy(dtype=np.float64)

    is_pd = meta_sub["is_pd"].to_numpy(dtype=np.float64)
    n_pd = int((is_pd == 1).sum())
    n_ctrl = int((is_pd == 0).sum())

    # Prepare clean covariate matrix (impute rare missing covariate with cohort median; drop zero-variance columns)
    active_covs: List[str] = []
    cov_mat_cols = []
    for c in cov_cols:
        vals = meta_sub[c].apply(to_float_or_nan).to_numpy(dtype=np.float64)
        valid = np.isfinite(vals)
        if valid.sum() < max(6, int(0.6 * len(vals))):
            continue
        med = float(np.nanmedian(vals))
        vals = np.where(valid, vals, med)
        if np.std(vals) < 1e-8:
            continue
        # Center covariates to mean 0 for numerical stability
        vals_c = vals - vals.mean()
        active_covs.append(c)
        cov_mat_cols.append(vals_c)

    if cov_mat_cols:
        X_cov = np.column_stack(cov_mat_cols)
        X_full = sm.add_constant(np.column_stack([is_pd, X_cov]), has_constant="add")
    else:
        X_cov = np.zeros((len(is_pd), 0))
        X_full = sm.add_constant(is_pd, has_constant="add")

    # Fit HC3-robust OLS + unadjusted Welch per gene, and store covariate-residualized expression
    gene_rows = []
    resid_expr = pd.DataFrame(index=sample_ids)
    p_hc3_list = []
    p_welch_list = []

    for sym, eid, _, axis in PANEL_GENES:
        y = panel_expr[sym].to_numpy(dtype=np.float64)
        y_pd = y[is_pd == 1]
        y_ct = y[is_pd == 0]
        mean_pd = float(y_pd.mean())
        mean_ct = float(y_ct.mean())
        lfc_unadj = mean_pd - mean_ct
        _, p_welch = ttest_ind(y_pd, y_ct, equal_var=False)
        p_welch = float(p_welch) if np.isfinite(p_welch) else 1.0

        fit = sm.OLS(y, X_full).fit(cov_type="HC3")
        beta_pd = float(fit.params[1])
        se_pd = float(fit.bse[1])
        ci_lo = beta_pd - 1.96 * se_pd
        ci_hi = beta_pd + 1.96 * se_pd
        p_hc3 = float(fit.pvalues[1]) if np.isfinite(fit.pvalues[1]) else 1.0

        # Covariate-residualized expression keeping intercept + disease effect intact
        if X_cov.shape[1] > 0:
            cov_effect = X_cov @ fit.params[2:]
            y_res = y - cov_effect
        else:
            y_res = y.copy()
        resid_expr[sym] = y_res

        p_hc3_list.append(p_hc3)
        p_welch_list.append(p_welch)
        gene_rows.append({
            "cohort": cohort_id,
            "region": region_label,
            "pmid": pmid,
            "gene": sym,
            "entrez_id": eid,
            "pathway_axis": axis,
            "n_pd": n_pd,
            "n_ctrl": n_ctrl,
            "covariates_adjusted": ";".join(active_covs) if active_covs else "None",
            "mean_log2_ctrl": f"{mean_ct:.4f}",
            "mean_log2_pd": f"{mean_pd:.4f}",
            "unadj_log2FC": f"{lfc_unadj:+.4f}",
            "unadj_welch_p": f"{p_welch:.4e}",
            "hc3_adj_log2FC": f"{beta_pd:+.4f}",
            "hc3_se": f"{se_pd:.4f}",
            "hc3_ci95_lo": f"{ci_lo:+.4f}",
            "hc3_ci95_hi": f"{ci_hi:+.4f}",
            "hc3_p": f"{p_hc3:.4e}",
            "hc3_bh_fdr_q": "",
            "unadj_bh_fdr_q": "",
            "sig_flag_fdr05": "",
        })

    _, q_hc3, _, _ = multipletests(p_hc3_list, method="fdr_bh")
    _, q_welch, _, _ = multipletests(p_welch_list, method="fdr_bh")
    for row, qh, qw in zip(gene_rows, q_hc3, q_welch):
        row["hc3_bh_fdr_q"] = f"{qh:.4e}"
        row["unadj_bh_fdr_q"] = f"{qw:.4e}"
        row["sig_flag_fdr05"] = "Yes" if qh < 0.05 else "No"

    # Compute properly Control-standardized composite pathway Z-scores (Control mean = 0.0, SD = 1.0)
    ctrl_mask = (is_pd == 0)
    pd_mask = (is_pd == 1)
    z_gene = pd.DataFrame(index=sample_ids)
    for sym, _, _, _ in PANEL_GENES:
        vals = resid_expr[sym].to_numpy(dtype=np.float64)
        mu_c = float(vals[ctrl_mask].mean())
        sd_c = float(vals[ctrl_mask].std(ddof=1))
        sd_c = sd_c if sd_c > 1e-8 else 1.0
        z_gene[sym] = (vals - mu_c) / sd_c

    axis_z = pd.DataFrame(index=sample_ids)
    axis_stats = {}
    for ax in AXES:
        raw_comp = z_gene[AXIS_GENES[ax]].mean(axis=1).to_numpy(dtype=np.float64)
        mu_c = float(raw_comp[ctrl_mask].mean())
        sd_c = float(raw_comp[ctrl_mask].std(ddof=1))
        assert sd_c > 1e-8, f"Zero control SD for axis {ax} in {cohort_id} {region_label}"
        std_comp = (raw_comp - mu_c) / sd_c
        # Programmatic strict standardization assertion!
        ctrl_mean_chk = float(std_comp[ctrl_mask].mean())
        ctrl_sd_chk = float(std_comp[ctrl_mask].std(ddof=1))
        assert abs(ctrl_mean_chk) < 1e-9, f"Control mean assertion failed: {ctrl_mean_chk}"
        assert abs(ctrl_sd_chk - 1.0) < 1e-6, f"Control SD assertion failed: {ctrl_sd_chk}"
        axis_z[ax] = std_comp
        _, p_ax = ttest_ind(std_comp[pd_mask], std_comp[ctrl_mask], equal_var=False)
        axis_stats[ax] = {
            "pd_mean_z": float(std_comp[pd_mask].mean()),
            "pd_sd_z": float(std_comp[pd_mask].std(ddof=1)),
            "welch_p": float(p_ax),
        }

    # Donor-level subtype classification across PD donors
    donor_rows = []
    n_lrrk2_hi = 0
    n_glia_hi = 0
    n_da_dep = 0
    n_mito_hi = 0
    n_discord_lrrk2_low_glia_hi = 0
    n_discord_lrrk2_low_da_dep = 0

    for i, sid in enumerate(sample_ids):
        z_da = float(axis_z.loc[sid, "Dopaminergic_Synaptic"])
        z_lr = float(axis_z.loc[sid, "LRRK2_Endolysosomal_Rab"])
        z_gl = float(axis_z.loc[sid, "Microglial_Neuroinflammation"])
        z_mt = float(axis_z.loc[sid, "Mitochondrial_Oxidative"])
        grp = "PD" if is_pd[i] == 1 else "Control"

        if z_lr > 1.0 and z_gl > 1.0:
            sub = "LRRK2_Lyso_High+Glia_High"
        elif z_lr > 1.0:
            sub = "LRRK2_Lyso_High_Only"
        elif z_gl > 1.0:
            sub = "Glia_High_LRRK2_Low"
        elif z_da < -1.0:
            sub = "DA_Depleted_NonInflam"
        else:
            sub = "Low_Signature_Concordant"

        if grp == "PD":
            if z_lr > 1.0:
                n_lrrk2_hi += 1
            if z_gl > 1.0:
                n_glia_hi += 1
            if z_da < -1.0:
                n_da_dep += 1
            if z_mt > 1.0:
                n_mito_hi += 1
            if z_gl > 1.0 and z_lr <= 1.0:
                n_discord_lrrk2_low_glia_hi += 1
            if z_da < -1.0 and z_lr <= 1.0:
                n_discord_lrrk2_low_da_dep += 1

        donor_rows.append({
            "cohort": cohort_id,
            "region": region_label,
            "sample_id": sid,
            "donor_id": str(meta_sub.loc[i, "donor_id"]),
            "group": grp,
            "age": f"{to_float_or_nan(meta_sub.loc[i, 'age']):.1f}" if np.isfinite(to_float_or_nan(meta_sub.loc[i, "age"])) else "NA",
            "sex": str(meta_sub.loc[i, "sex_str"]),
            "pmi": f"{to_float_or_nan(meta_sub.loc[i, 'pmi']):.1f}" if np.isfinite(to_float_or_nan(meta_sub.loc[i, "pmi"])) else "NA",
            "rin": f"{to_float_or_nan(meta_sub.loc[i, 'rin']):.2f}" if np.isfinite(to_float_or_nan(meta_sub.loc[i, "rin"])) else "NA",
            "z_dopaminergic_synaptic": f"{z_da:+.4f}",
            "z_lrrk2_endolysosomal_rab": f"{z_lr:+.4f}",
            "z_microglial_neuroinflam": f"{z_gl:+.4f}",
            "z_mitochondrial_oxidative": f"{z_mt:+.4f}",
            "molecular_subtype": sub,
        })

    rho_lr_gl, p_rho_lr_gl = spearmanr(
        axis_z.loc[pd_mask, "LRRK2_Endolysosomal_Rab"],
        axis_z.loc[pd_mask, "Microglial_Neuroinflammation"],
    )
    rho_lr_da, p_rho_lr_da = spearmanr(
        axis_z.loc[pd_mask, "LRRK2_Endolysosomal_Rab"],
        axis_z.loc[pd_mask, "Dopaminergic_Synaptic"],
    )

    # Check direction concordance between HC3-adjusted and unadjusted Welch across FDR<0.05 genes
    fdr_sig = [r for r in gene_rows if r["sig_flag_fdr05"] == "Yes"]
    unadj_fdr_sig = [r for r in gene_rows if float(r["unadj_bh_fdr_q"]) < 0.05]
    concord_dir = sum(1 for r in fdr_sig if (float(r["hc3_adj_log2FC"]) * float(r["unadj_log2FC"])) > 0)

    summary_row = {
        "cohort": cohort_id,
        "region": region_label,
        "pmid": pmid,
        "brain_bank_source": brain_bank,
        "n_total": len(sample_ids),
        "n_pd": n_pd,
        "n_ctrl": n_ctrl,
        "n_ubiq_pos_genes_deseq2": n_pos,
        "covariates_adjusted": ";".join(active_covs) if active_covs else "None",
        "n_panel_fdr05_hc3": len(fdr_sig),
        "n_panel_fdr05_unadj": len(unadj_fdr_sig),
        "dir_concordance_adj_vs_unadj": f"{concord_dir}/{len(fdr_sig)}" if fdr_sig else "0/0",
        "pd_mean_z_dopaminergic": f"{axis_stats['Dopaminergic_Synaptic']['pd_mean_z']:+.3f}",
        "pd_p_dopaminergic": f"{axis_stats['Dopaminergic_Synaptic']['welch_p']:.3e}",
        "pd_mean_z_lrrk2_lyso": f"{axis_stats['LRRK2_Endolysosomal_Rab']['pd_mean_z']:+.3f}",
        "pd_p_lrrk2_lyso": f"{axis_stats['LRRK2_Endolysosomal_Rab']['welch_p']:.3e}",
        "pd_mean_z_microglia": f"{axis_stats['Microglial_Neuroinflammation']['pd_mean_z']:+.3f}",
        "pd_p_microglia": f"{axis_stats['Microglial_Neuroinflammation']['welch_p']:.3e}",
        "pd_mean_z_mito_ox": f"{axis_stats['Mitochondrial_Oxidative']['pd_mean_z']:+.3f}",
        "pd_p_mito_ox": f"{axis_stats['Mitochondrial_Oxidative']['welch_p']:.3e}",
        "pct_pd_lrrk2_lyso_high_gt1": f"{100.0 * n_lrrk2_hi / n_pd:.1f}% ({n_lrrk2_hi}/{n_pd})",
        "pct_pd_glia_high_gt1": f"{100.0 * n_glia_hi / n_pd:.1f}% ({n_glia_hi}/{n_pd})",
        "pct_pd_da_depleted_lt_neg1": f"{100.0 * n_da_dep / n_pd:.1f}% ({n_da_dep}/{n_pd})",
        "pct_pd_mito_ox_high_gt1": f"{100.0 * n_mito_hi / n_pd:.1f}% ({n_mito_hi}/{n_pd})",
        "pct_pd_discord_glia_hi_lrrk2_low": f"{100.0 * n_discord_lrrk2_low_glia_hi / n_pd:.1f}% ({n_discord_lrrk2_low_glia_hi}/{n_pd})",
        "pct_pd_discord_da_dep_lrrk2_low": f"{100.0 * n_discord_lrrk2_low_da_dep / n_pd:.1f}% ({n_discord_lrrk2_low_da_dep}/{n_pd})",
        "spearman_rho_pd_lrrk2_vs_glia": f"{rho_lr_gl:+.3f} (p={p_rho_lr_gl:.3e})",
        "spearman_rho_pd_lrrk2_vs_da": f"{rho_lr_da:+.3f} (p={p_rho_lr_da:.3e})",
    }
    print(
        f"  {cohort_id} {region_label:22s} (PD={n_pd:2d}, Ctrl={n_ctrl:2d}, pos={n_pos:,}) | "
        f"FDR<0.05={len(fdr_sig):2d}/31 | Z_DA={axis_stats['Dopaminergic_Synaptic']['pd_mean_z']:+.2f} "
        f"| Z_LRRK2/Lyso={axis_stats['LRRK2_Endolysosomal_Rab']['pd_mean_z']:+.2f} ({100*n_lrrk2_hi/n_pd:.1f}%) "
        f"| Z_Glia={axis_stats['Microglial_Neuroinflammation']['pd_mean_z']:+.2f} ({100*n_glia_hi/n_pd:.1f}%) "
        f"| Z_Mito={axis_stats['Mitochondrial_Oxidative']['pd_mean_z']:+.2f}"
    )
    return gene_rows, summary_row, donor_rows


def fetch_ctgov_trials() -> List[dict]:
    expected_ncts = ["NCT05348785", "NCT05418673", "NCT04658186", "NCT04777331", "NCT07174310"]
    fp = CACHE_DIR / "ctgov_pd_trials_2026.json"
    if fp.exists():
        cached = json.loads(fp.read_text(encoding="utf-8"))
        if [x.get("nct_id") for x in cached] == expected_ncts:
            return cached
    out = []
    for nct in expected_ncts:
        r = requests.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}", timeout=25)
        r.raise_for_status()
        d = r.json()
        ps = d.get("protocolSection", {})
        idm = ps.get("identificationModule", {})
        sm = ps.get("statusModule", {})
        dm = ps.get("designModule", {})
        arms = ps.get("armsInterventionsModule", {}).get("interventions", [])
        intv = "; ".join(a.get("name", "") for a in arms[:3])
        out.append({
            "nct_id": nct,
            "acronym": idm.get("acronym") or "",
            "sponsor": ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", ""),
            "status": sm.get("overallStatus") or "",
            "phase": "/".join(dm.get("phases") or []),
            "enrollment": dm.get("enrollmentInfo", {}).get("count"),
            "enrollment_type": dm.get("enrollmentInfo", {}).get("type", ""),
            "completion_date": sm.get("completionDateStruct", {}).get("date", ""),
            "has_results": bool(d.get("hasResults")),
            "interventions": intv,
            "brief_title": idm.get("briefTitle", ""),
        })
    fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def main():
    print("=== Module 2: Multi-Cohort Postmortem Human PD Brain Transcriptomics (Nigrostriatal-Cortical Circuit) ===")

    # 1. Load GSE68719 (Prefrontal Cortex BA9, n=73: 29 PD vs 44 Ctrl)
    print("\n[1/4] Loading GSE68719 (Prefrontal Cortex BA9, PMID:26793951)...")
    sm68 = parse_series_matrix(ensure_file("GSE68719_series_matrix.txt.gz"))
    sm68["donor_id"] = sm68["title"].str.split().str[0].map(lambda s: f"GSE68719_{s}")
    sm68["is_pd"] = sm68["title"].str.startswith("P_").astype(int)
    sm68["age"] = sm68.get("age at death", np.nan)
    sm68["pmi"] = sm68.get("post-mortem interval (pmi)", np.nan)
    sm68["rin"] = sm68.get("rna integrity number (rin)", np.nan)
    sm68["sex_str"] = "Male"
    sm68["sex"] = 1.0
    rc68 = pd.read_csv(ensure_file("GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", dtype={"GeneID": str}).set_index("GeneID")

    # 2. Load GSE114517 (Substantia Nigra n=29 + Amygdala n=16 + MTG n=18)
    print("[2/4] Loading GSE114517 (Substantia Nigra + Amygdala + MTG, PMID:32080970)...")
    sm114 = parse_series_matrix(ensure_file("GSE114517_series_matrix.txt.gz"))
    # Combine 'disease state' and 'subject status'
    st_col = sm114.get("disease state", pd.Series("", index=sm114.index)).fillna("")
    st_col2 = sm114.get("subject status", pd.Series("", index=sm114.index)).fillna("")
    status_combined = np.where(st_col != "", st_col, st_col2)
    sm114["status_clean"] = status_combined
    sm114["is_pd"] = pd.Series(status_combined).str.contains("PD|Parkinson", case=False, na=False).astype(int)
    sex_col1 = sm114.get("sex", pd.Series("", index=sm114.index)).fillna("")
    sex_col2 = sm114.get("gender", pd.Series("", index=sm114.index)).fillna("")
    sex_comb = np.where(sex_col1 != "", sex_col1, sex_col2)
    sm114["sex_str"] = [str(x).capitalize() for x in sex_comb]
    sm114["sex"] = [1.0 if str(x).lower().startswith("m") else 0.0 for x in sex_comb]
    sm114["age"] = sm114.get("age", np.nan)
    sm114["pmi"] = np.nan
    sm114["rin"] = sm114.get("rna integerity number", np.nan)
    # Map GSE114517 samples to exact authors' autopsy donor IDs from PMC7059180 Table S1 (37 unique donors across 63 analyzed profiles)
    s1_df = pd.read_excel(ensure_file("ACEL-19-e13115-s002.xlsx"), sheet_name="Table S1")
    def _norm_seq_tok(tok: str) -> str:
        t = str(tok).strip().upper()
        t = re.sub(r"^AM(\d+)$", r"AMY\1", t)
        return t
    s1_autopsy = {
        _norm_seq_tok(r["Seq Name (if available)"]): str(r["Autopsy Number"]).strip()
        for _, r in s1_df.dropna(subset=["Seq Name (if available)", "Autopsy Number"]).iterrows()
    }
    seq_toks = sm114["title"].str.extract(r"\[([^\]]+)\]")[0].fillna("").map(_norm_seq_tok)
    sm114["donor_id"] = [
        f"GSE114517_{s1_autopsy[t]}" if t in s1_autopsy else f"GSE114517_{g}"
        for t, g in zip(seq_toks, sm114["gsm"])
    ]
    rc114 = pd.read_csv(ensure_file("GSE114517_raw_counts_GRCh38.p13_NCBI.tsv.gz"), sep="\t", dtype={"GeneID": str}).set_index("GeneID")
    n_114_donors = sm114[sm114["gsm"].isin(rc114.columns)]["donor_id"].nunique()
    assert n_114_donors == 37, f"Expected 37 unique GSE114517 autopsy donors across 63 analyzed profiles, got {n_114_donors}"

    # 3. Load GSE205450 (Striatum: Caudate n=75 & Putamen n=75 across 75 unique donors; NIH NeuroBioBank)
    print("[3/4] Loading GSE205450 (Striatum Caudate & Putamen, PMID:37407548; NIH NeuroBioBank)...")
    sm205 = parse_series_matrix(ensure_file("GSE205450_series_matrix.txt.gz"))
    sm205["sample_col"] = sm205["title"].astype(str)
    sm205["donor_id"] = sm205["patient"].map(lambda s: f"GSE205450_{s}")
    sm205["is_pd"] = (sm205["disease"].str.upper() == "PD").astype(int)
    # Reconcile documented GEO series-matrix typo on GSM6212998 (2634_PD_PUT, patient: PD_10,
    # age at disease onset: 68, confirmed PD in paired Caudate GSM6212997 and PMC10322907 Table S1)
    typo_mask = (sm205["gsm"] == "GSM6212998") & (sm205["patient"] == "PD_10") & (sm205["title"] == "2634_PD_PUT")
    assert int(typo_mask.sum()) == 1, "Expected exactly 1 GSM6212998 (PD_10 Putamen) record to reconcile!"
    sm205.loc[typo_mask, "is_pd"] = 1
    assert int(sm205[sm205["region"] == "PUT"]["is_pd"].sum()) == 35, "Expected 35 PD in Putamen after PD_10 reconciliation"
    assert int(sm205[sm205["region"] == "CAU"]["is_pd"].sum()) == 35, "Expected 35 PD in Caudate"

    sm205["age"] = sm205.get("age at death", np.nan)
    sm205["pmi"] = sm205.get("post mortem index (pmi)", np.nan)
    sm205["rin"] = sm205.get("rna integrity number (rin)", np.nan)
    gcol = [c for c in sm205.columns if c.startswith("gender")][0]
    sm205["sex_str"] = sm205[gcol].map(lambda s: "Male" if str(s).strip().upper() == "M" else ("Female" if str(s).strip().upper() == "F" else "Unknown"))
    sm205["sex"] = sm205[gcol].map(lambda s: 1.0 if str(s).strip().upper() == "M" else (0.0 if str(s).strip().upper() == "F" else float("nan")))
    n_fem_205 = int((sm205["sex_str"] == "Female").sum())
    assert n_fem_205 == 40, f"Expected 40 female samples (20 female donors) in GSE205450, got {n_fem_205}!"
    rc205 = pd.read_csv(ensure_file("GSE205450_counts.table.txt.gz"), sep="\t").set_index("Gene_symbol")

    # Honest within-study donor accounting (no cross-study donor key available across US brain banks!)
    n_amyg_miss = int((~sm114[sm114["tissue"] == "Amygdala"]["gsm"].isin(rc114.columns)).sum())
    n_mtg_miss = int((~sm114[sm114["tissue"] == "Medial Temporal Gyrus"]["gsm"].isin(rc114.columns)).sum())
    print(
        f"  Within-study donor accounting: n = 286 regional profiles across 185 within-study donors "
        f"(GSE68719: 73 donors [Banner/Harvard-McLean/West LA VA]; GSE114517: 37 donors across 63 NCBI-counted profiles "
        f"per PMC7059180 Table S1 [Netherlands Brain Bank; {n_amyg_miss}/23 Amygdala and {n_mtg_miss}/23 MTG absent from "
        f"NCBI count matrix]; GSE205450: 75 donors across 150 profiles [NIH NeuroBioBank; 40 female samples / 20 female donors; "
        f"GSM6212998 PD_10 Putamen reconciled to PD -> 35 PD / 40 Ctrl in both Putamen & Caudate]). "
        f"Note: no cross-study donor key is available to exclude overlap between US brain banks."
    )

    # Run all 6 anatomical cohorts/regions
    all_gene_rows: List[dict] = []
    all_summary_rows: List[dict] = []
    all_donor_rows: List[dict] = []

    jobs = [
        ("GSE114517", "Substantia_Nigra",      "PMID:32080970", "Netherlands_Brain_Bank_PDD",        rc114, sm114[sm114["tissue"] == "Substantia nigra"],      "gsm",        "entrez", ["age", "sex", "rin"]),
        ("GSE205450", "Striatum_Putamen",      "PMID:37407548", "NIH_NeuroBioBank",                  rc205, sm205[sm205["region"] == "PUT"],                    "sample_col", "sym205", ["age", "sex", "pmi", "rin"]),
        ("GSE205450", "Striatum_Caudate",      "PMID:37407548", "NIH_NeuroBioBank",                  rc205, sm205[sm205["region"] == "CAU"],                    "sample_col", "sym205", ["age", "sex", "pmi", "rin"]),
        ("GSE68719",  "Prefrontal_Cortex_BA9", "PMID:26793951", "Banner_HarvardMcLean_WestLAVA_BA9", rc68,  sm68,                                                "gsm",        "entrez", ["age", "pmi", "rin"]),
        ("GSE114517", "Amygdala_PDD",          "PMID:32080970", "Netherlands_Brain_Bank_PDD",        rc114, sm114[sm114["tissue"] == "Amygdala"],              "gsm",        "entrez", ["age", "sex", "rin"]),
        ("GSE114517", "Medial_Temporal_Gyrus", "PMID:32080970", "Netherlands_Brain_Bank_PDD",        rc114, sm114[sm114["tissue"] == "Medial Temporal Gyrus"], "gsm",        "entrez", ["age", "sex", "rin"]),
    ]

    print("\n[4/4] Running DESeq2 + HC3-OLS covariate-adjusted DE & Control-standardized pathway Z-scores...")
    for args in jobs:
        gr, sr, dr = run_cohort_region(*args)
        all_gene_rows.extend(gr)
        all_summary_rows.append(sr)
        all_donor_rows.extend(dr)

    # Fetch live ClinicalTrials.gov v2 context
    print("\nLive ClinicalTrials.gov v2 PD disease-modifying trial context:")
    trials = fetch_ctgov_trials()
    for t in trials:
        print(
            f"  {t['nct_id']} ({t['acronym']:10s}) | {t['phase']:12s} | status={t['status']:22s} | "
            f"N={t['enrollment']} ({t['enrollment_type']}) | comp={t['completion_date']} | hasResults={t['has_results']}"
        )

    # Export tracked CSVs
    def write_csv(path: Path, rows: List[dict]):
        assert rows, f"No rows for {path}"
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {path.name} ({len(rows)} rows)")

    write_csv(BASE_DIR / "geo_pd_audit_results.csv", all_gene_rows)
    write_csv(BASE_DIR / "geo_pd_cohort_summary.csv", all_summary_rows)
    write_csv(BASE_DIR / "geo_pd_donor_subtypes.csv", all_donor_rows)
    write_csv(BASE_DIR / "pd_clinical_trials_2026.csv", trials)

    # Print key headline gene log2FC across Substantia Nigra, Putamen, Caudate, BA9 Cortex
    print("\nHeadline Gene-Level HC3-Adjusted log2FC (BH-FDR q) across Nigrostriatal-Cortical Circuit:")
    df_g = pd.DataFrame(all_gene_rows)
    for g in ["TH", "SLC6A3", "DDC", "NR4A2", "SLC18A2", "SNCA", "LRRK2", "GBA1", "RAB10", "GPNMB", "TREM2", "CD68", "HLA-DRA", "HMOX1", "SOD2", "PPARGC1A"]:
        sub = df_g[(df_g["gene"] == g) & (df_g["region"].isin(["Substantia_Nigra", "Striatum_Putamen", "Striatum_Caudate", "Prefrontal_Cortex_BA9"]))]
        bits = [f"{r['region'][:6]}={r['hc3_adj_log2FC']}(q={float(r['hc3_bh_fdr_q']):.3g})" for _, r in sub.iterrows()]
        print(f"  {g:9s}: " + " | ".join(bits))
    print("\n=== Module 2 Complete ===")


if __name__ == "__main__":
    main()

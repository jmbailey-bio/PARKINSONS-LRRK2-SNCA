# LRRK2 ROC-GTPase Allosteric Activation Forensics (*Cell* 2026), α-Synuclein Fibril Polymorph Divergence, Nigrostriatal–Cortical PD Transcriptomics, 39-Quarter FDA FAERS Pharmacovigilance, and CNS-MPO Small-Molecule Hypotheses

Passed internal AI review (2026-12-07).

[![Verified Reproducible](https://github.com/jmbailey-bio/PARKINSONS-LRRK2-SNCA/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/PARKINSONS-LRRK2-SNCA/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24923205.svg)](https://doi.org/10.5281/zenodo.24923205)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (`Independent Researcher`)  
**ORCID:** [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772)  
**Date:** December 7, 2026  
**Preprint DOI:** [10.5281/zenodo.24923205](https://doi.org/10.5281/zenodo.24923205)  
**Preprint PDF:** [PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.pdf](PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.pdf)

---

## Study Overview & Headline Empirical Findings

This repository archives all reproducible code, live-verified primary datasets, 300-DPI figures, and the compiled translational preprint integrating four orthogonal public biomedical modalities in Parkinson's disease (`LRRK2` and `SNCA`):

1. **Module 1 — Open Targets Genetics, *Cell* 2026 Full-Length `LRRK2` Cryo-EM Switch & Nov–Dec 2026 `α-Synuclein` Fibrils (`pdb_lrrk2_snca_structural_audit.py`):**
   - **Open Targets (`MONDO_0005180`):** `LRRK2` overall `0.7617` (`MONDO_0008199` `0.8372`; gnomAD `LoF o/e = 0.6709`, `203/302.6`) vs. `SNCA` overall `0.7581` (`LoF o/e = 0.3806`, `7/18.4`).
   - **12 `LRRK2` Cryo-EM Structures (160-point Shrake–Rupley two-sided BSA):** Autoinhibited GDP-bound `9OM2` (`3.31 Å`) and `9YGT` (`3.42 Å`) clamp the kinase/WD40 core beneath a `1,231.04–1,365.94 Å²` `LRR–(Kinase+WD40)` cap with `3,272.32–3,383.47 Å²` `ROC–COR` BSA. In active GMP-PNP `9Y7I` and pathogenic `R1441C` `9YCD`—where `LRR` is unresolved/disordered (`NA`, never `0.00`) and Type I `MLi-2` (`A1N`, `830.77`/`847.31 Å²`) co-stabilizes the closed kinase lobe—`RC-KW` rotates `7.74`/`7.61 Å` (`1.37 Å` between `9Y7I` and `9YCD`), `ROC–COR` weakens (`2,416.90`/`2,549.26 Å²`), and `COR-B–Kinase` expands `+795 Å²` to `3,117 Å²` (paralleling Type I `LRRK2-IN-1` `8FO7` `3,376.53 Å²`), whereas inhibitor-free active states (`9YBP` `1,998.59 Å²`, `9YC8` `2,024.96 Å²`) and Type II `GZD-824` (`8TZE`, `2,371.79 Å²`, `ROC` unresolved `NA`) retain open seams. Following *Cell* 2026 (`PMID:42575089`), stabilizing the GDP-bound autoinhibited state inhibits `LRRK2` without closed-lobe microtubule-filament docking, whereas promoting the GTP-bound active state is proposed as potentially advantageous in contexts such as the lung where `LRRK2` kinase loss drives type II pneumocyte vacuolation (`PMID:25653221`).
   - **Live ClinVar & 3D Variant Contacts / RSA:** Wild-type `Arg1441` breaks a direct `2.35 Å` `ROC–Trp1791(COR-B)` clamp (`9OM2 → 9Y7I`: `31.70 → 93.80 Å²`, `ΔSASA = +62.10 Å²`, Rost–Sander RSA `12.8% → 37.8%`; mutant `Cys1441` in `9YCD` shows `35.31 Å²`, `RSA = 26.2%`), `N1437H` contacts `Met1702(COR-B)` (`2.57 Å`, `+20.26 Å²`), `Y1699C` contacts `Phe1436(ROC)` (`3.44 Å`, `−38.22 Å²`), whereas kinase DFG-loop `G2019S` buries deeply (`63.92 → 13.09 Å²`, `−50.82 Å²`; `8.57 Å` from `MLi-2`).
   - **8 `α-Synuclein` Fibrils vs. Human Brain Lewy Fold (`8A9L`):** All six Nov–Dec 2026 polymorphs (`31DJ` `E83Q` [*Structure* Dec 2, 2026, `PMID:43126138`], `9R9F`, `9RAB`, `9RAC`, `9XUN`, `9XUW` [no linked/located publication as of Dec 7, 2026]) diverge `13.95–16.93 Å` full-core Cα RMSD (`7.28–9.83 Å` NAC) from `8A9L` (5-rung helical stack reconstructed via exact deposited `_pdbx_struct_oper_list` operators [`4.76 Å` rise, `+0.86°` twist]; Chain B/C island sensitivity verified), hyper-expose `36GVLYVGS42` by `2.4–5.0×` across all four `7/7`-resolved fibrils (`24.04–50.95` vs. `10.09 Å²/res`; matched-residue ratios `5.61×` in `9R9F` `1/7` and `1.97×` in `9RAB` `4/7`), and confirm `−100.0%` inward burial at position 83 in `31DJ` (`91.78 → 0.00 Å²`).

2. **Module 2 — Multi-Cohort Postmortem Human PD Brain Transcriptomics (`geo_pd_transcriptomics.py`):**
   - Exact DESeq2 median-of-ratios + HC3 covariate-adjusted OLS across three postmortem PD cohorts (`n = 286` regional profiles across `185` within-study donors: `GSE114517` Substantia Nigra/Amygdala/MTG [Netherlands Brain Bank], `GSE205450` Putamen & Caudate [`35 PD / 40 Ctrl` each after `GSM6212998`/`PD_10` reconciliation, `age+sex+PMI+RIN` with `40` female profiles properly coded; NIH NeuroBioBank], `GSE68719` BA9 Cortex [Banner/Harvard-McLean/West LA VA]) plus 5 live ClinicalTrials.gov v2 disease-modifying PD trials (`LUMA`, `LIGHTHOUSE`, `ORCHESTRA`, `PADOVA`, `PARAISO NCT07174310`).
   - Bulk `LRRK2` mRNA is flat/null across all four circuit nodes (`−0.25` to `+0.10 log2FC`, all `q ≥ 0.099`), whereas its activator `RAB29` (`8FO9`, `1,149.58 Å²`) is significantly upregulated in Putamen (`+0.417`, `HC3 q = 0.00274`) and Caudate (`+0.424`, `q = 0.000319`), alongside `NFE2L2`, `HMOX1`, nigral `PPARGC1A` collapse (`−0.741`, `q = 0.0314`), and putaminal `SNCA` reduction (`−0.547`, `q = 0.00654`).
   - Age/RIN/PMI imbalance in `GSE68719` collapses **`17/31` unadjusted Welch cortical hits to `0/31`** after HC3-OLS adjustment. Control-standardized Z-scores (`μ = 0, σ = 1`) show `LRRK2/Lyso-High` (`Z > +1.0`) in only `17.6–20.7%` of idiopathic PD donors (`22.9–40.0%` discordant `DA-Depleted / LRRK2-Low` across the three nigrostriatal regions; `0.0–40.0%` across all four nodes including BA9 cortex).

3. **Module 3 — 39-Quarter Official FDA FAERS QDE (`2017Q1–2026Q3`), Fisher DDIs & 2026 DailyMed Labels (`faers_pd_therapies_analysis.py`):**
   - `11/11` OpenFDA contract unit tests passed; `16,378,680` raw DEMO rows deduplicated via FDA `DELETE` removal (`87,569` matched from `233,448` listed) and latest `primaryid` per `caseid` → `13,781,596` Global reports (`107,194` exact PD-stratified; `109,675` Parkinsonism sensitivity).
   - PD stratification de-inflates disease-confounded signals (`pramipexole` ICD `182.16 → 24.95`; `opicapone` dyskinesia `106.20 → 2.79`) while unmasking `entacapone` `Diarrhoea_Colitis` (`1.16` null → `2.85`, `IC025 = +1.02`).
   - Exact two-sided Fisher DDI contrasts (log-Wald 95% CIs; full-precision BH-FDR; programmatic cross-manufacturer `(country, age, sex)` duplicate-cluster sensitivity preserving original non-event counts): `MAO-B + Serotonergic AD` → `Serotonin_Syndrome` `OR = 5.83 (3.85–8.85)`, `PR = 5.69`, `q = 7.51 × 10⁻¹⁷` (surviving demographic duplicate collapse at `p = 1.19 × 10⁻¹¹`, whereas `safinamide + SeroAD` [`5` reports] collapses to `3` clusters, `p = 0.0865` NS); strict FDA-labeled `Rasagiline + Systemic CYP1A2i` (excluding non-systemic ophthalmic/transdermal products) is null (`1/38` vs. `332/5,951`, `OR = 0.46`, `p = 0.722`); `Levodopa + DA` → `ICD OR = 4.92`, `q = 1.79 × 10⁻⁹³`; `Opicapone vs. Entacapone` → `Hallucinations OR = 1.28`, `q = 0.00572`. Audited against 8 untruncated DailyMed SPL XML labels (`TASMAR` Pre-PLR `21 CFR 201.80(e)`).

4. **Module 4 — RDKit Exact Wager (2010) Table 1 CNS MPO & Six Untested 2D Hypotheses (`validate_pd_lrrk2_chemistry_rdkit.py`):**
   - 10 live PubChem benchmarks (`7` clinical/FDA-approved + `3` preclinical `LRRK2` probes: `BIIB122` MPO `3.71`, `DNL201` `4.91`, `MLi-2` `4.63`, `GNE-7915` `4.12`, `PF-06447475` `5.67`, `Safinamide` `5.47`, peripherally restricted `Opicapone` `3.98` [`1 PAINS / 6 Brenk`, illustrating the additive-MPO paradox]) + 6 zero-PAINS, zero-Brenk untested 2D ligand-based hypotheses (`LRRK2-KIN-1..3`, MPO `5.06–5.60`; `LRRK2-ROC-1..3`, MPO `5.04–6.00`, `QED 0.779–0.904`).

---

## Reproducing All Analyses

All scripts use relative paths (`Path(__file__).resolve().parent`) and fetch live public data into a gitignored `.cache/` directory:

```bash
uv run --with biopython --with numpy --with requests python3 pdb_lrrk2_snca_structural_audit.py
uv run --with pandas --with numpy --with scipy --with statsmodels --with requests --with openpyxl python3 geo_pd_transcriptomics.py
uv run --with requests --with scipy --with statsmodels --with numpy python3 faers_pd_therapies_analysis.py
uv run --with rdkit --with requests python3 validate_pd_lrrk2_chemistry_rdkit.py
uv run --with matplotlib --with pandas --with numpy --with pillow --with rdkit python3 make_pd_figures.py
uv run --with markdown python3 build_pdf.py
```

---

## Repository Manifest

| File | Description |
|---|---|
| `PARKINSONS_LRRK2_SNCA_Translational_Audit_Preprint.md` / `.pdf` | Complete translational preprint manuscript & compiled PDF |
| `pdb_lrrk2_snca_structural_audit.py` | Module 1: Open Targets, 20 cryo-EM structures (160-pt Shrake–Rupley), ClinVar RSA/contact audit |
| `lrrk2_snca_pdb_sasa.csv`, `lrrk2_state_comparison.csv`, `pd_clinvar_variant_structural_audit.csv`, `open_targets_pd_genetics.csv` | Tracked Module 1 empirical outputs |
| `geo_pd_transcriptomics.py` | Module 2: 3-cohort DESeq2 + HC3-OLS human PD brain transcriptomics & 5 ClinicalTrials.gov v2 trials |
| `geo_pd_audit_results.csv`, `geo_pd_cohort_summary.csv`, `geo_pd_donor_subtypes.csv`, `pd_clinical_trials_2026.csv` | Tracked Module 2 empirical outputs |
| `faers_pd_therapies_analysis.py` | Module 3: 39-quarter FDA FAERS QDE, 11/11 OpenFDA unit tests, Fisher DDIs + dup-cluster audit, 8 DailyMed SPLs |
| `faers_pd_results.csv`, `faers_pd_ddi_results.csv`, `fda_pd_labels_2026.csv` | Tracked Module 3 empirical outputs |
| `validate_pd_lrrk2_chemistry_rdkit.py`, `pd_lrrk2_cns_chemistry.csv` | Module 4: PubChem benchmarks, smooth Wager (2010) CNS MPO, 6 untested 2D LRRK2 hypotheses |
| `make_pd_figures.py`, `figures/Figure1..4*.png` | 300-DPI publication figures generated strictly from tracked CSVs |
| `build_pdf.py`, `CITATION.cff`, `LICENSE` | Headless Chrome PDF typesetting pipeline, citation metadata, and MIT license |

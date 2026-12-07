"""Module 4: Live PubChem SMILES Verification, Exact Wager (2010) Table 1 (HBD 0.5/3.5)
Proxy Pfizer 6-Component CNS MPO Benchmarking, Morgan Fingerprint Tanimoto Similarity,
PAINS/Brenk Screening, and Six Zero-PAINS/Zero-Brenk Untested 2D Ligand-Based LRRK2 Hypotheses.

Benchmarks (10 Live PubChem-Verified Benchmarks: 7 Clinical/FDA-Approved PD & LRRK2 Small Molecules
+ 3 Preclinical LRRK2 Probe Benchmarks):
  - Clinical/FDA-Approved (7): BIIB122 / DNL151 (CID 132232498), DNL201 (CID 69093374),
    Minzasolmin / UCB0599 (CID 118279413), Rasagiline (CID 3052776), Safinamide (CID 131682),
    Opicapone (CID 135565903), Istradefylline (CID 5311037).
  - Preclinical LRRK2 Probe Benchmarks (3): MLi-2 (CID 78319901), PF-06447475 (CID 72706840),
    GNE-7915 (CID 58539171).

Untested 2D Ligand-Based Hypotheses (Strictly Zero-PAINS, Zero-Brenk, Proxy CNS MPO >= 5.0):
  - LRRK2-KIN-1..3: CNS-MPO-balanced kinase-hinge 2D hypotheses probing brain/plasma exposure
    balance vs. on-target peripheral lung type II pneumocyte vacuolation liability.
  - LRRK2-ROC-1..3: Compact, low-MW lead-like 2D hypotheses conceptually directed toward
    the Cell 2026 (PMID:42575089) ROC-COR-B autoinhibitory clamp (Arg1441-Trp1791 / Tyr1699).
  All six designs are framed strictly as UNTESTED 2D ligand-based hypotheses with zero
  claimed 3D docking, binding affinity, or cellular potency.

Exports:
  - pd_lrrk2_cns_chemistry.csv
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import requests
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, FilterCatalog, Lipinski, QED, rdFingerprintGenerator, rdMolDescriptors

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pubchem"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

CLINICAL_COMPOUNDS = [
    ("BIIB122 (DNL151)",   "CID 132232498", 132232498, "Phase2b_LUMA_Negative_May2026", "Clinical_Benchmark",
     "Denali/Biogen selective brain-penetrant Type I LRRK2 kinase inhibitor; Phase 2b LUMA (NCT05348785, N=650) completed March 2026 and read out negative on May 21, 2026 in idiopathic PD despite >90% peripheral pS935-LRRK2 inhibition and ~30% CSF pRab10 reduction (discontinued in idiopathic PD; BEACON continues in LRRK2 carriers); Phase 3 LIGHTHOUSE (NCT05418673, N=7) terminated"),
    ("DNL201",             "CID 69093374",  69093374,  "Phase1b_Completed_LRRK2i", "Clinical_Benchmark",
     "First-generation Denali selective CNS-penetrant Type I LRRK2 kinase inhibitor (replaced by BIIB122 for superior PK/therapeutic window)"),
    ("MLi-2",              "CID 78319901",  78319901,  "Preclinical_Probe_TypeI_LRRK2i", "Preclinical_Probe_Benchmark",
     "Merck preclinical Type I LRRK2 kinase probe benchmark co-crystallized as CCD A1N in full-length active WT (9Y7I), R1441C (9YCD), and G2019S (8TZC); causes lung type II pneumocyte vacuolation in primates"),
    ("PF-06447475",        "CID 72706840",  72706840,  "Preclinical_Probe_TypeI_LRRK2i", "Preclinical_Probe_Benchmark",
     "Pfizer preclinical brain-penetrant pyrrolopyrimidine LRRK2 kinase inhibitor probe benchmark"),
    ("GNE-7915",           "CID 58539171",  58539171,  "Preclinical_Probe_TypeI_LRRK2i", "Preclinical_Probe_Benchmark",
     "Genentech preclinical aminopyrimidine LRRK2 kinase inhibitor probe benchmark"),
    ("Minzasolmin",        "CID 118279413", 118279413, "Phase2_ORCHESTRA_Completed", "Clinical_Benchmark",
     "UCB/Novartis oral alpha-synuclein misfolding inhibitor (UCB0599); Phase 2a ORCHESTRA (NCT04658186, N=496) completed without primary motor slowing"),
    ("Rasagiline",         "CID 3052776",   3052776,   "FDA_Approved_MAOB_Inhibitor", "Clinical_Benchmark",
     "FDA-approved irreversible MAO-B inhibitor (AZILECT); low MW/TPSA; primary CYP1A2 hepatic metabolism (FDA Section 7 CYP1A2i interaction warning)"),
    ("Safinamide",         "CID 131682",    131682,    "FDA_Approved_MAOB_Inhibitor", "Clinical_Benchmark",
     "FDA-approved reversible selective MAO-B and voltage-gated Na+ channel modulator (XADAGO); adjunctive levodopa therapy"),
    ("Opicapone",          "CID 135565903", 135565903, "FDA_Approved_Peripheral_COMTi", "Clinical_Benchmark",
     "FDA-approved 3rd-generation peripherally restricted COMT inhibitor (ONGENTYS); high TPSA (149.46 A2) intentionally limits CNS entry yet additive MPO scores 3.98 (above brain-penetrant BIIB122 3.71) due to ionized nitrocatechol cLogD* and pKa*; expected PAINS/Brenk alerts"),
    ("Istradefylline",     "CID 5311037",   5311037,   "FDA_Approved_CNS_A2A_Antagonist", "Clinical_Benchmark",
     "FDA-approved CNS-penetrant adenosine A2A receptor antagonist (NOURIANZ) for levodopa OFF episodes; CYP3A4 substrate"),
]

# Six chemically valid, RDKit-canonicalized, zero-PAINS, zero-Brenk UNTESTED 2D ligand-based hypotheses
HYPOTHESIS_COMPOUNDS = [
    ("LRRK2-KIN-1", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Kinase_Hinge",
     "N-Methyl-2-((1-cyclopropyl-3-(tetrahydro-2H-pyran-4-yl)-1H-pyrazol-5-yl)amino)-5-fluoropyrimidin-4-amine (untested 2D ligand-based hypothesis): replaces BIIB122 5-CF3 and triazolyl-dimethyl group with 5-F and THP to tune cLogP/TPSA into high CNS MPO; caveats: untested LRRK2 kinase potency/selectivity, CYP N-demethylation risk on N-methylamine, and peripheral lung vacuolation remains an on-target kinase-inhibition liability"),
    ("LRRK2-KIN-2", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Kinase_Hinge",
     "4-(6-(5-(Difluoromethoxy)-1H-indazol-3-yl)pyrimidin-4-yl)morpholine (untested 2D ligand-based hypothesis): achiral morpholine + CHF2O-indazole bioisostere of MLi-2 lowering MW (-32.1 Da) and cLogP (-1.10) while preserving 1 HBD and optimal TPSA (76.16 A2); caveats: untested kinase potency/kinome selectivity, retains indazole N-H glucuronidation handle, and Type I conformation still carries on-target lung/microtubule-docking liability"),
    ("LRRK2-KIN-3", "Untested_2D_Hypothesis", None, "2D_Hypothesis_Kinase_Hinge",
     "(4-((4-(Ethylamino)-5-fluoropyrimidin-2-yl)amino)-2-fluoro-5-methoxyphenyl)(morpholino)methanone (untested 2D ligand-based hypothesis): de-lipophilized 5-F analog of GNE-7915 lowering MW (-50.0 Da) and cLogP (-0.88) to lift proxy CNS MPO above 5.0; caveats: untested LRRK2 potency/kinome selectivity, retains O-demethylation and N-deethylation metabolic soft spots, and does not structurally avoid Type I kinase-inhibition lung class risk"),
    ("LRRK2-ROC-1", "Untested_2D_Hypothesis", None, "2D_Hypothesis_ROC_COR_Allosteric",
     "N-(4-Fluoro-3-(trifluoromethyl)phenyl)tetrahydro-2H-pyran-4-carboxamide (untested 2D ligand-based hypothesis): compact achiral fragment/lead-like CNS scaffold conceptually nominated for screening against the Cell 2026 ROC-COR-B autoinhibitory clamp (Arg1441-Trp1791); caveats: strictly untested 2D physicochemical hypothesis with zero verified ROC binding, GTPase modulation, or cellular activity; potential amide hydrolysis/aniline metabolite screening required"),
    ("LRRK2-ROC-2", "Untested_2D_Hypothesis", None, "2D_Hypothesis_ROC_COR_Allosteric",
     "2-(5-Fluoro-2-methyl-1H-benzimidazol-1-yl)-1-morpholinoethan-1-one (untested 2D ligand-based hypothesis): compact 0-HBD achiral benzimidazole-morpholinoacetamide probe maximizing passive CNS MPO (6.00) for fragment screening near the ROC-COR-B seam; caveats: strictly untested 2D hypothesis with zero docking or binding evidence; benzimidazole 2-methyl oxidation soft spot and weak basicity (pKa* ~5.5) require experimental PK/solubility profiling"),
    ("LRRK2-ROC-3", "Untested_2D_Hypothesis", None, "2D_Hypothesis_ROC_COR_Allosteric",
     "N-((4-Fluorotetrahydro-2H-pyran-4-yl)methyl)-1H-indole-2-carboxamide (untested 2D ligand-based hypothesis): compact indole-2-carboxamide + 4-F-THP H-bond donor/acceptor scaffold for allosteric ROC-COR-B stabilizer screening; caveats: strictly untested 2D hypothesis with zero binding or GDP-locking validation; indole C3 oxidation soft spot and 2 HBDs require MDCK-MDR1 efflux evaluation"),
]

HYPOTHESIS_SMILES = {
    "LRRK2-KIN-1": "CNc1nc(Nc2cc(C3CCOCC3)nn2C2CC2)ncc1F",
    "LRRK2-KIN-2": "FC(F)Oc1ccc2[nH]nc(-c3cc(N4CCOCC4)ncn3)c2c1",
    "LRRK2-KIN-3": "CCNc1nc(Nc2cc(F)c(C(=O)N3CCOCC3)cc2OC)ncc1F",
    "LRRK2-ROC-1": "O=C(Nc1ccc(F)c(C(F)(F)F)c1)C1CCOCC1",
    "LRRK2-ROC-2": "Cc1nc2ccc(F)cc2n1CC(=O)N1CCOCC1",
    "LRRK2-ROC-3": "O=C(NCC1(F)CCOCC1)c1cc2ccccc2[nH]1",
}


def fetch_pubchem_smiles(cid: int) -> Tuple[str, str]:
    fp = CACHE_DIR / f"cid_{cid}.json"
    if fp.exists():
        d = json.loads(fp.read_text(encoding="utf-8"))
        return d["smiles"], d["inchikey"]
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,CanonicalSMILES,SMILES,InChIKey/JSON"
    r = requests.get(url, timeout=25)
    r.raise_for_status()
    props = r.json()["PropertyTable"]["Properties"][0]
    smi = props.get("IsomericSMILES") or props.get("SMILES") or props.get("CanonicalSMILES")
    ik = props.get("InChIKey", "")
    fp.write_text(json.dumps({"cid": cid, "smiles": smi, "inchikey": ik}, indent=2), encoding="utf-8")
    return smi, ik


def estimate_basic_pka_proxy(mol: Chem.Mol) -> Tuple[float, str]:
    """Documented SMARTS-tier basic pKa* proxy (NOT quantum or experimental pKa)."""
    pat_guanidine = Chem.MolFromSmarts("[NX3][CX3](=[NX2])[NX3]")
    pat_propargyl_amine = Chem.MolFromSmarts("[NX3;H1,H0](CC#C)")
    pat_aliph_amine = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N[a]);!$(N=*)]")
    pat_benzimid = Chem.MolFromSmarts("c1ccc2[nH0]c[n]c2c1")
    pat_aminopyrim = Chem.MolFromSmarts("[NX3]c1nc([NX3])ccn1")
    pat_pyridine = Chem.MolFromSmarts("[nX2]1ccccc1")
    pat_acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")

    if mol.HasSubstructMatch(pat_guanidine):
        return 11.5, "SMARTS_guanidine"
    if mol.HasSubstructMatch(pat_propargyl_amine):
        # Rasagiline N-propargyl-1-aminoindan (experimental basic pKa ~ 7.1 due to electron-withdrawing alkyne)
        return 7.1, "SMARTS_propargylamine_indanyl"
    if mol.HasSubstructMatch(pat_aliph_amine):
        if mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCN(C)CC1")) or mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCNCC1")):
            # Check if aryl/heteroaryl piperazine (e.g. minzasolmin aminothiazole N-methylpiperazine: basic N pKa ~ 7.8-8.2)
            if mol.HasSubstructMatch(Chem.MolFromSmarts("[a]N1CCN(C)CC1")):
                return 8.0, "SMARTS_aryl_Nmethylpiperazine"
            return 8.5, "SMARTS_piperazine"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("N1CCOCC1")):
            # Exclude N-acyl/N-aryl morpholines (already excluded by ![N[a]] and ![NC=O])
            return 7.0, "SMARTS_aliphatic_morpholine"
        if mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H1](C)CC(=O)N")):
            return 7.4, "SMARTS_alpha_aminoamide"
        return 8.8, "SMARTS_aliphatic_amine"
    if mol.HasSubstructMatch(pat_benzimid):
        return 5.5, "SMARTS_benzimidazole"
    if mol.HasSubstructMatch(pat_aminopyrim):
        return 5.8, "SMARTS_2_4_diaminopyrimidine"
    if mol.HasSubstructMatch(pat_pyridine):
        return 5.2, "SMARTS_pyridine_heterocycle"
    if mol.HasSubstructMatch(pat_acid):
        return 2.0, "SMARTS_carboxylic_acid"
    return 4.0, "SMARTS_neutral_or_weak_base"


def estimate_clogd74_proxy(mol: Chem.Mol, clogp: float, pka_base: float) -> float:
    """Documented smooth Henderson-Hasselbalch SMARTS-tier cLogD7.4* proxy from Crippen cLogP.
    Applies cLogD7.4 = cLogP - log10(1 + 10^(pKa_base - 7.4)) smoothly for all basic amines/heterocycles
    (pKa_base > 4.0) with no discontinuity at pKa = 7.4 (e.g., safinamide pKa* = 7.4 -> cLogP - log10(2))."""
    pat_nitrocatechol = Chem.MolFromSmarts("c1(O)c(O)c([N+](=O)[O-])ccc1")
    pat_acid = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    if mol.HasSubstructMatch(pat_nitrocatechol):
        # Opicapone nitrocatechol acidic phenol pKa ~ 4.5 -> strongly ionized at pH 7.4
        return clogp - math.log10(1.0 + 10.0 ** (7.4 - 4.5))
    if mol.HasSubstructMatch(pat_acid):
        return clogp - math.log10(1.0 + 10.0 ** (7.4 - 4.7))
    if pka_base > 4.0:
        return clogp - math.log10(1.0 + 10.0 ** (pka_base - 7.4))
    return clogp


def pfizer_mpo_components(mw: float, clogp: float, clogd: float, tpsa: float, hbd: int, pka: float) -> Dict[str, float]:
    """Exact Wager et al. (2010) Table 1 (HBD breakpoints 0.5 / 3.5) 6-component CNS MPO."""
    def lin_desc(x: float, lo: float, hi: float) -> float:
        if x <= lo:
            return 1.0
        if x >= hi:
            return 0.0
        return (hi - x) / (hi - lo)

    def tpsa_hump(x: float) -> float:
        if x <= 20.0 or x >= 120.0:
            return 0.0
        if 40.0 <= x <= 90.0:
            return 1.0
        if 20.0 < x < 40.0:
            return (x - 20.0) / 20.0
        return (120.0 - x) / 30.0

    c_mw = lin_desc(mw, 360.0, 500.0)
    c_logp = lin_desc(clogp, 3.0, 5.0)
    c_logd = lin_desc(clogd, 2.0, 4.0)
    c_tpsa = tpsa_hump(tpsa)
    c_hbd = lin_desc(float(hbd), 0.5, 3.5)
    c_pka = lin_desc(pka, 8.0, 10.0)
    return {
        "mpo_mw": c_mw,
        "mpo_clogp": c_logp,
        "mpo_clogd": c_logd,
        "mpo_tpsa": c_tpsa,
        "mpo_hbd": c_hbd,
        "mpo_pka": c_pka,
        "proxy_cns_mpo": c_mw + c_logp + c_logd + c_tpsa + c_hbd + c_pka,
    }


def main():
    print("=== Module 4: RDKit Exact Wager (2010) CNS MPO Benchmarking & Six Zero-PAINS/Zero-Brenk 2D LRRK2 Hypotheses ===")
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    mfp_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

    all_items = []
    for name, cid_str, cid_int, status, cat, note in CLINICAL_COMPOUNDS:
        smi, ik = fetch_pubchem_smiles(cid_int)
        all_items.append((name, cid_str, smi, ik, status, cat, note))
    for name, cid_str, _, status, note in HYPOTHESIS_COMPOUNDS:
        smi = HYPOTHESIS_SMILES[name]
        mol_tmp = Chem.MolFromSmiles(smi)
        assert mol_tmp is not None, f"Invalid SMILES for {name}: {smi}"
        can_smi = Chem.MolToSmiles(mol_tmp, isomericSmiles=True)
        ik = Chem.MolToInchiKey(mol_tmp)
        all_items.append((name, cid_str, can_smi, ik, status, "Untested_2D_Hypothesis", note))

    # Build reference Morgan fingerprints for BIIB122 and MLi-2
    ref_fps = {}
    for name, _, smi, _, _, _, _ in all_items:
        if name in ("BIIB122 (DNL151)", "MLi-2"):
            ref_fps[name] = mfp_gen.GetFingerprint(Chem.MolFromSmiles(smi))

    rows = []
    for name, cid_str, smi, ik, status, category, note in all_items:
        mol = Chem.MolFromSmiles(smi)
        assert mol is not None, f"Failed parsing {name}"
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        mw = float(Descriptors.MolWt(mol))
        clogp = float(Descriptors.MolLogP(mol))
        tpsa = float(Descriptors.TPSA(mol))
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
        qed_val = float(QED.qed(mol))
        pka_val, pka_rule = estimate_basic_pka_proxy(mol)
        clogd_val = estimate_clogd74_proxy(mol, clogp, pka_val)
        mpo = pfizer_mpo_components(mw, clogp, clogd_val, tpsa, hbd, pka_val)

        fp_cur = mfp_gen.GetFingerprint(mol)
        tan_biib = float(DataStructs.TanimotoSimilarity(fp_cur, ref_fps["BIIB122 (DNL151)"]))
        tan_mli2 = float(DataStructs.TanimotoSimilarity(fp_cur, ref_fps["MLi-2"]))

        pains_matches = [e.GetDescription() for e in pains_cat.GetMatches(mol)]
        brenk_matches = [e.GetDescription() for e in brenk_cat.GetMatches(mol)]

        if category == "Untested_2D_Hypothesis":
            assert len(pains_matches) == 0, f"Hypothesis {name} failed PAINS: {pains_matches}"
            assert len(brenk_matches) == 0, f"Hypothesis {name} failed Brenk: {brenk_matches}"
            assert mpo["proxy_cns_mpo"] >= 5.0, f"Hypothesis {name} MPO < 5.0: {mpo['proxy_cns_mpo']:.2f}"

        rows.append({
            "compound": name,
            "pubchem_cid": cid_str,
            "category": category,
            "clinical_status": status,
            "canonical_isomeric_smiles": can_smi,
            "inchikey": ik,
            "MW": f"{mw:.2f}",
            "Crippen_cLogP": f"{clogp:.2f}",
            "proxy_cLogD74_star": f"{clogd_val:.2f}",
            "TPSA_A2": f"{tpsa:.2f}",
            "HBD": hbd,
            "HBA": hba,
            "RotB": rotb,
            "Fsp3": f"{fsp3:.2f}",
            "proxy_pKa_star": f"{pka_val:.2f}",
            "pKa_proxy_rule": pka_rule,
            "QED": f"{qed_val:.3f}",
            "tanimoto_BIIB122": f"{tan_biib:.3f}",
            "tanimoto_MLi2": f"{tan_mli2:.3f}",
            "mpo_mw": f"{mpo['mpo_mw']:.3f}",
            "mpo_clogp": f"{mpo['mpo_clogp']:.3f}",
            "mpo_clogd": f"{mpo['mpo_clogd']:.3f}",
            "mpo_tpsa": f"{mpo['mpo_tpsa']:.3f}",
            "mpo_hbd": f"{mpo['mpo_hbd']:.3f}",
            "mpo_pka": f"{mpo['mpo_pka']:.3f}",
            "proxy_CNS_MPO": f"{mpo['proxy_cns_mpo']:.2f}",
            "PAINS_count": len(pains_matches),
            "PAINS_alerts": "; ".join(pains_matches) if pains_matches else "None",
            "Brenk_count": len(brenk_matches),
            "Brenk_alerts": "; ".join(brenk_matches) if brenk_matches else "None",
            "notes": note,
        })
        print(
            f"  {name:18s} | {category:22s} | MW={mw:6.1f} cLogP={clogp:5.2f} cLogD*={clogd_val:5.2f} "
            f"TPSA={tpsa:6.1f} HBD={hbd} pKa*={pka_val:4.1f} | MPO={mpo['proxy_cns_mpo']:.2f} | "
            f"QED={qed_val:.3f} | T(BIIB/MLi2)={tan_biib:.2f}/{tan_mli2:.2f} | P={len(pains_matches)} B={len(brenk_matches)}"
        )

    out_fp = BASE_DIR / "pd_lrrk2_cns_chemistry.csv"
    with out_fp.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nWrote {out_fp.name} ({len(rows)} rows)")
    print("=== Module 4 Complete ===")


if __name__ == "__main__":
    main()

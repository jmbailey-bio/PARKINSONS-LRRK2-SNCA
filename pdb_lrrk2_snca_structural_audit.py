"""Module 1: Live Open Targets Genetics, Cell 2026 Full-Length LRRK2 Activation/Autoinhibition
& R1441C Cryo-EM Forensics (PMID:42575089), Nov-Dec 2026 Alpha-Synuclein Fibril Polymorph
Divergence vs. Human Brain Lewy Fold (8A9L) & MSA (6XYO), and Live ClinVar Variant Audit.

Methodological rigor:
  - Live Open Targets Platform GraphQL v4 query for LRRK2 (ENSG00000188906) and SNCA
    (ENSG00000145335) -> Parkinson disease (MONDO_0005180) & late-onset PD (MONDO_0008199),
    including gnomAD syn/mis/lof observed/expected (o/e) constraints.
  - Direct 160-point Biopython Shrake-Rupley SASA (1.40 A probe) across:
      * All 8 Cell 2026 (PMID:42575089) full-length human LRRK2 cryo-EM states
        (9OM2, 9YGT, 9Y7A, 9Y7I, 9YBL asymmetric dimer, 9YCD R1441C active, 9YBP, 9YC8)
      * 4 LRRK2 inhibitor / Rab29 tetramer reference complexes (8TZC MLi-2/G2019S,
        8TZE GZD-824 Type II, 8FO7 LRRK2-IN-1 Type I, 8FO9 Rab29-LRRK2 tetramer)
      * All 6 Nov-Dec 2026 alpha-synuclein cryo-EM fibril polymorphs (9R9F apo, 9RAB PcTS P1,
        9RAC PcTS P2, 9XUN CG-bound, 9XUW Z-DNA-incubated, 31DJ familial E83Q [Structure Dec 2026,
        PMID:43126138]) benchmarked against authentic human brain PD/DLB Lewy fold (8A9L, built to
        a 5-rung helical stack via deposited helical symmetry operators for unbiased interior-rung
        SASA) and human brain MSA Type I (6XYO).
  - Exact two-sided interface BSA (partner_1_BSA + partner_2_BSA = total_two_sided_BSA) for:
      * LRRK2 inter-domain autoinhibitory interfaces (LRR vs Kinase+WD40; ROC vs COR; ROC vs Kinase;
        COR-B vs Kinase)
      * 9YBL asymmetric dimer monomer-monomer interface & 8FO9 Rab29-LRRK2 interface
      * Co-crystallized small-molecule kinase inhibitors (A1N/MLi-2, T3X/GZD-824, 4K4/LRRK2-IN-1)
        and guanine nucleotides (GDP, GNP)
      * Alpha-synuclein protofilament-protofilament interfaces (central rung against opposing
        protofilament stack) & 9XUW Z-DNA-to-fibril interface
  - Exact live NCBI ClinVar API variant audit across 9 canonical LRRK2 and 7 canonical SNCA
    variants, matching exact HGVS protein changes and recording verbatim ClinVar germline
    clinical significance strings, residue-level Delta-SASA across LRRK2 states, and <=4.0 A
    nearest heavy-atom cross-domain/dimer/ligand contacts.

Exports:
  - lrrk2_snca_pdb_sasa.csv
  - lrrk2_state_comparison.csv
  - pd_clinvar_variant_structural_audit.csv
"""

from __future__ import annotations

import copy
import csv
import json
import math
import time
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import requests
from Bio.PDB import MMCIFParser, ShrakeRupley, Structure, Model, Chain, Residue, Atom
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

warnings.filterwarnings("ignore")

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "pdb"
META_CACHE = BASE_DIR / ".cache" / "structural_meta"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
META_CACHE.mkdir(parents=True, exist_ok=True)

# Canonical full-length human LRRK2 (UniProt Q5S007, 2527 aa) domain boundaries
LRRK2_DOMAINS = [
    ("ARM",    1,    704),
    ("ANK",    705,  983),
    ("LRR",    984,  1327),
    ("ROC",    1335, 1510),
    ("COR-A",  1511, 1670),
    ("COR-B",  1671, 1878),
    ("Kinase", 1879, 2138),
    ("WD40",   2139, 2527),
]

LRRK2_STRUCTURES = [
    ("9OM2", "Cell_2026_Autoinhibited_GDP",      "A", "GDP", None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9YGT", "Cell_2026_GDP_Bound_Autoinhib",    "A", "GDP", None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9Y7A", "Cell_2026_GMPPNP_Inactive",        "A", "GNP", None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9Y7I", "Cell_2026_GMPPNP_Active_MLi2",     "A", "GNP", "A1N", "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9YBL", "Cell_2026_Asymmetric_Dimer_GDP",   "A", "GDP", None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9YCD", "Cell_2026_R1441C_Active_MLi2",     "A", None,  "A1N", "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9YBP", "Cell_2026_Apo_Active_ROC_State2",  "A", None,  None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("9YC8", "Cell_2026_Apo_Active_ROC_State1",  "B", None,  None,  "PMID:42575089", "Cell (Oct 2026); DOI:10.1016/j.cell.2026.07.027"),
    ("8TZC", "SciAdv_2023_G2019S_MLi2_TypeI",    "A", "GDP", "A1N", "PMID:38039358", "Sci Adv (2023); DOI:10.1126/sciadv.adk6191; C-term G2019S + MLi-2 (A1N) + DARPin E11"),
    ("8TZE", "SciAdv_2023_GZD824_TypeII",        "A", None,  "T3X", "PMID:38039358", "Sci Adv (2023); DOI:10.1126/sciadv.adk6191; C-term WT + Type II GZD-824 (T3X)"),
    ("8FO7", "CellDiscov_2024_LRRK2IN1_TypeI",   "C", "GDP", "4K4", "PMID:38263358", "Cell Discov (2024); DOI:10.1038/s41421-023-00639-8; LRRK2 + Type I LRRK2-IN-1 (4K4)"),
    ("8FO9", "Science_2023_Rab29_Tetramer",      "A", "GDP", "ATP", "PMID:38127736", "Science (2023); DOI:10.1126/science.adi9926; Rab29-LRRK2 asymmetric tetramer (A/C active, E/F inactive)"),
]

# Rost & Sander (1994) standard MaxASA values (A^2) for Relative Solvent Accessibility (RSA)
MAX_ASA_ROST_SANDER = {
    "ALA": 106.0, "ARG": 248.0, "ASN": 157.0, "ASP": 163.0, "CYS": 135.0,
    "GLN": 198.0, "GLU": 194.0, "GLY":  84.0, "HIS": 184.0, "ILE": 169.0,
    "LEU": 164.0, "LYS": 205.0, "MET": 188.0, "PHE": 197.0, "PRO": 136.0,
    "SER": 130.0, "THR": 142.0, "TRP": 227.0, "TYR": 222.0, "VAL": 142.0,
}

SNCA_STRUCTURES = [
    ("8A9L", "Brain_PD_DLB_Lewy_Fold",      "Human_Brain_Reference",  "Nature (2022); PMID:36108674; DOI:10.1038/s41586-022-05319-3; single protofilament (5-rung helical stack reconstructed from deposited mmCIF rise=4.76 A, twist=+0.86 deg)"),
    ("6XYO", "Brain_MSA_TypeI",             "Human_Brain_Reference",  "Nature (2020); PMID:32461689; asymmetric double protofilament"),
    ("31DJ", "Dec2026_Familial_E83Q",       "Published_Dec2026_Str",  "Structure (Dec 2026); PMID:43126138; DOI:10.1016/j.str.2026.11.003; Stahlberg lab recombinant E83Q"),
    ("9R9F", "Dec2026_Apo_Fibril",          "Dec2026_RCSB_Deposition","RCSB rel 2026-12-02 (Griesinger/Fernandez; no linked or independently located publication as of December 7, 2026)"),
    ("9RAB", "Dec2026_PcTS_Polymorph_P1",   "Dec2026_RCSB_Deposition","RCSB rel 2026-12-02 (Griesinger/Fernandez; single-protofilament PcTS polymorph P1; no linked or independently located publication as of December 7, 2026)"),
    ("9RAC", "Dec2026_PcTS_Polymorph_P2",   "Dec2026_RCSB_Deposition","RCSB rel 2026-12-02 (Griesinger/Fernandez; double-protofilament PcTS polymorph P2; no linked or independently located publication as of December 7, 2026)"),
    ("9XUN", "Dec2026_CG_Bound_Fibril",     "Dec2026_RCSB_Deposition","RCSB rel 2026-12-02 (Zhao/Cong Liu; CG-bound alpha-synuclein fibril; no linked or independently located publication as of December 7, 2026)"),
    ("9XUW", "Dec2026_ZDNA_Incubated",      "Dec2026_RCSB_Deposition","RCSB rel 2026-12-02 (Zhao/Cong Liu; Z-DNA co-assembled alpha-synuclein fibril; no linked or independently located publication as of December 7, 2026)"),
]

CLINVAR_VARIANTS = [
    ("LRRK2", "G2019S", "p.Gly2019Ser", 2019, "Kinase_DFG_Loop"),
    ("LRRK2", "I2020T", "p.Ile2020Thr", 2020, "Kinase_DFG_Loop"),
    ("LRRK2", "R1441C", "p.Arg1441Cys", 1441, "ROC_COR_Switch"),
    ("LRRK2", "R1441G", "p.Arg1441Gly", 1441, "ROC_COR_Switch"),
    ("LRRK2", "R1441H", "p.Arg1441His", 1441, "ROC_COR_Switch"),
    ("LRRK2", "Y1699C", "p.Tyr1699Cys", 1699, "COR-B_ROC_Interface"),
    ("LRRK2", "N1437H", "p.Asn1437His", 1437, "ROC_GTPase_Switch"),
    ("LRRK2", "G2385R", "p.Gly2385Arg", 2385, "WD40_Risk_Surface"),
    ("LRRK2", "R1628P", "p.Arg1628Pro", 1628, "COR-A_Risk_Lobe"),
    ("SNCA",  "A30P",   "p.Ala30Pro",   30,   "N_Terminal_Membrane"),
    ("SNCA",  "E46K",   "p.Glu46Lys",   46,   "N_Term_SaltBridge_Core"),
    ("SNCA",  "H50Q",   "p.His50Gln",   50,   "Pre_NAC_Interface"),
    ("SNCA",  "G51D",   "p.Gly51Asp",   51,   "Pre_NAC_Interface"),
    ("SNCA",  "A53T",   "p.Ala53Thr",   53,   "Pre_NAC_Interface"),
    ("SNCA",  "A53E",   "p.Ala53Glu",   53,   "Pre_NAC_Interface"),
    ("SNCA",  "E83Q",   "p.Glu83Gln",   83,   "NAC_Hydrophobic_Core"),
]


def lrrk2_domain(resnum: int) -> str:
    for dname, lo, hi in LRRK2_DOMAINS:
        if lo <= resnum <= hi:
            return dname
    return "Linker"


def ensure_cif(pdb_id: str) -> Path:
    fp = CACHE_DIR / f"{pdb_id}.cif"
    if not fp.exists():
        r = requests.get(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60)
        r.raise_for_status()
        fp.write_bytes(r.content)
    return fp


def fetch_rcsb_meta(pdb_id: str) -> dict:
    fp = META_CACHE / f"rcsb_{pdb_id}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))
    r = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=25)
    r.raise_for_status()
    d = r.json()
    res_l = d.get("rcsb_entry_info", {}).get("resolution_combined") or [None]
    cit = d.get("rcsb_primary_citation", {})
    out = {
        "pdb_id": pdb_id,
        "resolution_A": float(res_l[0]) if res_l[0] is not None else None,
        "release_date": (d.get("rcsb_accession_info", {}).get("initial_release_date") or "")[:10],
        "method": (d.get("exptl", [{}])[0].get("method") or ""),
        "title": d.get("struct", {}).get("title", ""),
        "rcsb_journal": cit.get("rcsb_journal_abbrev") or "",
        "rcsb_year": cit.get("year"),
        "rcsb_pmid": cit.get("pdbx_database_id_pub_med"),
        "rcsb_doi": cit.get("pdbx_database_id_doi"),
    }
    fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def fetch_open_targets() -> dict:
    fp = META_CACHE / "open_targets_lrrk2_snca.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))
    query = """
    query($ensg: String!) {
      target(ensemblId: $ensg) {
        id
        approvedSymbol
        approvedName
        geneticConstraint { constraintType exp obs oe oeLower oeUpper score }
        associatedDiseases(page: {index: 0, size: 25}) {
          rows {
            disease { id name }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    out = {}
    for sym, ensg in [("LRRK2", "ENSG00000188906"), ("SNCA", "ENSG00000145335")]:
        r = requests.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": query, "variables": {"ensg": ensg}},
            timeout=30,
        )
        r.raise_for_status()
        tgt = r.json()["data"]["target"]
        constraints = {c["constraintType"]: c for c in (tgt.get("geneticConstraint") or [])}
        pd_rows = {}
        for row in tgt["associatedDiseases"]["rows"]:
            did = row["disease"]["id"]
            if did in ("MONDO_0005180", "MONDO_0008199", "MONDO_0017279"):
                pd_rows[did] = {
                    "name": row["disease"]["name"],
                    "overall_score": round(float(row["score"]), 4),
                    "datatypes": {x["id"]: round(float(x["score"]), 4) for x in row["datatypeScores"]},
                }
        out[sym] = {
            "ensembl_id": ensg,
            "approved_name": tgt["approvedName"],
            "constraints": {
                k: {
                    "oe": round(float(v["oe"]), 4),
                    "obs": int(v["obs"]),
                    "exp": round(float(v["exp"]), 1),
                    "oeLower": round(float(v["oeLower"]), 4) if v.get("oeLower") is not None else None,
                    "oeUpper": round(float(v["oeUpper"]), 4) if v.get("oeUpper") is not None else None,
                }
                for k, v in constraints.items()
            },
            "diseases": pd_rows,
        }
    fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


def _ncbi_get_json(url: str, params: dict, retries: int = 6) -> dict:
    last_err = None
    for attempt in range(retries):
        time.sleep(0.6 + 0.8 * attempt)
        try:
            r = requests.get(url, params=params, timeout=25)
            if r.status_code == 429 or r.status_code >= 500:
                last_err = RuntimeError(f"HTTP {r.status_code}")
                time.sleep(2.0 * (attempt + 1))
                continue
            r.raise_for_status()
            return r.json()
        except Exception as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"NCBI request failed after {retries} attempts ({url}): {last_err}")


def fetch_clinvar_variant(gene: str, pchange: str) -> dict:
    key = f"{gene}_{pchange.replace('.', '_')}"
    fp = META_CACHE / f"clinvar_{key}.json"
    if fp.exists():
        return json.loads(fp.read_text(encoding="utf-8"))
    sr_json = _ncbi_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        {"db": "clinvar", "term": f'{gene}[gene] AND "{pchange}"', "retmax": 10, "retmode": "json"},
    )
    ids = sr_json.get("esearchresult", {}).get("idlist", [])
    chosen = None
    if ids:
        sm_json = _ncbi_get_json(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            {"db": "clinvar", "id": ",".join(ids), "retmode": "json"},
        )
        res = sm_json.get("result", {})
        # Strictly require exact protein change match "(p.XxxNNNyyy)" in ClinVar title!
        exact_token = f"({pchange})"
        cands = []
        for vid in ids:
            v = res.get(vid)
            if not isinstance(v, dict):
                continue
            title = v.get("title", "")
            if exact_token in title:
                cands.append((vid, v))
        # Prefer canonical RefSeq (NM_198578 for LRRK2, NM_000345 for SNCA) and single-nucleotide canonical record
        cands.sort(key=lambda x: (0 if ("NM_198578" in x[1].get("title", "") or "NM_000345" in x[1].get("title", "")) else 1, int(x[0])))
        if cands:
            vid, v = cands[0]
            gc = v.get("germline_classification", {})
            chosen = {
                "clinvar_id": f"VCV{int(vid):09d}",
                "numeric_id": str(vid),
                "title": v.get("title", ""),
                "clinical_significance": gc.get("description") or "not provided",
                "review_status": gc.get("review_status") or "",
                "last_evaluated": gc.get("last_evaluated") or "",
            }
    if chosen is None:
        chosen = {
            "clinvar_id": "Not_Found",
            "numeric_id": "",
            "title": "",
            "clinical_significance": "Not found in ClinVar",
            "review_status": "",
            "last_evaluated": "",
        }
    fp.write_text(json.dumps(chosen, indent=2), encoding="utf-8")
    return chosen


def clone_subset_model(residues_by_chain: Dict[str, List[Residue.Residue]], keep_het: bool = True) -> Model.Model:
    """Build a fresh clean Model TOP-DOWN (Structure -> Model -> Chain -> Residue -> Atom)
    containing only heavy atoms (no H, no water) so Bio.PDB Atom.full_id includes chain_id
    and never collides across multi-chain assemblies inside ShrakeRupley."""
    st = Structure.Structure("sub")
    m = Model.Model(0)
    st.add(m)
    for cid, reslist in residues_by_chain.items():
        if not reslist:
            continue
        ch = Chain.Chain(cid)
        m.add(ch)
        for res in reslist:
            if res.resname.strip() in ("HOH", "WAT"):
                continue
            if not keep_het and res.id[0] != " ":
                continue
            heavy = [
                at for at in res.get_atoms()
                if (at.element or "").strip().upper() not in ("H", "D")
            ]
            if not heavy:
                continue
            r_new = Residue.Residue(res.id, res.resname, res.segid)
            ch.add(r_new)
            for at in heavy:
                el = (at.element or "").strip().upper()
                at_copy = Atom.Atom(
                    at.get_name(),
                    at.get_coord().copy(),
                    at.get_bfactor(),
                    at.get_occupancy(),
                    at.get_altloc(),
                    at.get_fullname(),
                    at.get_serial_number(),
                    element=el if el else "C",
                )
                r_new.add(at_copy)
        if len(ch) == 0:
            m.detach_child(cid)
    return m


def compute_sasa_dict(model: Model.Model) -> Tuple[float, Dict[Tuple[str, Tuple], float]]:
    """Compute 160-point Biopython Shrake-Rupley SASA (1.40 A probe) with strict Atom.full_id uniqueness assertion."""
    atoms_chk = list(model.get_atoms())
    fids = {a.full_id for a in atoms_chk}
    assert len(fids) == len(atoms_chk), f"Duplicate Atom.full_id collision ({len(fids)} != {len(atoms_chk)})!"
    sr = ShrakeRupley(probe_radius=1.40, n_points=160)
    sr.compute(model, level="R")
    tot = 0.0
    per_res: Dict[Tuple[str, Tuple], float] = {}
    for ch in model:
        for res in ch:
            s = float(getattr(res, "sasa", 0.0))
            per_res[(ch.id, res.id)] = s
            tot += s
    return tot, per_res


def two_sided_bsa(
    group_a: Dict[str, List[Residue.Residue]],
    group_b: Dict[str, List[Residue.Residue]],
) -> Tuple[float, float, float, Dict[Tuple[str, Tuple], float]]:
    """Compute exact two-sided buried surface area between group_a and group_b.
    Returns (bsa_a, bsa_b, total_two_sided_bsa, delta_sasa_per_res_in_a).
    """
    if not any(group_a.values()) or not any(group_b.values()):
        return 0.0, 0.0, 0.0, {}
    ma = clone_subset_model(group_a, keep_het=True)
    mb = clone_subset_model(group_b, keep_het=True)
    # Merge into one combined model with unique chain IDs to avoid chain-ID collision within same chain!
    merged: Dict[str, List[Residue.Residue]] = {}
    a_key_map: Dict[Tuple[str, Tuple], Tuple[str, Tuple]] = {}
    b_keys: Set[Tuple[str, Tuple]] = set()
    used_cids: Set[str] = set()
    for cid, rlist in group_a.items():
        new_cid = cid
        while new_cid in used_cids:
            new_cid = f"{new_cid}_"
        used_cids.add(new_cid)
        merged[new_cid] = rlist
        for r in rlist:
            a_key_map[(new_cid, r.id)] = (cid, r.id)
    for cid, rlist in group_b.items():
        new_cid = cid
        if new_cid in used_cids:
            # Find a distinct single/short chain id
            for cand in "ZYXWVUTSRQPONMLKJIHGFEDCBA0123456789":
                if cand not in used_cids:
                    new_cid = cand
                    break
        used_cids.add(new_cid)
        merged[new_cid] = rlist
        for r in rlist:
            b_keys.add((new_cid, r.id))

    mab = clone_subset_model(merged, keep_het=True)
    tot_a, map_a = compute_sasa_dict(ma)
    tot_b, map_b = compute_sasa_dict(mb)
    _, map_ab = compute_sasa_dict(mab)

    ab_a_sum = 0.0
    delta_a: Dict[Tuple[str, Tuple], float] = {}
    for (mcid, rid), orig_k in a_key_map.items():
        s_free = map_a.get(orig_k, 0.0)
        s_bound = map_ab.get((mcid, rid), 0.0)
        ab_a_sum += s_bound
        delta_a[orig_k] = max(0.0, s_free - s_bound)

    ab_b_sum = sum(map_ab.get(k, 0.0) for k in b_keys)
    bsa_a = max(0.0, tot_a - ab_a_sum)
    bsa_b = max(0.0, tot_b - ab_b_sum)
    return bsa_a, bsa_b, bsa_a + bsa_b, delta_a


def kabsch_rmsd(coords_p: np.ndarray, coords_q: np.ndarray) -> float:
    """Exact Kabsch-aligned RMSD (A) between two equal-length Nx3 coordinate arrays."""
    assert len(coords_p) == len(coords_q) and len(coords_p) >= 3
    p = coords_p - coords_p.mean(axis=0)
    q = coords_q - coords_q.mean(axis=0)
    h = p.T @ q
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    p_aligned = p @ rot.T
    diff = p_aligned - q
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def ca_rmsd_between_chains(
    ch1: Chain.Chain,
    ch2: Chain.Chain,
    res_min: int,
    res_max: int,
) -> Tuple[Optional[float], int]:
    map1 = {r.id[1]: r["CA"].get_coord() for r in ch1 if r.id[0] == " " and "CA" in r and res_min <= r.id[1] <= res_max}
    map2 = {r.id[1]: r["CA"].get_coord() for r in ch2 if r.id[0] == " " and "CA" in r and res_min <= r.id[1] <= res_max}
    shared = sorted(set(map1) & set(map2))
    if len(shared) < 10:
        return None, len(shared)
    p = np.array([map1[k] for k in shared], dtype=float)
    q = np.array([map2[k] for k in shared], dtype=float)
    return kabsch_rmsd(p, q), len(shared)


def residue_heavy_coords(res: Residue.Residue) -> np.ndarray:
    pts = [at.get_coord() for at in res.get_atoms() if (at.element or "").strip().upper() not in ("H", "D")]
    return np.array(pts, dtype=float) if pts else np.zeros((0, 3))


def snca_domain(resnum: int) -> str:
    if resnum <= 60:
        return "N-term"
    if resnum <= 95:
        return "NAC"
    return "C-term"


def min_dist_res_to_residues(res: Residue.Residue, others: List[Residue.Residue], dom_fn=lrrk2_domain) -> Tuple[Optional[float], str]:
    c1 = residue_heavy_coords(res)
    if len(c1) == 0:
        return None, ""
    best_d = 1e9
    best_lbl = ""
    for r2 in others:
        c2 = residue_heavy_coords(r2)
        if len(c2) == 0:
            continue
        dists = np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=2)
        d = float(dists.min())
        if d < best_d:
            best_d = d
            dom = dom_fn(r2.id[1]) if r2.id[0] == " " else r2.resname.strip()
            best_lbl = f"{r2.resname.strip()}{r2.id[1]}({dom})"
    return (best_d if best_d < 1e8 else None), best_lbl


def build_8a9l_helical_stack(
    cif_path: Path,
    model_orig: Model.Model,
    n_rungs: int = 5,
    include_non_snca_islands: bool = False,
) -> Tuple[Model.Model, str, str]:
    """Reconstruct a 5-rung helical stack of human brain Lewy fold (PDB 8A9L) by iterating the exact
    deposited mmCIF assembly operators (_pdbx_struct_oper_list op 2 [k=-1,-2] and op 3 [k=+1,+2],
    corresponding to _em_helical_entity rise=4.76 A, twist=+0.86 deg with deposited helical-axis
    translations) so interior-rung residue SASA is unbiased by missing adjacent beta-sheet rungs.
    Optionally includes the deposited non-synuclein density islands (Chains B and C) for sensitivity."""
    d = MMCIF2Dict(str(cif_path))
    rise = float(d["_em_helical_entity.axial_rise_per_subunit"][0])
    twist_deg = float(d["_em_helical_entity.angular_rotation_per_subunit"][0])
    note = f"mmCIF_deposited_struct_oper_list(rise={rise:.2f}A,twist={twist_deg:+.2f}deg)"

    op_ids = d["_pdbx_struct_oper_list.id"]
    ops: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for idx, oid in enumerate(op_ids):
        mat = np.array([
            [float(d["_pdbx_struct_oper_list.matrix[1][1]"][idx]), float(d["_pdbx_struct_oper_list.matrix[1][2]"][idx]), float(d["_pdbx_struct_oper_list.matrix[1][3]"][idx])],
            [float(d["_pdbx_struct_oper_list.matrix[2][1]"][idx]), float(d["_pdbx_struct_oper_list.matrix[2][2]"][idx]), float(d["_pdbx_struct_oper_list.matrix[2][3]"][idx])],
            [float(d["_pdbx_struct_oper_list.matrix[3][1]"][idx]), float(d["_pdbx_struct_oper_list.matrix[3][2]"][idx]), float(d["_pdbx_struct_oper_list.matrix[3][3]"][idx])],
        ], dtype=float)
        vec = np.array([
            float(d["_pdbx_struct_oper_list.vector[1]"][idx]),
            float(d["_pdbx_struct_oper_list.vector[2]"][idx]),
            float(d["_pdbx_struct_oper_list.vector[3]"][idx]),
        ], dtype=float)
        ops[str(oid)] = (mat, vec)

    R_neg, t_neg = ops["2"]
    R_pos, t_pos = ops["3"]

    def apply_k_steps(xyz: np.ndarray, k: int) -> np.ndarray:
        pt = xyz.astype(float).copy()
        if k > 0:
            for _ in range(k):
                pt = R_pos @ pt + t_pos
        elif k < 0:
            for _ in range(-k):
                pt = R_neg @ pt + t_neg
        return pt

    st_stack = Structure.Structure("8A9L_stack")
    m_stack = Model.Model(0)
    st_stack.add(m_stack)
    rung_ids = ["M", "N", "A", "P", "Q"]  # A is central rung (k=0)
    offsets = [-2, -1, 0, 1, 2]
    island_cids = "BCDEFGHIJKLORSTUVWXYZ"
    isl_idx = 0
    for cid_new, k in zip(rung_ids, offsets):
        chains_to_build = [("A", cid_new)]
        if include_non_snca_islands:
            for orig_ch in model_orig:
                if orig_ch.id != "A":
                    chains_to_build.append((orig_ch.id, island_cids[isl_idx]))
                    isl_idx += 1
        for orig_cid, target_cid in chains_to_build:
            ch_new = Chain.Chain(target_cid)
            m_stack.add(ch_new)
            for res in model_orig[orig_cid]:
                if res.resname.strip() in ("HOH", "WAT"):
                    continue
                if orig_cid == "A" and res.id[0] != " ":
                    continue
                r_new = Residue.Residue(res.id, res.resname, res.segid)
                ch_new.add(r_new)
                for at in res.get_atoms():
                    el = (at.element or "").strip().upper()
                    if el in ("H", "D"):
                        continue
                    new_xyz = apply_k_steps(at.get_coord(), k)
                    r_new.add(Atom.Atom(
                        at.get_name(), new_xyz, at.get_bfactor(), at.get_occupancy(),
                        at.get_altloc(), at.get_fullname(), at.get_serial_number(),
                        element=el if el else "C",
                    ))
    return m_stack, "A", note


def cluster_protofilaments(model: Model.Model) -> List[List[Chain.Chain]]:
    """Group alpha-synuclein fibril chains (>=30 AA) into protofilaments by XY centroid proximity (<12 A),
    sorting rungs within each protofilament by Z centroid."""
    prot_chains = []
    for ch in model:
        cas = np.array([r["CA"].get_coord() for r in ch if r.id[0] == " " and "CA" in r])
        if len(cas) >= 30:
            prot_chains.append((ch, cas.mean(axis=0)))
    clusters: List[List[Tuple[Chain.Chain, np.ndarray]]] = []
    for ch, cen in prot_chains:
        placed = False
        for cl in clusters:
            ref_xy = cl[0][1][:2]
            if np.linalg.norm(cen[:2] - ref_xy) < 12.0:
                cl.append((ch, cen))
                placed = True
                break
        if not placed:
            clusters.append([(ch, cen)])
    out = []
    for cl in clusters:
        cl.sort(key=lambda x: x[1][2])
        out.append([x[0] for x in cl])
    out.sort(key=lambda cl: -len(cl))
    return out


def main():
    print("=== Module 1: LRRK2 (Cell 2026) & Alpha-Synuclein (Nov-Dec 2026) Structural + Open Targets + ClinVar Audit ===")

    # 1. Open Targets live query
    print("\n[1/4] Fetching Open Targets GraphQL genetics & gnomAD constraints...")
    ot = fetch_open_targets()
    for sym, info in ot.items():
        pd_m = info["diseases"].get("MONDO_0005180", {})
        c_lof = info["constraints"].get("lof", {})
        c_mis = info["constraints"].get("mis", {})
        c_syn = info["constraints"].get("syn", {})
        print(
            f"  {sym} ({info['ensembl_id']}): MONDO_0005180 overall={pd_m.get('overall_score')} "
            f"| datatypes={pd_m.get('datatypes')} "
            f"| gnomAD o/e syn={c_syn.get('oe')} mis={c_mis.get('oe')} lof={c_lof.get('oe')} ({c_lof.get('obs')}/{c_lof.get('exp')})"
        )

    parser = MMCIFParser(QUIET=True)

    # 2. LRRK2 structural audit (12 structures)
    print("\n[2/4] Auditing 12 LRRK2 cryo-EM structures (8 Cell 2026 + 4 inhibitor/Rab29 references)...")
    lrrk2_models: Dict[str, Model.Model] = {}
    lrrk2_main_chains: Dict[str, Chain.Chain] = {}
    lrrk2_per_res_sasa: Dict[str, Dict[int, float]] = {}
    lrrk2_state_rows: List[dict] = []
    pdb_sasa_rows: List[dict] = []

    for pid, label, main_cid, nuc_ccd, inh_ccd, pmid_str, cit_note in LRRK2_STRUCTURES:
        fp = ensure_cif(pid)
        meta = fetch_rcsb_meta(pid)
        struct = parser.get_structure(pid, str(fp))
        model = struct[0]
        lrrk2_models[pid] = model
        ch = model[main_cid]
        lrrk2_main_chains[pid] = ch

        aa_res = [r for r in ch if r.id[0] == " "]
        res_nums = [r.id[1] for r in aa_res]
        res_min, res_max = min(res_nums), max(res_nums)
        n_res = len(aa_res)

        # Full monomer protein-only SASA (excluding ligands so SASA changes measure protein conformation!)
        m_prot = clone_subset_model({main_cid: aa_res}, keep_het=False)
        tot_sasa, res_map = compute_sasa_dict(m_prot)
        lrrk2_per_res_sasa[pid] = {rid[1]: val for (_, rid), val in res_map.items()}

        # Partition residues into canonical domains
        dom_res: Dict[str, List[Residue.Residue]] = {d[0]: [] for d in LRRK2_DOMAINS}
        for r in aa_res:
            dn = lrrk2_domain(r.id[1])
            if dn in dom_res:
                dom_res[dn].append(r)

        # Inter-domain two-sided BSAs (export None -> 'NA' whenever either domain has zero modeled residues!)
        lrr_res = dom_res["LRR"]
        kw_res = dom_res["Kinase"] + dom_res["WD40"]
        roc_res = dom_res["ROC"]
        cor_res = dom_res["COR-A"] + dom_res["COR-B"]
        corb_res = dom_res["COR-B"]
        kin_res = dom_res["Kinase"]

        lrr_kw_a, lrr_kw_b, lrr_kw_tot = (None, None, None)
        if lrr_res and kw_res:
            lrr_kw_a, lrr_kw_b, lrr_kw_tot, _ = two_sided_bsa({main_cid: lrr_res}, {main_cid: kw_res})

        roc_cor_a, roc_cor_b, roc_cor_tot = (None, None, None)
        if roc_res and cor_res:
            roc_cor_a, roc_cor_b, roc_cor_tot, _ = two_sided_bsa({main_cid: roc_res}, {main_cid: cor_res})

        roc_kin_a, roc_kin_b, roc_kin_tot = (None, None, None)
        if roc_res and kin_res:
            roc_kin_a, roc_kin_b, roc_kin_tot, _ = two_sided_bsa({main_cid: roc_res}, {main_cid: kin_res})

        corb_kin_a, corb_kin_b, corb_kin_tot = (None, None, None)
        if corb_res and kin_res:
            corb_kin_a, corb_kin_b, corb_kin_tot, _ = two_sided_bsa({main_cid: corb_res}, {main_cid: kin_res})

        def _fmt_bsa(val: Optional[float]) -> str:
            return f"{val:.2f}" if val is not None else "NA"

        # Small-molecule inhibitor two-sided BSA (true protein + ligand)
        inh_bsa_p, inh_bsa_l, inh_bsa_tot = 0.0, 0.0, 0.0
        inh_found = "None"
        if inh_ccd:
            lig_res = [r for r in ch if r.id[0] != " " and r.resname.strip() == inh_ccd]
            if lig_res:
                inh_found = inh_ccd
                inh_bsa_p, inh_bsa_l, inh_bsa_tot, _ = two_sided_bsa({main_cid: aa_res}, {main_cid: lig_res})

        # Guanine nucleotide (GDP / GNP) two-sided BSA
        nuc_bsa_p, nuc_bsa_l, nuc_bsa_tot = 0.0, 0.0, 0.0
        nuc_found = "None"
        if nuc_ccd:
            n_res_l = [r for r in ch if r.id[0] != " " and r.resname.strip() == nuc_ccd]
            if n_res_l:
                nuc_found = nuc_ccd
                nuc_bsa_p, nuc_bsa_l, nuc_bsa_tot, _ = two_sided_bsa({main_cid: aa_res}, {main_cid: n_res_l})

        # Partner / Oligomer interface BSA (for 9YBL asymmetric dimer and 8FO9 Rab29 tetramer)
        olig_bsa_a, olig_bsa_b, olig_bsa_tot, olig_note = 0.0, 0.0, 0.0, "Monomer_deposited"
        if pid == "9YBL":
            ch_c = model["C"]
            c_aa = [r for r in ch_c if r.id[0] == " "]
            olig_bsa_a, olig_bsa_b, olig_bsa_tot, _ = two_sided_bsa({"A": aa_res}, {"C": c_aa})
            olig_note = "Asymmetric_dimer_ChainA_vs_ChainC"
        elif pid == "8FO9":
            # Active protomer A vs Rab29 (B) and vs inactive protomer E
            ch_e = model["E"]
            e_aa = [r for r in ch_e if r.id[0] == " "]
            olig_bsa_a, olig_bsa_b, olig_bsa_tot, _ = two_sided_bsa({"A": aa_res}, {"E": e_aa})
            olig_note = "Tetramer_ActiveA_vs_InactiveE"
        elif pid == "8TZC":
            ch_b = model["B"]
            b_aa = [r for r in ch_b if r.id[0] == " "]
            olig_bsa_a, olig_bsa_b, olig_bsa_tot, _ = two_sided_bsa({"A": aa_res}, {"B": b_aa})
            olig_note = "DARPin_E11_ChainB_vs_LRRK2_ChainA"

        lrr_resolved = len(lrr_res)
        if lrr_kw_tot is not None and lrr_kw_tot > 100.0:
            lrr_status = "LRR_Docked_Autoinhibited"
        elif lrr_resolved == 0:
            lrr_status = "LRR_Unresolved_Disordered"
        else:
            lrr_status = f"LRR_Mostly_Unresolved_{lrr_resolved}aa_0BSA"

        state_row = {
            "pdb_id": pid,
            "state_label": label,
            "chain": main_cid,
            "resolution_A": f"{meta['resolution_A']:.2f}" if meta["resolution_A"] else "",
            "release_date": meta["release_date"],
            "resolved_range": f"{res_min}-{res_max}",
            "n_resolved_aa": n_res,
            "lrr_resolved_aa": lrr_resolved,
            "roc_resolved_aa": len(roc_res),
            "lrr_docked_status": lrr_status,
            "nucleotide_ccd": nuc_found,
            "nucleotide_two_sided_bsa_A2": f"{nuc_bsa_tot:.2f}",
            "inhibitor_ccd": inh_found,
            "inhibitor_prot_bsa_A2": f"{inh_bsa_p:.2f}",
            "inhibitor_lig_bsa_A2": f"{inh_bsa_l:.2f}",
            "inhibitor_two_sided_bsa_A2": f"{inh_bsa_tot:.2f}",
            "lrr_vs_kin_wd40_two_sided_bsa_A2": _fmt_bsa(lrr_kw_tot),
            "roc_vs_cor_two_sided_bsa_A2": _fmt_bsa(roc_cor_tot),
            "roc_vs_kinase_two_sided_bsa_A2": _fmt_bsa(roc_kin_tot),
            "corb_vs_kinase_two_sided_bsa_A2": _fmt_bsa(corb_kin_tot),
            "oligomer_interface_note": olig_note,
            "oligomer_two_sided_bsa_A2": f"{olig_bsa_tot:.2f}",
            "rmsd_rc_kw_vs_9OM2_A": "",
            "rmsd_kinase_vs_9OM2_A": "",
            "rmsd_rc_kw_vs_9Y7I_A": "",
            "pmid_ref": pmid_str,
            "citation_note": cit_note,
        }
        lrrk2_state_rows.append(state_row)

        # Select primary resolved interface cleanly (never report NA domain as 0.00!)
        if lrr_kw_tot is not None and lrr_kw_tot > 0:
            prim_type, p_s1, p_s2, p_tot = "LRR_vs_Kinase+WD40", lrr_kw_a, lrr_kw_b, lrr_kw_tot
        elif roc_cor_tot is not None:
            prim_type, p_s1, p_s2, p_tot = "ROC_vs_COR", roc_cor_a, roc_cor_b, roc_cor_tot
        else:
            prim_type, p_s1, p_s2, p_tot = "CORB_vs_Kinase", corb_kin_a, corb_kin_b, corb_kin_tot

        # Also add summary row to master lrrk2_snca_pdb_sasa.csv
        pdb_sasa_rows.append({
            "protein_family": "LRRK2",
            "pdb_id": pid,
            "structure_label": label,
            "release_date": meta["release_date"],
            "resolution_A": f"{meta['resolution_A']:.2f}" if meta["resolution_A"] else "",
            "publication_status": cit_note,
            "chains_analyzed": main_cid if pid not in ("9YBL", "8FO9", "8TZC") else f"{main_cid}+partner",
            "resolved_core_range": f"{res_min}-{res_max}",
            "n_resolved_aa_per_protomer": n_res,
            "primary_interface_type": prim_type,
            "interface_side1_bsa_A2": _fmt_bsa(p_s1),
            "interface_side2_bsa_A2": _fmt_bsa(p_s2),
            "interface_two_sided_bsa_A2": _fmt_bsa(p_tot),
            "secondary_or_ligand_interface": f"{inh_found}_two_sided={inh_bsa_tot:.2f}A2; {nuc_found}_two_sided={nuc_bsa_tot:.2f}A2; {olig_note}={olig_bsa_tot:.2f}A2",
            "motif_or_domain_sasa_metric": f"LRR_KinWD40_BSA={_fmt_bsa(lrr_kw_tot)}; ROC_COR_BSA={_fmt_bsa(roc_cor_tot)}; CORB_Kin_BSA={_fmt_bsa(corb_kin_tot)}; ROC_Kin_BSA={_fmt_bsa(roc_kin_tot)}",
            "jaccard_vs_reference": "",
            "ca_rmsd_vs_reference_A": "",
        })
        print(
            f"  {pid} ({label:30s}) | {meta['resolution_A']:.2f} A | AA={res_min}-{res_max} ({n_res}) | "
            f"LRR-KW={_fmt_bsa(lrr_kw_tot):>7s} | ROC-COR={_fmt_bsa(roc_cor_tot):>7s} | CORB-Kin={_fmt_bsa(corb_kin_tot):>7s} | "
            f"ROC-Kin={_fmt_bsa(roc_kin_tot):>6s} | Inh({inh_found})={inh_bsa_tot:6.1f} | Olig={olig_bsa_tot:7.1f}"
        )

    # Compute exact structural RMSDs across all LRRK2 states vs 9OM2 (autoinhibited) and 9Y7I (active)
    ch_9om2 = lrrk2_main_chains["9OM2"]
    ch_9y7i = lrrk2_main_chains["9Y7I"]
    for row in lrrk2_state_rows:
        pid = row["pdb_id"]
        ch = lrrk2_main_chains[pid]
        r_rckw_9om2, n1 = ca_rmsd_between_chains(ch, ch_9om2, 1335, 2525)
        r_kin_9om2, n2 = ca_rmsd_between_chains(ch, ch_9om2, 1879, 2138)
        r_rckw_9y7i, n3 = ca_rmsd_between_chains(ch, ch_9y7i, 1335, 2525)
        row["rmsd_rc_kw_vs_9OM2_A"] = f"{r_rckw_9om2:.2f}" if r_rckw_9om2 is not None else "NA"
        row["rmsd_kinase_vs_9OM2_A"] = f"{r_kin_9om2:.2f}" if r_kin_9om2 is not None else "NA"
        row["rmsd_rc_kw_vs_9Y7I_A"] = f"{r_rckw_9y7i:.2f}" if r_rckw_9y7i is not None else "NA"
        for prow in pdb_sasa_rows:
            if prow["pdb_id"] == pid:
                prow["ca_rmsd_vs_reference_A"] = f"{r_rckw_9om2:.2f} (n={n1} CA vs 9OM2)" if r_rckw_9om2 is not None else "NA"
        print(f"  RMSD {pid}: RC-KW vs 9OM2 = {row['rmsd_rc_kw_vs_9OM2_A']} A (n={n1}), Kin vs 9OM2 = {row['rmsd_kinase_vs_9OM2_A']} A (n={n2}), RC-KW vs 9Y7I = {row['rmsd_rc_kw_vs_9Y7I_A']} A (n={n3})")

    # Also compute 8FO9 Rab29-to-LRRK2 exact BSA and append note
    m_8fo9 = lrrk2_models["8FO9"]
    rab_bsa_a, rab_bsa_b, rab_bsa_tot, _ = two_sided_bsa(
        {"E": [r for r in m_8fo9["E"] if r.id[0] == " "]},
        {"B": [r for r in m_8fo9["B"] if r.id[0] == " "]},
    )
    print(f"  8FO9 Rab29(B) vs LRRK2(E) two-sided BSA = {rab_bsa_tot:.2f} A2 (LRRK2={rab_bsa_a:.2f}, Rab29={rab_bsa_b:.2f})")

    # 3. Alpha-synuclein fibril polymorph structural audit (8 structures)
    print("\n[3/4] Auditing 8 alpha-synuclein cryo-EM fibril polymorphs (6 Nov-Dec 2026 vs 8A9L Lewy & 6XYO MSA)...")
    snca_central_chains: Dict[str, Chain.Chain] = {}
    snca_central_res_sasa: Dict[str, Dict[int, float]] = {}
    snca_core_sets: Dict[str, Set[int]] = {}

    # Load 8A9L first as the authentic human brain PD/DLB Lewy fold reference (protein-only AND +Chain B/C island sensitivity!)
    fp_8a9l = ensure_cif("8A9L")
    m_8a9l_orig = parser.get_structure("8A9L", str(fp_8a9l))[0]
    m_8a9l_stack, cid_8a9l_mid, note_8a9l = build_8a9l_helical_stack(fp_8a9l, m_8a9l_orig, n_rungs=5, include_non_snca_islands=False)
    m_8a9l_stack_bc, _, _ = build_8a9l_helical_stack(fp_8a9l, m_8a9l_orig, n_rungs=5, include_non_snca_islands=True)
    _, smap_8a9l_bc = compute_sasa_dict(m_8a9l_stack_bc)
    mid_8a9l_bc = {rid[1]: val for (cid, rid), val in smap_8a9l_bc.items() if cid == cid_8a9l_mid}
    bc_mc_mean = sum(mid_8a9l_bc[r] for r in range(36, 43)) / 7.0
    bc_nac_mean = sum(mid_8a9l_bc[r] for r in range(61, 96)) / 35.0
    bc_e83 = mid_8a9l_bc[83]
    print(f"  8A9L +non-synuclein islands (Chains B/C) sensitivity: 36-42={bc_mc_mean:.2f} A2/res, NAC61-95={bc_nac_mean:.2f} A2/res, E83={bc_e83:.2f} A2")
    ch_8a9l_ref = m_8a9l_stack[cid_8a9l_mid]
    core_8a9l = {r.id[1] for r in ch_8a9l_ref if r.id[0] == " "}

    fp_6xyo = ensure_cif("6XYO")
    m_6xyo_orig = parser.get_structure("6XYO", str(fp_6xyo))[0]
    pfs_6xyo = cluster_protofilaments(m_6xyo_orig)
    ch_6xyo_ref = pfs_6xyo[0][len(pfs_6xyo[0]) // 2]

    for pid, label, pub_cat, pub_note in SNCA_STRUCTURES:
        fp = ensure_cif(pid)
        meta = fetch_rcsb_meta(pid)
        if pid == "8A9L":
            model_eval = m_8a9l_stack
            pfs = [[m_8a9l_stack[c] for c in ["M", "N", "A", "P", "Q"]]]
            zdna_chains = []
        else:
            model_orig = parser.get_structure(pid, str(fp))[0]
            pfs = cluster_protofilaments(model_orig)
            # For very long 21-rung 9XUW, extract clean central 5-rung window of each protofilament for comparable interior SASA!
            if len(pfs[0]) > 7:
                trimmed_pfs = []
                for pf in pfs:
                    mid = len(pf) // 2
                    trimmed_pfs.append(pf[max(0, mid - 2): min(len(pf), mid + 3)])
                pfs = trimmed_pfs
            # Identify any nucleic acid (Z-DNA) chains in 9XUW
            zdna_chains = []
            for ch in model_orig:
                na_res = [r for r in ch if r.id[0] == " " and r.resname.strip() in ("DG", "DC", "DA", "DT", "G", "C", "A", "U")]
                if len(na_res) >= 4:
                    zdna_chains.append(ch)
            # Build protein-only fibril assembly model for central-rung SASA
            sub_dict = {ch.id: [r for r in ch if r.id[0] == " "] for pf in pfs for ch in pf}
            model_eval = clone_subset_model(sub_dict, keep_het=False)

        n_pf = len(pfs)
        n_rungs = len(pfs[0])
        pf1_mid_ch = pfs[0][n_rungs // 2]
        snca_central_chains[pid] = pf1_mid_ch
        core_set = {r.id[1] for r in pf1_mid_ch if r.id[0] == " "}
        snca_core_sets[pid] = core_set
        core_min, core_max = min(core_set), max(core_set)

        # Compute full fibril-context per-residue SASA for central rung of PF1
        _, full_sasa_map = compute_sasa_dict(model_eval)
        mid_res_sasa = {rid[1]: val for (cid, rid), val in full_sasa_map.items() if cid == pf1_mid_ch.id}
        snca_central_res_sasa[pid] = mid_res_sasa

        # Compute exact per-rung protofilament-protofilament two-sided BSA
        # Use central rung of PF1 + central rung of PF2? Better: compute total BSA between FULL PF1 stack and FULL PF2 stack,
        # then normalize per rung (and ALSO report central-rung PF1 + central-rung PF2 BSA!) — wait: normalizing interior rung
        # directly by computing delta_sasa of PF1 central rung + PF2 central rung upon docking PF1 stack against PF2 stack avoids end-rung edge effects!
        pf_bsa_1, pf_bsa_2, pf_bsa_tot = 0.0, 0.0, 0.0
        if n_pf >= 2:
            pf1_dict = {ch.id: [r for r in ch if r.id[0] == " "] for ch in pfs[0]}
            pf2_dict = {ch.id: [r for r in ch if r.id[0] == " "] for ch in pfs[1]}
            pf2_mid_ch = pfs[1][len(pfs[1]) // 2]
            # SASA of PF1 alone, PF2 alone, and PF1+PF2 complex
            _, map_pf1 = compute_sasa_dict(clone_subset_model(pf1_dict, keep_het=False))
            _, map_pf2 = compute_sasa_dict(clone_subset_model(pf2_dict, keep_het=False))
            merged_pf = dict(pf1_dict)
            merged_pf.update(pf2_dict)
            _, map_both = compute_sasa_dict(clone_subset_model(merged_pf, keep_het=False))
            # Exact central-rung two-sided protofilament BSA (interior rung PF1 + interior rung PF2)
            s1_free = sum(v for (c, _), v in map_pf1.items() if c == pf1_mid_ch.id)
            s1_bound = sum(v for (c, _), v in map_both.items() if c == pf1_mid_ch.id)
            s2_free = sum(v for (c, _), v in map_pf2.items() if c == pf2_mid_ch.id)
            s2_bound = sum(v for (c, _), v in map_both.items() if c == pf2_mid_ch.id)
            pf_bsa_1 = max(0.0, s1_free - s1_bound)
            pf_bsa_2 = max(0.0, s2_free - s2_bound)
            pf_bsa_tot = pf_bsa_1 + pf_bsa_2

        # Compute Z-DNA contact BSA if present (9XUW — total across full 21-rung assembly: 42 protein + 2 DNA = 44 chains)
        zdna_note = "None"
        if zdna_chains:
            m_full = parser.get_structure(pid, str(fp))[0]
            prot_d = {ch.id: [r for r in ch if r.id[0] == " "] for ch in m_full if len([r for r in ch if r.id[0] == " " and "CA" in r]) >= 30}
            dna_d = {ch.id: [r for r in ch if r.id[0] == " "] for ch in zdna_chains}
            zb_p, zb_d, zb_tot, _ = two_sided_bsa(prot_d, dna_d)
            n_tot_chains = len(prot_d) + len(dna_d)
            zdna_note = f"Z-DNA_full_21rung_two_sided_BSA={zb_tot:.2f}A2 (prot={zb_p:.2f}, dna={zb_d:.2f}; total across full {len(prot_d)} protein + {len(dna_d)} DNA = {n_tot_chains}-chain assembly)"
        elif pid == "8A9L":
            zdna_note = f"Chain_BC_island_sensitivity: 36-42={bc_mc_mean:.2f}A2; NAC61-95={bc_nac_mean:.2f}A2; E83={bc_e83:.2f}A2"

        # Master controller 36-42 (GVLYVGS) and NAC (61-95) solvent exposure + matched-residue ratio vs 8A9L!
        mc_res = [r for r in range(36, 43) if r in mid_res_sasa]
        nac_res = [r for r in range(61, 96) if r in mid_res_sasa]
        mc_tot = sum(mid_res_sasa[r] for r in mc_res)
        mc_mean = mc_tot / len(mc_res) if mc_res else float("nan")
        nac_tot = sum(mid_res_sasa[r] for r in nac_res)
        nac_mean = nac_tot / len(nac_res) if nac_res else float("nan")
        e83_sasa = mid_res_sasa.get(83, float("nan"))

        # Exact matched-residue 8A9L denominator for 36-42 so partial coverage (9R9F 1/7, 9RAB 4/7) is never compared to 7/7!
        ref_8a9l_map = snca_central_res_sasa["8A9L"]
        mc_matched_8a9l = sum(ref_8a9l_map[r] for r in mc_res if r in ref_8a9l_map) / len(mc_res) if mc_res else float("nan")
        mc_ratio_matched = (mc_mean / mc_matched_8a9l) if (mc_matched_8a9l and mc_matched_8a9l > 0) else float("nan")

        # Core overlap Jaccard & C-alpha RMSD vs human brain Lewy fold (8A9L) and MSA (6XYO)
        jac_8a9l = len(core_set & core_8a9l) / len(core_set | core_8a9l)
        rmsd_8a9l_all, n_sh_all = ca_rmsd_between_chains(pf1_mid_ch, ch_8a9l_ref, 1, 140)
        rmsd_8a9l_nac, n_sh_nac = ca_rmsd_between_chains(pf1_mid_ch, ch_8a9l_ref, 61, 95)
        rmsd_6xyo_all, n_sh_msa = ca_rmsd_between_chains(pf1_mid_ch, ch_6xyo_ref, 1, 140)

        pdb_sasa_rows.append({
            "protein_family": "SNCA",
            "pdb_id": pid,
            "structure_label": label,
            "release_date": meta["release_date"],
            "resolution_A": f"{meta['resolution_A']:.2f}" if meta["resolution_A"] else "",
            "publication_status": pub_note,
            "chains_analyzed": f"{n_pf}PFx{n_rungs}rungs(mid={pf1_mid_ch.id})" + (f";{note_8a9l}" if pid == "8A9L" else ""),
            "resolved_core_range": f"{core_min}-{core_max}",
            "n_resolved_aa_per_protomer": len(core_set),
            "primary_interface_type": "Single_Protofilament" if n_pf == 1 else "Double_Protofilament_CentralRung",
            "interface_side1_bsa_A2": f"{pf_bsa_1:.2f}",
            "interface_side2_bsa_A2": f"{pf_bsa_2:.2f}",
            "interface_two_sided_bsa_A2": f"{pf_bsa_tot:.2f}",
            "secondary_or_ligand_interface": zdna_note,
            "motif_or_domain_sasa_metric": (
                f"36-42_n={len(mc_res)}/7_mean={mc_mean:.2f}A2 (matched_8A9L={mc_matched_8a9l:.2f}A2, ratio={mc_ratio_matched:.2f}x); "
                f"NAC61-95_n={len(nac_res)}/35_mean={nac_mean:.2f}A2; "
                f"Pos83_SASA={e83_sasa:.2f}A2"
            ),
            "jaccard_vs_reference": f"{jac_8a9l:.4f} (vs 8A9L 31-100)",
            "ca_rmsd_vs_reference_A": (
                f"{rmsd_8a9l_all:.2f} vs 8A9L (n={n_sh_all}; NAC={rmsd_8a9l_nac:.2f},n={n_sh_nac}); "
                f"{rmsd_6xyo_all:.2f} vs 6XYO (n={n_sh_msa})"
            ),
        })
        print(
            f"  {pid} ({label:26s}) | {meta['resolution_A']:.2f} A | {n_pf}PF | core={core_min}-{core_max}({len(core_set)}) | "
            f"PF_BSA={pf_bsa_tot:6.1f} | 36-42({len(mc_res)}/7)={mc_mean:5.2f} (matched={mc_matched_8a9l:.2f}, {mc_ratio_matched:.2f}x) | "
            f"NAC({len(nac_res)}/35)={nac_mean:5.2f} | Res83={e83_sasa:5.2f} | Jac8A9L={jac_8a9l:.4f} | RMSD_8A9L={rmsd_8a9l_all:.2f}A (NAC={rmsd_8a9l_nac:.2f}A)"
        )

    # 4. Live ClinVar + 3D structural variant contact & Delta-SASA audit
    print("\n[4/4] Running live NCBI ClinVar API + 3D structural contact/Delta-SASA audit across 16 PD variants...")
    clinvar_rows: List[dict] = []

    ch_9ygt = lrrk2_main_chains["9YGT"]
    ch_9ycd = lrrk2_main_chains["9YCD"]
    ch_9ybp = lrrk2_main_chains["9YBP"]
    ch_9ybl_a = lrrk2_models["9YBL"]["A"]
    ch_9ybl_c = lrrk2_models["9YBL"]["C"]
    aa_9ybl_c = [r for r in ch_9ybl_c if r.id[0] == " "]
    lig_9y7i_a1n = [r for r in ch_9y7i if r.id[0] != " " and r.resname.strip() == "A1N"]
    lig_9om2_gdp = [r for r in ch_9om2 if r.id[0] != " " and r.resname.strip() == "GDP"]
    lig_9y7i_gnp = [r for r in ch_9y7i if r.id[0] != " " and r.resname.strip() == "GNP"]

    def _res_rsa(ch_obj: Chain.Chain, resnum: int, sasa_val: Optional[float]) -> Tuple[str, str]:
        if sasa_val is None or (" ", resnum, " ") not in ch_obj:
            return "NA", "NA"
        rn = ch_obj[(" ", resnum, " ")].resname.strip().upper()
        max_a = MAX_ASA_ROST_SANDER.get(rn)
        if not max_a:
            return rn, "NA"
        return rn, f"{100.0 * sasa_val / max_a:.1f}%"

    for gene, short_v, pchange, resnum, region_lbl in CLINVAR_VARIANTS:
        cv = fetch_clinvar_variant(gene, pchange)
        if gene == "LRRK2":
            s_9om2 = lrrk2_per_res_sasa["9OM2"].get(resnum)
            s_9ygt = lrrk2_per_res_sasa["9YGT"].get(resnum)
            s_9y7i = lrrk2_per_res_sasa["9Y7I"].get(resnum)
            s_9ycd = lrrk2_per_res_sasa["9YCD"].get(resnum)
            s_9ybp = lrrk2_per_res_sasa["9YBP"].get(resnum)
            ds_9y7i = (s_9y7i - s_9om2) if (s_9om2 is not None and s_9y7i is not None) else None
            ds_9ycd = (s_9ycd - s_9om2) if (s_9om2 is not None and s_9ycd is not None) else None
            rn_ref, rsa_ref = _res_rsa(ch_9om2, resnum, s_9om2)
            rn_s2, rsa_s2 = _res_rsa(ch_9y7i, resnum, s_9y7i)
            rn_s3, rsa_s3 = _res_rsa(ch_9ycd, resnum, s_9ycd)

            # Nearest heavy-atom cross-domain contact in 9OM2 and 9Y7I
            own_dom = lrrk2_domain(resnum)
            d_9om2, lbl_9om2 = (None, "")
            if (" ", resnum, " ") in ch_9om2:
                r_obj = ch_9om2[(" ", resnum, " ")]
                other_dom_res = [r for r in ch_9om2 if r.id[0] == " " and lrrk2_domain(r.id[1]) != own_dom]
                d_9om2, lbl_9om2 = min_dist_res_to_residues(r_obj, other_dom_res)

            d_9y7i, lbl_9y7i = (None, "")
            d_a1n, d_gnp = None, None
            if (" ", resnum, " ") in ch_9y7i:
                r_obj = ch_9y7i[(" ", resnum, " ")]
                other_dom_res = [r for r in ch_9y7i if r.id[0] == " " and lrrk2_domain(r.id[1]) != own_dom]
                d_9y7i, lbl_9y7i = min_dist_res_to_residues(r_obj, other_dom_res)
                d_a1n, _ = min_dist_res_to_residues(r_obj, lig_9y7i_a1n)
                d_gnp, _ = min_dist_res_to_residues(r_obj, lig_9y7i_gnp)

            d_dimer, lbl_dimer = (None, "")
            if (" ", resnum, " ") in ch_9ybl_a:
                r_obj = ch_9ybl_a[(" ", resnum, " ")]
                d_dimer, lbl_dimer = min_dist_res_to_residues(r_obj, aa_9ybl_c)

            d_gdp, _ = (None, "")
            if (" ", resnum, " ") in ch_9om2:
                d_gdp, _ = min_dist_res_to_residues(ch_9om2[(" ", resnum, " ")], lig_9om2_gdp)

            contact_flag = []
            if d_9om2 is not None and d_9om2 <= 4.0:
                contact_flag.append(f"9OM2_XDom:{lbl_9om2}({d_9om2:.2f}A)")
            if d_9y7i is not None and d_9y7i <= 4.0:
                contact_flag.append(f"9Y7I_XDom:{lbl_9y7i}({d_9y7i:.2f}A)")
            if d_dimer is not None and d_dimer <= 4.0:
                contact_flag.append(f"9YBL_Dimer:{lbl_dimer}({d_dimer:.2f}A)")
            if d_a1n is not None and d_a1n <= 5.0:
                contact_flag.append(f"MLi2_A1N({d_a1n:.2f}A)")
            if resnum == 1441:
                if short_v == "R1441C":
                    contact_flag.append(f"WT_Arg1441_9OM2_RSA={rsa_ref}->9Y7I_RSA={rsa_s2}; Mutant_Cys1441_9YCD_RSA={rsa_s3}")
                else:
                    contact_flag.append(f"WT_Arg1441_coords_only(no_{short_v}_cryoEM_model; 9YCD=Cys1441)")

            clinvar_rows.append({
                "gene": gene,
                "variant": short_v,
                "hgvs_p": pchange,
                "residue_num": resnum,
                "structural_region": region_lbl,
                "clinvar_id": cv["clinvar_id"],
                "clinvar_significance": cv["clinical_significance"],
                "clinvar_review_status": cv["review_status"],
                "resname_ref_s2_s3": f"{rn_ref}/{rn_s2}/{rn_s3}",
                "sasa_ref_state_A2": f"{s_9om2:.2f}" if s_9om2 is not None else "Unresolved",
                "rsa_ref_state_pct": rsa_ref,
                "sasa_state2_A2": f"{s_9y7i:.2f}" if s_9y7i is not None else "Unresolved",
                "rsa_state2_pct": rsa_s2,
                "sasa_state3_A2": f"{s_9ycd:.2f}" if s_9ycd is not None else "Unresolved",
                "rsa_state3_pct": rsa_s3,
                "delta_sasa_active_vs_autoinhib_A2": f"{ds_9y7i:+.2f}" if ds_9y7i is not None else "NA",
                "delta_sasa_r1441c_vs_autoinhib_A2": f"{ds_9ycd:+.2f}" if ds_9ycd is not None else "NA",
                "nearest_xdom_dist_ref_A": f"{d_9om2:.2f}" if d_9om2 is not None else "NA",
                "nearest_xdom_partner_ref": lbl_9om2 if lbl_9om2 else "NA",
                "nearest_xdom_dist_active_A": f"{d_9y7i:.2f}" if d_9y7i is not None else "NA",
                "nearest_xdom_partner_active": lbl_9y7i if lbl_9y7i else "NA",
                "nearest_dimer_or_pf_dist_A": f"{d_dimer:.2f}" if d_dimer is not None else "NA",
                "nearest_ligand_dist_A": f"MLi2={d_a1n:.2f};GDP={d_gdp:.2f};GNP={d_gnp:.2f}" if (d_a1n is not None and d_gdp is not None and d_gnp is not None) else "NA",
                "direct_contact_summary": "; ".join(contact_flag) if contact_flag else "Distal_or_IntraDomain",
            })
        else:
            # SNCA variant across 8A9L (Lewy), 6XYO (MSA), 31DJ (E83Q), and nearest PF2 distance in 31DJ & 6XYO
            s_8a9l = snca_central_res_sasa["8A9L"].get(resnum)
            s_6xyo = snca_central_res_sasa["6XYO"].get(resnum)
            s_31dj = snca_central_res_sasa["31DJ"].get(resnum)
            ds_e83q = (s_31dj - s_8a9l) if (s_31dj is not None and s_8a9l is not None) else None
            rn_ref, rsa_ref = _res_rsa(ch_8a9l_ref, resnum, s_8a9l)
            rn_s2, rsa_s2 = _res_rsa(ch_6xyo_ref, resnum, s_6xyo)

            # Nearest inter-protofilament heavy-atom distance in 31DJ (E83Q) and 6XYO (MSA)
            d_pf_31dj = None
            m_31dj = parser.get_structure("31DJ", str(ensure_cif("31DJ")))[0]
            pfs_31dj = cluster_protofilaments(m_31dj)
            ch_31dj_m = pfs_31dj[0][len(pfs_31dj[0]) // 2]
            rn_s3, rsa_s3 = _res_rsa(ch_31dj_m, resnum, s_31dj)
            pf2_31dj_res = [r for ch in pfs_31dj[1] for r in ch if r.id[0] == " "]
            if (" ", resnum, " ") in ch_31dj_m:
                d_pf_31dj, lbl_pf_31dj = min_dist_res_to_residues(ch_31dj_m[(" ", resnum, " ")], pf2_31dj_res, dom_fn=snca_domain)
            else:
                lbl_pf_31dj = "Outside_Core"

            d_pf_6xyo = None
            pf2_6xyo_res = [r for ch in pfs_6xyo[1] for r in ch if r.id[0] == " "]
            if (" ", resnum, " ") in ch_6xyo_ref:
                d_pf_6xyo, lbl_pf_6xyo = min_dist_res_to_residues(ch_6xyo_ref[(" ", resnum, " ")], pf2_6xyo_res, dom_fn=snca_domain)
            else:
                lbl_pf_6xyo = "Outside_Core"

            in_8a9l = resnum in snca_core_sets["8A9L"]
            in_31dj = resnum in snca_core_sets["31DJ"]
            in_9r9f = resnum in snca_core_sets["9R9F"]
            summary = f"8A9L_Core={'Yes' if in_8a9l else 'No'}; 31DJ_E83Q_Core={'Yes' if in_31dj else 'No'}; 9R9F_Core={'Yes' if in_9r9f else 'No'}"
            if d_pf_31dj is not None and d_pf_31dj <= 5.0:
                summary += f"; 31DJ_PF_interface({d_pf_31dj:.2f}A)"
            if d_pf_6xyo is not None and d_pf_6xyo <= 5.0:
                summary += f"; 6XYO_PF_interface({d_pf_6xyo:.2f}A)"

            clinvar_rows.append({
                "gene": gene,
                "variant": short_v,
                "hgvs_p": pchange,
                "residue_num": resnum,
                "structural_region": region_lbl,
                "clinvar_id": cv["clinvar_id"],
                "clinvar_significance": cv["clinical_significance"],
                "clinvar_review_status": cv["review_status"],
                "resname_ref_s2_s3": f"{rn_ref}/{rn_s2}/{rn_s3}",
                "sasa_ref_state_A2": f"{s_8a9l:.2f}" if s_8a9l is not None else "Outside_8A9L_Core",
                "rsa_ref_state_pct": rsa_ref,
                "sasa_state2_A2": f"{s_6xyo:.2f}" if s_6xyo is not None else "Outside_6XYO_Core",
                "rsa_state2_pct": rsa_s2,
                "sasa_state3_A2": f"{s_31dj:.2f}" if s_31dj is not None else "Outside_31DJ_Core",
                "rsa_state3_pct": rsa_s3,
                "delta_sasa_active_vs_autoinhib_A2": f"{ds_e83q:+.2f}" if ds_e83q is not None else "NA",
                "delta_sasa_r1441c_vs_autoinhib_A2": "NA",
                "nearest_xdom_dist_ref_A": f"{d_pf_6xyo:.2f}" if d_pf_6xyo is not None else "NA",
                "nearest_xdom_partner_ref": f"6XYO_PF2:{lbl_pf_6xyo}" if d_pf_6xyo is not None else "NA",
                "nearest_xdom_dist_active_A": f"{d_pf_31dj:.2f}" if d_pf_31dj is not None else "NA",
                "nearest_xdom_partner_active": f"31DJ_PF2:{lbl_pf_31dj}" if d_pf_31dj is not None else "NA",
                "nearest_dimer_or_pf_dist_A": f"{d_pf_31dj:.2f}" if d_pf_31dj is not None else "NA",
                "nearest_ligand_dist_A": "NA",
                "direct_contact_summary": summary,
            })
        print(
            f"  {gene:5s} {short_v:6s} | {cv['clinvar_id']} | sig={cv['clinical_significance']:45s} | "
            f"SASA={clinvar_rows[-1]['sasa_ref_state_A2']} -> {clinvar_rows[-1]['sasa_state2_A2']} / {clinvar_rows[-1]['sasa_state3_A2']} | "
            f"{clinvar_rows[-1]['direct_contact_summary']}"
        )

    # Append Open Targets genetic summary rows to lrrk2_snca_pdb_sasa.csv metadata? Better: save Open Targets in lrrk2_state_comparison.csv or a clean JSON + include exact OT rows cleanly.
    # Let's write the 3 tracked CSVs cleanly!
    def write_csv(path: Path, rows: List[dict]):
        assert rows, f"No rows to write to {path}"
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {path.name} ({len(rows)} rows)")

    write_csv(BASE_DIR / "lrrk2_snca_pdb_sasa.csv", pdb_sasa_rows)
    write_csv(BASE_DIR / "lrrk2_state_comparison.csv", lrrk2_state_rows)
    write_csv(BASE_DIR / "pd_clinvar_variant_structural_audit.csv", clinvar_rows)

    # Also export compact Open Targets CSV for zero-ambiguity tracking
    ot_rows = []
    for sym, info in ot.items():
        for did, dinfo in info["diseases"].items():
            ot_rows.append({
                "gene": sym,
                "ensembl_id": info["ensembl_id"],
                "disease_id": did,
                "disease_name": dinfo["name"],
                "overall_score": f"{dinfo['overall_score']:.4f}",
                "genetic_association": f"{dinfo['datatypes'].get('genetic_association', 0.0):.4f}",
                "genetic_literature": f"{dinfo['datatypes'].get('genetic_literature', 0.0):.4f}",
                "literature": f"{dinfo['datatypes'].get('literature', 0.0):.4f}",
                "affected_pathway": f"{dinfo['datatypes'].get('affected_pathway', 0.0):.4f}",
                "clinical": f"{dinfo['datatypes'].get('clinical', 0.0):.4f}",
                "gnomad_syn_oe": f"{info['constraints']['syn']['oe']:.4f}",
                "gnomad_mis_oe": f"{info['constraints']['mis']['oe']:.4f}",
                "gnomad_lof_oe": f"{info['constraints']['lof']['oe']:.4f}",
                "gnomad_lof_obs_exp": f"{info['constraints']['lof']['obs']}/{info['constraints']['lof']['exp']}",
            })
    write_csv(BASE_DIR / "open_targets_pd_genetics.csv", ot_rows)
    print("\n=== Module 1 Complete ===")


if __name__ == "__main__":
    main()

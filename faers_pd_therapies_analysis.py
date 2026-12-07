"""Module 3: 39-Quarter Official FDA FAERS QDE (2017Q1-2026Q3) Pharmacovigilance,
PD-Stratified Disproportionality, Exact Two-Sided Fisher DDI Contrasts (BH-FDR Adjusted),
OpenFDA API Contract Unit Tests (11/11), and Full Untruncated 2026 NLM DailyMed SPL Audit
for FDA-Approved Parkinson's Disease Small-Molecule Therapies.

Primary FAERS Data Source:
  Official FDA FAERS Quarterly Data Extracts (https://fis.fda.gov/content/Exports/faers_ascii_*.zip),
  39 consecutive quarters (2017Q1-2026Q3), with case-insensitive ingestion of ALL FDA DELETE
  files across all 39 quarters and globally-latest surviving primaryid deduplication per caseid.

Stratification & Controls:
  - Global FAERS (all deduplicated surviving reports, N ~ 13.78M)
  - PD-Stratified Report-Level (exact MedDRA indication "PARKINSON'S DISEASE")
  - Broad Parkinsonism Sensitivity ("PARKINSON'S DISEASE" or "PARKINSONISM")
  - PD-Stratified Drug-Entry-Level (indi_drug_seq == drug_seq), Suspect (PS/SS) vs All Roles
  - Clean, non-disease-confounded endpoints strictly classified Single_PT_Pure, Narrow_Multi_PT,
    or Broad_Composite (excluding Parkinson's progression PTs such as PARKINSON'S DISEASE,
    TREMOR, BRADYKINESIA, ON AND OFF PHENOMENON).
  - Exports dup_screen_age_sex_start, dup_screen_start_precision (day/month/year), and
    duration_n_dated; exports NA (never 0.00 or Haldane-inflated OR) for undefined zero-comparator
    PRRs and zero-event DDI cells.

Exports:
  - faers_pd_results.csv
  - faers_pd_ddi_results.csv
  - fda_pd_labels_2026.csv
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import statistics
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple
from unittest.mock import patch

import requests
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "faers"
QDE_CACHE = CACHE_DIR / "qde_quarters"
LABEL_CACHE = CACHE_DIR / "dailymed_spl"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
QDE_CACHE.mkdir(parents=True, exist_ok=True)
LABEL_CACHE.mkdir(parents=True, exist_ok=True)

API_EVENT = "https://api.fda.gov/drug/event.json"
QDE_INDEX_URL = "https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html"
START_YEAR = 2017
END_YEAR = 2026
END_QUARTER = 3
EXPECTED_QUARTERS = [
    f"{y}Q{q}"
    for y in range(START_YEAR, END_YEAR + 1)
    for q in range(1, 5)
    if (y, q) <= (END_YEAR, END_QUARTER)
]
assert len(EXPECTED_QUARTERS) == 39, f"Expected 39 quarters, got {len(EXPECTED_QUARTERS)}"

# Clean, non-disease-confounded PD endpoints (strictly excluding PD progression PTs)
AE_ENDPOINTS: List[Tuple[str, str, List[str]]] = [
    ("Single_PT_Pathological_Gambling", "Single_PT_Pure", [
        "PATHOLOGICAL GAMBLING",
    ]),
    ("Impulse_Control_Disorders", "Broad_Composite", [
        "PATHOLOGICAL GAMBLING",
        "GAMBLING DISORDER",
        "HYPERSEXUALITY",
        "COMPULSIVE SHOPPING",
        "BINGE EATING",
        "IMPULSE-CONTROL DISORDER",
        "IMPULSIVE BEHAVIOUR",
        "DOPAMINE DYSREGULATION SYNDROME",
        "PUNDING",
        "OBSESSIVE-COMPULSIVE DISORDER",
    ]),
    ("Serotonin_Syndrome", "Single_PT_Pure", [
        "SEROTONIN SYNDROME",
    ]),
    ("Dyskinesia", "Single_PT_Pure", [
        "DYSKINESIA",
    ]),
    ("Hallucinations_Psychosis", "Broad_Composite", [
        "HALLUCINATION",
        "HALLUCINATION, VISUAL",
        "HALLUCINATION, AUDITORY",
        "HALLUCINATIONS, MIXED",
        "DELUSION",
        "PSYCHOTIC DISORDER",
        "PARANOIA",
    ]),
    ("Orthostatic_Hypotension_Syncope", "Broad_Composite", [
        "ORTHOSTATIC HYPOTENSION",
        "SYNCOPE",
        "PRESYNCOPE",
        "HYPOTENSION",
    ]),
    ("Sleep_Attacks_Somnolence", "Broad_Composite", [
        "SUDDEN ONSET OF SLEEP",
        "SOMNOLENCE",
        "NARCOLEPSY",
        "SEDATION",
        "HYPERSOMNIA",
    ]),
    ("Broad_DILI_Hepatotoxicity", "Broad_Composite", [
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATIC FAILURE",
        "HEPATIC FUNCTION ABNORMAL",
        "HEPATITIS",
        "HEPATITIS ACUTE",
        "HEPATOCELLULAR INJURY",
        "CHOLESTATIC LIVER INJURY",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "TRANSAMINASES INCREASED",
        "LIVER FUNCTION TEST INCREASED",
        "LIVER FUNCTION TEST ABNORMAL",
        "HYPERBILIRUBINAEMIA",
        "JAUNDICE",
    ]),
    ("Diarrhoea_Colitis", "Narrow_Multi_PT", [
        "DIARRHOEA",
        "COLITIS",
        "COLITIS MICROSCOPIC",
        "COLITIS LYMPHOCYTIC",
        "COLITIS COLLAGENOUS",
    ]),
    ("Melanoma_Cutaneous", "Narrow_Multi_PT", [
        "MALIGNANT MELANOMA",
        "MELANOMA",
        "CUTANEOUS MELANOMA",
        "MALIGNANT MELANOMA IN SITU",
    ]),
]

AE_MAP = {eid: (ecls, set(pts)) for eid, ecls, pts in AE_ENDPOINTS}
PT_TO_BITMASK: Dict[str, int] = defaultdict(int)
for _bit_i, (_eid, _ecls, _pts) in enumerate(AE_ENDPOINTS):
    for _pt in _pts:
        PT_TO_BITMASK[_pt] |= (1 << _bit_i)


def _compile_terms(terms: List[str]) -> re.Pattern:
    return re.compile(r"(?<![a-z0-9])(" + "|".join(re.escape(t) for t in terms) + r")(?![a-z0-9])", re.IGNORECASE)


# 10 FDA-approved PD small-molecule therapies across 5 mechanistic classes
DRUG_DEFS: List[Tuple[str, str, List[str]]] = [
    ("rasagiline",     "MAO-B_Inhibitor",   ["rasagiline", "azilect"]),
    ("safinamide",     "MAO-B_Inhibitor",   ["safinamide", "xadago"]),
    ("selegiline",     "MAO-B_Inhibitor",   ["selegiline", "eldepryl", "zelapar", "emsam"]),
    ("opicapone",      "COMT_Inhibitor",    ["opicapone", "ongentys"]),
    ("entacapone",     "COMT_Inhibitor",    ["entacapone", "comtan", "stalevo"]),
    ("tolcapone",      "COMT_Inhibitor",    ["tolcapone", "tasmar"]),
    ("pramipexole",    "Dopamine_Agonist",  ["pramipexole", "mirapex", "sifrol"]),
    ("ropinirole",     "Dopamine_Agonist",  ["ropinirole", "requip"]),
    ("levodopa",       "Levodopa_Backbone", ["levodopa", "sinemet", "rytary", "duopa", "duodopa", "stalevo", "madopar", "prolopa", "inbrija", "vyalev", "crexont"]),
    ("istradefylline", "A2A_Antagonist",    ["istradefylline", "nourianz", "nouriast"]),
]
DRUG_REGEXES: Dict[str, re.Pattern] = {name: _compile_terms(terms) for name, _, terms in DRUG_DEFS}
DRUG_CLASS: Dict[str, str] = {name: cls for name, cls, _ in DRUG_DEFS}
ALL_PD_DRUGS_RE = _compile_terms([t for _, _, ts in DRUG_DEFS for t in ts])

# Concomitant DDI exposure dictionaries
# 1. Serotonergic antidepressants (SSRI / SNRI / TCA — FDA AZILECT/XADAGO Section 5 & Section 7 warnings)
SEROTONERGIC_AD_RE = _compile_terms([
    # SSRIs
    "fluoxetine", "prozac", "sertraline", "zoloft", "citalopram", "celexa",
    "escitalopram", "lexapro", "paroxetine", "paxil", "fluvoxamine", "luvox",
    "vilazodone", "viibryd", "vortioxetine", "trintellix",
    # SNRIs
    "venlafaxine", "effexor", "desvenlafaxine", "pristiq", "duloxetine", "cymbalta",
    "milnacipran", "savella", "levomilnacipran", "fetzima",
    # TCAs
    "amitriptyline", "elavil", "nortriptyline", "pamelor", "clomipramine", "anafranil",
    "imipramine", "tofranil", "desipramine", "norpramin", "doxepin", "silenor",
    # Other serotonergic antidepressants (trazodone, mirtazapine)
    "trazodone", "mirtazapine", "remeron",
])

# 2. Strict FDA Section 7 labeled CYP1A2 inhibitors (excluding non-labeled amiodarone and documented non-systemic routes)
CYP1A2_RE = _compile_terms([
    "ciprofloxacin", "cipro",
    "fluvoxamine", "luvox", "faverin",
    "enoxacin", "penetrex",
    "methoxsalen", "oxsoralen",
    "mexiletine", "mexitil",
    "thiabendazole", "mintezol",
    "vemurafenib", "zelboraf",
    "zileuton", "zyflo",
    "cimetidine", "tagamet",
    "ethinyl estradiol", "ethinylestradiol", "mestranol",
    "norethindrone", "norgestimate", "levonorgestrel", "drospirenone",
    "desogestrel", "ethynodiol", "oral contraceptive",
])
# Separate non-labeled antiarrhythmic regex strictly for documenting the amiodarone confounding/duplicate sensitivity audit
AMIODARONE_SENS_RE = _compile_terms([
    "amiodarone", "cordarone", "pacerone", "nexterone",
])
NON_SYSTEMIC_ROUTE_TOKENS = (
    "OPHTHALMIC", "OCULAR", "CONJUNCTIV", "INTRAVITREAL",
    "TOPICAL", "CUTANEOUS", "DERMAL", "TRANSDERMAL",
    "OTIC", "AURICULAR", "EAR", "NASAL", "INHALATION",
    "INTRAUTERINE", "VAGINAL", "EXTRACORPOREAL",
)
NON_SYSTEMIC_BRAND_RE = _compile_terms([
    "ciloxan", "ciprodex", "cipro hc", "cetraxal", "combipatch",
    "mirena", "kyleena", "skyla", "liletta", "nuvaring", "xulane", "uvadex",
])

PD_INDI_EXACT = "PARKINSON'S DISEASE"
PD_INDI_BROAD_SET = {"PARKINSON'S DISEASE", "PARKINSONISM"}

# ==============================================================================
# PART A: STRICT OPENFDA API CONTRACT & 11-ASSERTION UNIT SELF-TEST
# ==============================================================================
_COUNTS_CACHE: Dict[str, int] = {}


def _is_strict_int(val) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def fetch_json(url: str, retries: int = 5, require_meta: bool = True) -> dict:
    """Strict OpenFDA JSON fetcher with schema validation.
    - Maps ONLY explicit HTTP 404 with JSON error.code == 'NOT_FOUND' and exact
      error.message in {'No matches found', 'No matches found!'} to total == 0.
    - Rejects HTTP 200 payloads missing required non-empty 'meta' dict or 'results' list.
    - Raises RuntimeError on ENDPOINT_NOT_FOUND, unexpected 404 bodies, HTTP 403/429/5xx
      after retries, schema errors, or network failures.
    """
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "PARKINSONS-LRRK2-SNCA-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=45) as r:
                payload = json.loads(r.read().decode("utf-8"))
            if not isinstance(payload, dict):
                raise RuntimeError(f"OpenFDA payload is not a JSON object for {url}")
            if require_meta and (not isinstance(payload.get("meta"), dict) or len(payload["meta"]) == 0):
                raise RuntimeError(f"OpenFDA HTTP 200 payload missing/empty 'meta' dict for {url}")
            if not isinstance(payload.get("results"), list):
                raise RuntimeError(f"OpenFDA HTTP 200 payload missing 'results' list for {url}")
            return payload
        except urllib.error.HTTPError as e:
            if e.code == 404:
                body = ""
                try:
                    body = e.read().decode("utf-8", errors="replace")
                except Exception:
                    pass
                err_code, err_msg = "", ""
                try:
                    eb = json.loads(body)
                    eo = eb.get("error", {}) if isinstance(eb, dict) else {}
                    err_code = str(eo.get("code") or "")
                    err_msg = str(eo.get("message") or "").strip()
                except Exception:
                    pass
                if err_code == "NOT_FOUND" and err_msg in ("No matches found!", "No matches found"):
                    return {"meta": {"results": {"total": 0}}, "results": []}
                raise RuntimeError(f"Unexpected OpenFDA HTTP 404 (code={err_code!r}, msg={err_msg!r}) for {url}")
            if e.code == 429:
                time.sleep(2.0 * (attempt + 1))
                last_err = e
                continue
            last_err = e
            time.sleep(0.8 * (attempt + 1))
        except RuntimeError:
            raise
        except Exception as e:
            last_err = e
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"OpenFDA request failed after {retries} attempts for {url}: {last_err}")


def faers_count(search_q: str, use_cache: bool = True) -> int:
    if use_cache and search_q in _COUNTS_CACHE:
        cached = _COUNTS_CACHE[search_q]
        if not _is_strict_int(cached) or cached < 0:
            raise RuntimeError(f"Corrupt cached count for {search_q}: {cached!r}")
        return int(cached)
    url = f"{API_EVENT}?search={urllib.parse.quote(search_q)}&limit=1"
    d = fetch_json(url, require_meta=True)
    meta_res = d.get("meta", {}).get("results") if isinstance(d, dict) else None
    total = meta_res.get("total") if isinstance(meta_res, dict) else None
    if not _is_strict_int(total) or total < 0:
        raise RuntimeError(f"Invalid OpenFDA count response (missing/non-int meta.results.total) for {url}")
    val = int(total)
    if use_cache:
        _COUNTS_CACHE[search_q] = val
    return val


def paginate_all_cases_lite(drug_name: str, generic_q: str, use_cache: bool = True, limit: int = 100) -> List[dict]:
    total = faers_count(generic_q, use_cache=use_cache)
    lite_recs = []
    seen_ids: Set[str] = set()
    for skip in range(0, total, limit):
        expected_n = min(limit, total - skip)
        url = f"{API_EVENT}?search={urllib.parse.quote(generic_q)}&limit={limit}&skip={skip}"
        d = fetch_json(url, require_meta=True)
        meta_res = d.get("meta", {}).get("results")
        page_total = meta_res.get("total") if isinstance(meta_res, dict) else None
        if not _is_strict_int(page_total) or page_total != total:
            raise RuntimeError(f"Shifting meta.results.total at skip={skip} for {drug_name}: {page_total} != {total}")
        page_results = d["results"]
        if len(page_results) != expected_n:
            raise RuntimeError(f"Short page at skip={skip} for {drug_name}: expected {expected_n}, got {len(page_results)}")
        for rec in page_results:
            sid = rec.get("safetyreportid") if isinstance(rec, dict) else None
            if not sid:
                raise RuntimeError(f"Malformed record missing safetyreportid at skip={skip}")
            if sid in seen_ids:
                raise RuntimeError(f"Duplicate safetyreportid {sid!r} during pagination for {drug_name}")
            seen_ids.add(str(sid))
            lite_recs.append(rec)
    if len(lite_recs) != total:
        raise RuntimeError(f"Accumulated case count mismatch for {drug_name}: {len(lite_recs)} != {total}")
    return lite_recs


def test_fetch_json_error_handling() -> bool:
    """11-assertion unit self-test verifying strict OpenFDA fetch_json / faers_count / paginator contract."""
    def _http_err(code: int, body_dict: dict):
        return urllib.error.HTTPError("https://api.fda.gov/test", code, "ERR", {}, io.BytesIO(json.dumps(body_dict).encode("utf-8")))

    class _FakeResp:
        def __init__(self, body_bytes: bytes):
            self._b = body_bytes
        def read(self):
            return self._b
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    # 1. Exact NOT_FOUND -> total == 0
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "NOT_FOUND", "message": "No matches found!"}})):
        res = fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        assert res["meta"]["results"]["total"] == 0, "1: Expected total == 0"
    # 2. Non-exact NOT_FOUND raises
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "NOT_FOUND", "message": "No matches found for bad syntax"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=bad", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "2: Expected RuntimeError for non-exact NOT_FOUND"
    # 3. ENDPOINT_NOT_FOUND raises
    with patch("urllib.request.urlopen", side_effect=_http_err(404, {"error": {"code": "ENDPOINT_NOT_FOUND", "message": "Invalid endpoint"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/bad.json", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "3: Expected RuntimeError for ENDPOINT_NOT_FOUND"
    # 4. HTTP 500 raises
    with patch("urllib.request.urlopen", side_effect=_http_err(500, {"error": {"code": "SERVER_ERROR", "message": "Internal error"}})):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "4: Expected RuntimeError for HTTP 500"
    # 5. Missing meta raises
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"results": []}')):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1)
        except RuntimeError:
            raised = True
        assert raised, "5: Expected RuntimeError for missing meta"
    # 6. Missing meta.results.total raises
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {}, "results": []}')):
        raised = False
        try:
            faers_count("__selftest_missing_total__", use_cache=False)
        except RuntimeError:
            raised = True
        assert raised, "6: Expected RuntimeError when meta.results.total absent"
    # 7. Boolean meta.results.total raises
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {"results": {"total": true}}, "results": []}')):
        raised = False
        try:
            faers_count("__selftest_bool_total__", use_cache=False)
        except RuntimeError:
            raised = True
        assert raised, "7: Expected RuntimeError for boolean total"
    # 8. Short page raises
    short_p = json.dumps({"meta": {"results": {"total": 150}}, "results": [{"safetyreportid": f"F{i}"} for i in range(50)]}).encode("utf-8")
    cnt_p = json.dumps({"meta": {"results": {"total": 150}}, "results": [{}]}).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(cnt_p), _FakeResp(short_p)]):
        raised = False
        try:
            paginate_all_cases_lite("__short__", 'patient.drug.openfda.generic_name:"x"', use_cache=False, limit=100)
        except RuntimeError:
            raised = True
        assert raised, "8: Expected RuntimeError on short page"
    # 9. Empty meta dict raises directly
    with patch("urllib.request.urlopen", return_value=_FakeResp(b'{"meta": {}, "results": []}')):
        raised = False
        try:
            fetch_json("https://api.fda.gov/drug/event.json?search=test", retries=1, require_meta=True)
        except RuntimeError:
            raised = True
        assert raised, "9: Expected RuntimeError for empty meta dict"
    # 10. Shifting total raises
    cnt2 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{}]}).encode("utf-8")
    shift_p = json.dumps({"meta": {"results": {"total": 3}}, "results": [{"safetyreportid": "A"}, {"safetyreportid": "B"}]}).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(cnt2), _FakeResp(shift_p)]):
        raised = False
        try:
            paginate_all_cases_lite("__shift__", 'patient.drug.openfda.generic_name:"x"', use_cache=False, limit=100)
        except RuntimeError:
            raised = True
        assert raised, "10: Expected RuntimeError on shifting total"
    # 11. Duplicate safetyreportid raises
    p1 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{"safetyreportid": "DUP1"}]}).encode("utf-8")
    p2 = json.dumps({"meta": {"results": {"total": 2}}, "results": [{"safetyreportid": "DUP1"}]}).encode("utf-8")
    with patch("urllib.request.urlopen", side_effect=[_FakeResp(cnt2), _FakeResp(p1), _FakeResp(p2)]):
        raised = False
        try:
            paginate_all_cases_lite("__dup__", 'patient.drug.openfda.generic_name:"x"', use_cache=False, limit=1)
        except RuntimeError:
            raised = True
        assert raised, "11: Expected RuntimeError on duplicate safetyreportid"
    return True


def run_openfda_harmonization_audit() -> dict:
    """Live OpenFDA generic_name vs medicinalproduct PD harmonization drop-off audit."""
    audit_fp = CACHE_DIR / "openfda_pd_harmonization_audit.json"
    if audit_fp.exists():
        return json.loads(audit_fp.read_text(encoding="utf-8"))
    drugs_chk = [
        ("rasagiline",     "rasagiline",     ["RASAGILINE", "AZILECT"]),
        ("safinamide",     "safinamide",     ["SAFINAMIDE", "XADAGO"]),
        ("opicapone",      "opicapone",      ["OPICAPONE", "ONGENTYS"]),
        ("tolcapone",      "tolcapone",      ["TOLCAPONE", "TASMAR"]),
        ("pramipexole",    "pramipexole",    ["PRAMIPEXOLE", "MIRAPEX", "SIFROL"]),
        ("istradefylline", "istradefylline", ["ISTRADEFYLLINE", "NOURIANZ"]),
    ]
    out = {
        "queried_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": API_EVENT,
        "drugs": {},
    }
    for key, gname, mterms in drugs_chk:
        qg = f'patient.drug.openfda.generic_name:"{gname}" AND patient.drug.drugindication:"PARKINSON\'S DISEASE"'
        mp_or = " OR ".join(f'patient.drug.medicinalproduct:"{t}"' for t in mterms)
        qm = f'({mp_or}) AND patient.drug.drugindication:"PARKINSON\'S DISEASE"'
        cg = faers_count(qg, use_cache=False)
        time.sleep(0.35)
        cm = faers_count(qm, use_cache=False)
        time.sleep(0.35)
        drop = round(100.0 * (1.0 - cg / cm), 1) if cm > 0 else 0.0
        out["drugs"][key] = {"generic_total": cg, "medprod_total": cm, "dropoff_pct": drop}
    audit_fp.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


# ==============================================================================
# PART B: OFFICIAL FDA FAERS QDE (2017Q1-2026Q3, 39 QUARTERS) STREAMING PIPELINE
# ==============================================================================
def list_qde_quarter_urls() -> List[Tuple[str, str]]:
    idx_cache = CACHE_DIR / "qde_urls.json"
    if idx_cache.exists():
        pairs = json.loads(idx_cache.read_text(encoding="utf-8"))
    else:
        r = requests.get(QDE_INDEX_URL, timeout=30)
        r.raise_for_status()
        raw_urls = sorted(set(re.findall(r'https://fis\.fda\.gov/content/Exports/faers_ascii_\d{4}[qQ]\d\.zip', r.text)))
        pairs = []
        for u in raw_urls:
            m = re.search(r'(\d{4})[qQ](\d)', u)
            if m:
                pairs.append((f"{m.group(1)}Q{m.group(2)}", u))
        pairs.sort(key=lambda x: x[0])
        idx_cache.write_text(json.dumps(pairs, indent=2), encoding="utf-8")
    url_by_q = {qt: u for qt, u in pairs}
    missing = [qt for qt in EXPECTED_QUARTERS if qt not in url_by_q]
    if missing:
        raise RuntimeError(f"Missing expected FAERS QDE quarters: {missing}")
    return [(qt, url_by_q[qt]) for qt in EXPECTED_QUARTERS]


def _find_zip_member(zf: zipfile.ZipFile, prefix: str) -> Optional[str]:
    pref_l = prefix.lower()
    for name in zf.namelist():
        base = Path(name).name.lower()
        if base.startswith(pref_l) and base.endswith(".txt") and "__macosx" not in name.lower():
            return name
    return None


def _find_all_delete_members(zf: zipfile.ZipFile) -> List[str]:
    return sorted(
        name for name in zf.namelist()
        if "delete" in Path(name).name.lower()
        and Path(name).name.lower().endswith(".txt")
        and "__macosx" not in name.lower()
    )


def _iter_dollar_rows(zf: zipfile.ZipFile, member: str):
    with zf.open(member, "r") as fh:
        text_fh = io.TextIOWrapper(fh, encoding="latin-1", errors="replace")
        hdr = text_fh.readline()
        if not hdr:
            return
        cols = [c.strip().lower() for c in hdr.rstrip("\r\n").split("$")]
        idx = {c: i for i, c in enumerate(cols)}
        yield idx
        for line in text_fh:
            if not line.strip():
                continue
            yield line.rstrip("\r\n").split("$")


def _safe_col(parts: List[str], idx: Dict[str, int], col: str) -> str:
    i = idx.get(col)
    if i is None or i >= len(parts):
        return ""
    return parts[i].strip()


def process_single_quarter(qtag: str, url: str) -> str:
    done_flag = QDE_CACHE / f"{qtag}.pd.done"
    bg_fp = QDE_CACHE / f"{qtag}_bg.tsv.gz"
    cases_fp = QDE_CACHE / f"{qtag}_pd_cases.json.gz"
    del_fp = QDE_CACHE / f"{qtag}_deleted.txt"
    if done_flag.exists() and bg_fp.exists() and cases_fp.exists() and del_fp.exists():
        return f"{qtag}: cached"

    zip_bytes = None
    last_err = None
    for attempt in range(4):
        try:
            r = requests.get(url, timeout=200)
            r.raise_for_status()
            zip_bytes = r.content
            break
        except Exception as e:
            last_err = e
            time.sleep(3.0 * (attempt + 1))
    if zip_bytes is None:
        raise RuntimeError(f"Failed downloading {qtag} ({url}): {last_err}")

    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        # 1. DELETE files (ALL case-insensitive *delete*.txt)
        deleted_ids: Set[str] = set()
        for del_mem in _find_all_delete_members(zf):
            with zf.open(del_mem, "r") as fh:
                for raw in fh:
                    s = raw.decode("latin-1", errors="replace").strip()
                    if s.isdigit():
                        deleted_ids.add(s)

        # 2. DEMO
        demo_mem = _find_zip_member(zf, "demo")
        assert demo_mem is not None, f"Missing DEMO in {qtag}"
        demo_meta: Dict[str, Tuple[str, str, str, str, str, str, str, str]] = {}
        it = _iter_dollar_rows(zf, demo_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            if not pid:
                continue
            demo_meta[pid] = (
                _safe_col(p, idx, "caseid"),
                _safe_col(p, idx, "caseversion"),
                _safe_col(p, idx, "fda_dt"),
                _safe_col(p, idx, "event_dt"),
                _safe_col(p, idx, "occr_country") or _safe_col(p, idx, "reporter_country"),
                _safe_col(p, idx, "sex"),
                _safe_col(p, idx, "age"),
                _safe_col(p, idx, "age_cod"),
            )

        # 3. REAC bitmask across ALL reports
        reac_mem = _find_zip_member(zf, "reac")
        assert reac_mem is not None, f"Missing REAC in {qtag}"
        ae_masks: Dict[str, int] = defaultdict(int)
        it = _iter_dollar_rows(zf, reac_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            pt = _safe_col(p, idx, "pt").upper()
            bm = PT_TO_BITMASK.get(pt)
            if bm:
                ae_masks[pid] |= bm

        # 4. INDI: identify exact PARKINSON'S DISEASE & broader PARKINSONISM reports + drug_seq links
        indi_mem = _find_zip_member(zf, "indi")
        assert indi_mem is not None, f"Missing INDI in {qtag}"
        pd_exact_pids: Set[str] = set()
        pd_broad_pids: Set[str] = set()
        pd_exact_dseqs: Dict[str, Set[str]] = defaultdict(set)
        it = _iter_dollar_rows(zf, indi_mem)
        idx = next(it)
        for p in it:
            indi = _safe_col(p, idx, "indi_pt").upper()
            if indi in PD_INDI_BROAD_SET:
                pid = _safe_col(p, idx, "primaryid")
                dseq = _safe_col(p, idx, "indi_drug_seq")
                if pid:
                    pd_broad_pids.add(pid)
                    if indi == PD_INDI_EXACT:
                        pd_exact_pids.add(pid)
                        if dseq:
                            pd_exact_dseqs[pid].add(dseq)

        # 5. DRUG Pass 1: find all reports mentioning ANY of the 10 PD drugs OR PD/Parkinsonism indication
        drug_mem = _find_zip_member(zf, "drug")
        assert drug_mem is not None, f"Missing DRUG in {qtag}"
        target_pids: Set[str] = set(pd_broad_pids)
        it = _iter_dollar_rows(zf, drug_mem)
        idx = next(it)
        for p in it:
            pai = _safe_col(p, idx, "prod_ai")
            dnm = _safe_col(p, idx, "drugname")
            if ALL_PD_DRUGS_RE.search(f"{pai} {dnm}"):
                pid = _safe_col(p, idx, "primaryid")
                if pid:
                    target_pids.add(pid)

        # 6. Collect drug entries ONLY for target_pids (keeping PD drugs + serotonergic AD + CYP1A2 inhibitors to keep JSON compact!)
        case_drugs: Dict[str, List[dict]] = defaultdict(list)
        it = _iter_dollar_rows(zf, drug_mem)
        idx = next(it)
        for p in it:
            pid = _safe_col(p, idx, "primaryid")
            if pid not in target_pids:
                continue
            pai = _safe_col(p, idx, "prod_ai")
            dnm = _safe_col(p, idx, "drugname")
            blob = f"{pai} {dnm}"
            is_pd_d = bool(ALL_PD_DRUGS_RE.search(blob))
            is_sero = bool(SEROTONERGIC_AD_RE.search(blob))
            is_cyp = bool(CYP1A2_RE.search(blob)) or bool(AMIODARONE_SENS_RE.search(blob))
            if not (is_pd_d or is_sero or is_cyp):
                continue
            dseq = _safe_col(p, idx, "drug_seq")
            case_drugs[pid].append({
                "q": dseq,
                "r": _safe_col(p, idx, "role_cod").upper(),
                "a": pai,
                "n": dnm,
                "rt": _safe_col(p, idx, "route").upper(),
                "pd_i": dseq in pd_exact_dseqs.get(pid, ()),
                "s": "",
                "e": "",
            })

        # 7. THER dates for retained drugs on target_pids (earliest start, latest end, preferring 8-digit)
        ther_mem = _find_zip_member(zf, "ther")
        if ther_mem:
            kept_keys: Set[Tuple[str, str]] = {
                (pid, dr["q"]) for pid, dlist in case_drugs.items() for dr in dlist if dr["q"]
            }
            ther_starts: Dict[Tuple[str, str], List[str]] = defaultdict(list)
            ther_ends: Dict[Tuple[str, str], List[str]] = defaultdict(list)
            it = _iter_dollar_rows(zf, ther_mem)
            idx = next(it)
            for p in it:
                pid = _safe_col(p, idx, "primaryid")
                if pid not in target_pids:
                    continue
                dseq = _safe_col(p, idx, "dsg_drug_seq")
                k = (pid, dseq)
                if k not in kept_keys:
                    continue
                sdt = _safe_col(p, idx, "start_dt")
                edt = _safe_col(p, idx, "end_dt")
                if sdt:
                    ther_starts[k].append(sdt)
                if edt:
                    ther_ends[k].append(edt)
            for pid, dlist in case_drugs.items():
                for dr in dlist:
                    k = (pid, dr["q"])
                    ss = ther_starts.get(k, [])
                    es = ther_ends.get(k, [])
                    if ss:
                        s8 = sorted(x for x in ss if len(x) == 8 and x.isdigit())
                        dr["s"] = s8[0] if s8 else sorted(ss)[0]
                    if es:
                        e8 = sorted(x for x in es if len(x) == 8 and x.isdigit())
                        dr["e"] = e8[-1] if e8 else sorted(es)[-1]

        # 8. OUTC fatal ('DE') for target_pids
        fatal_pids: Set[str] = set()
        outc_mem = _find_zip_member(zf, "outc")
        if outc_mem:
            it = _iter_dollar_rows(zf, outc_mem)
            idx = next(it)
            for p in it:
                pid = _safe_col(p, idx, "primaryid")
                if pid in target_pids and _safe_col(p, idx, "outc_cod").upper() == "DE":
                    fatal_pids.add(pid)

    del_fp.write_text("\n".join(sorted(deleted_ids)), encoding="utf-8")

    with gzip.open(bg_fp, "wt", encoding="utf-8") as f_bg:
        for pid, dm in demo_meta.items():
            cid, cver, fdt = dm[0], dm[1], dm[2]
            bm = ae_masks.get(pid, 0)
            pd_flag = 2 if pid in pd_exact_pids else (1 if pid in pd_broad_pids else 0)
            f_bg.write(f"{cid}\t{pid}\t{cver}\t{fdt}\t{bm}\t{pd_flag}\n")

    pd_cases_out = []
    for pid in target_pids:
        dm = demo_meta.get(pid)
        if not dm:
            continue
        cid, cver, fdt, edt, cc, sex, age, age_cod = dm
        pd_cases_out.append({
            "cid": cid,
            "pid": pid,
            "ver": cver,
            "fdt": fdt,
            "cc": cc,
            "sex": sex,
            "age": age,
            "ac": age_cod,
            "f": pid in fatal_pids,
            "bm": ae_masks.get(pid, 0),
            "pd_ex": pid in pd_exact_pids,
            "pd_br": pid in pd_broad_pids,
            "d": case_drugs.get(pid, []),
        })
    with gzip.open(cases_fp, "wt", encoding="utf-8") as f_c:
        json.dump(pd_cases_out, f_c)

    done_flag.write_text("ok", encoding="utf-8")
    return f"{qtag}: demo={len(demo_meta):,}, target_cases={len(pd_cases_out):,}, deleted={len(deleted_ids):,}"


def _int_or_zero(s: str) -> int:
    s = (s or "").strip()
    return int(s) if s.isdigit() else 0


def parse_fda_date(s: str) -> Optional[datetime]:
    s = (s or "").strip()
    if len(s) == 8 and s.isdigit():
        try:
            return datetime.strptime(s, "%Y%m%d")
        except ValueError:
            return None
    return None


def stats_2x2(a: int, n_drug: int, n_ae: int, n_tot: int):
    b = max(0, n_drug - a)
    c = max(0, n_ae - a)
    d = max(0, n_tot - a - b - c)
    pct = 100.0 * a / n_drug if n_drug else 0.0
    if a == 0:
        return pct, None, None, None, None, None
    if b == 0 or c == 0 or d == 0:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    # Strictly None ('NA') when comparator has 0 events (c == 0)
    prr = (a / n_drug) / (c / (c + d)) if (n_drug and (c + d) and c > 0) else None
    e_val = (n_drug * n_ae) / n_tot if n_tot else 0.0
    ic = math.log2((a + 0.5) / (e_val + 0.5))
    ic025 = ic - 3.3 * (a + 0.5) ** (-0.5) - 2.0 * (a + 0.5) ** (-1.5)
    return pct, ror, lo, hi, prr, ic025


def fisher_or_ci(a: int, b: int, c: int, d: int):
    """Exact two-sided Fisher p-value with log-Wald 95% CI and exact conditional 95% CI."""
    _, p_val = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    n1 = a + b
    n0 = c + d
    r1 = a / n1 if n1 else 0.0
    r0 = c / n0 if n0 else 0.0
    pr = (r1 / r0) if r0 > 0 else None
    if a == 0 or c == 0 or b == 0 or d == 0:
        return r1 * 100.0, r0 * 100.0, None, None, None, None, None, pr, float(p_val)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    or_val = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(or_val) - 1.96 * se)
    hi = math.exp(math.log(or_val) + 1.96 * se)
    # Exact conditional 95% CI via scipy.stats.contingency.odds_ratio (especially informative for sparse cells)
    ex_lo, ex_hi = None, None
    try:
        if (a + b + c + d) <= 20000 and min(a, c) <= 100:
            ci_ex = odds_ratio([[a, b], [c, d]], kind="conditional").confidence_interval(confidence_level=0.95)
            ex_lo = float(ci_ex.low) if math.isfinite(ci_ex.low) else None
            ex_hi = float(ci_ex.high) if math.isfinite(ci_ex.high) else None
    except Exception:
        pass
    return r1 * 100.0, r0 * 100.0, or_val, lo, hi, ex_lo, ex_hi, pr, float(p_val)


def entry_matches(dr: dict, pat: re.Pattern) -> bool:
    return bool(pat.search(dr.get("a", "")) or pat.search(dr.get("n", "")))


def is_systemic_cyp1a2_entry(dr: dict) -> bool:
    blob = f"{dr.get('a', '')} {dr.get('n', '')}"
    if not CYP1A2_RE.search(blob):
        return False
    if NON_SYSTEMIC_BRAND_RE.search(blob):
        return False
    blob_up = blob.upper()
    if any(tok in blob_up for tok in NON_SYSTEMIC_ROUTE_TOKENS):
        return False
    rt = (dr.get("rt") or "").upper()
    if rt and any(tok in rt for tok in NON_SYSTEMIC_ROUTE_TOKENS):
        return False
    return True


def classify_route_bucket(rt: str) -> str:
    r = (rt or "").strip().upper()
    if not r:
        return "blank"
    if "UNKNOWN" in r or r == "UNK":
        return "unknown"
    if "ORAL" in r or r in ("PO", "PER ORAL"):
        return "oral"
    return "other"


def compute_duration_and_dup_screen(recs: List[dict], pat: re.Pattern) -> Tuple[str, str, int, str, str]:
    """Compute therapy duration median (IQR) + dated N, plus exact heuristic duplicate screening
    (matching age+sex+start_dt) and start_dt precision breakdown (day/month/year)."""
    durs: List[int] = []
    prec = Counter()
    sig_counts = Counter()
    for rec in recs:
        dt_r = parse_fda_date(rec.get("fdt", ""))
        starts_raw = []
        starts_dt = []
        ends_dt = []
        for dr in rec.get("d", []):
            if not entry_matches(dr, pat):
                continue
            s_raw = (dr.get("s") or "").strip()
            if s_raw and s_raw.isdigit():
                starts_raw.append(s_raw)
                dt_s = parse_fda_date(s_raw)
                if dt_s is not None:
                    starts_dt.append(dt_s)
            dt_e = parse_fda_date(dr.get("e", ""))
            if dt_e is not None:
                ends_dt.append(dt_e)
        if starts_raw:
            s0 = sorted(starts_raw, key=lambda x: (-len(x), x))[0]
            if len(s0) == 8:
                prec["day"] += 1
            elif len(s0) == 6:
                prec["month"] += 1
            elif len(s0) == 4:
                prec["year"] += 1
            age = (rec.get("age") or "").strip()
            sex = (rec.get("sex") or "").strip().upper()
            if age and sex:
                sig_counts[(age, sex, s0)] += 1
        if starts_dt:
            dt_s0 = min(starts_dt)
            dt_end = max(ends_dt) if ends_dt else dt_r
            if dt_end is not None and dt_end >= dt_s0:
                delta = (dt_end - dt_s0).days
                if 0 <= delta <= 3650 * 2:
                    durs.append(delta)

    dup_extra = sum(c - 1 for c in sig_counts.values() if c > 1)
    dup_pct = (100.0 * dup_extra / len(recs)) if recs else 0.0
    dup_str = f"{dup_extra}/{len(recs)} ({dup_pct:.1f}%)"
    prec_str = f"day={prec['day']};month={prec['month']};year={prec['year']}"
    if durs:
        durs.sort()
        med = statistics.median(durs)
        q25 = durs[int(0.25 * (len(durs) - 1))]
        q75 = durs[int(0.75 * (len(durs) - 1))]
        return f"{med:.1f}", f"{q25:.1f}-{q75:.1f}", len(durs), dup_str, prec_str
    return "NA", "NA", 0, dup_str, prec_str


# ==============================================================================
# PART C: FULL UNTRUNCATED 2026 NLM DAILYMED SPL XML LABEL AUDIT
# ==============================================================================
# Canonical NDA brand SPLs used where active on DailyMed; for discontinued/genericized brands
# (entacapone, pramipexole), active 2026 generic SPLs are labeled honestly by actual SPL labeler!
LABEL_TARGETS = [
    ("AZILECT",                              "rasagiline",         "MAO-B_Inhibitor",   "a40d0e73-3f9f-4b01-979d-402c9cdaeb60", "azilect"),
    ("XADAGO",                               "safinamide",         "MAO-B_Inhibitor",   "c4d65f28-983f-42b4-bb23-023ae0fe81b2", "xadago"),
    ("ONGENTYS",                             "opicapone",          "COMT_Inhibitor",    "a511a531-112e-43f8-a43f-5334b0efe979", "ongentys"),
    ("Entacapone (RemedyRepack)",            "entacapone",         "COMT_Inhibitor",    "8f2cfc2d-0068-4079-8405-1d43751f9d9b", "comtan"),
    ("TASMAR",                               "tolcapone",          "COMT_Inhibitor",    "a0e47a9d-78e7-4523-983a-aa259f221736", "tasmar"),
    ("Pramipexole (A-S Medication Solutions)", "pramipexole",      "Dopamine_Agonist",  "29b639e3-25a5-4c2f-b4ea-a119db79fe0c", "mirapex"),
    ("NOURIANZ",                             "istradefylline",     "A2A_Antagonist",    "a7d008cb-b273-4049-a5d2-9c6902910d58", "nourianz"),
    ("SINEMET",                              "carbidopa-levodopa", "Levodopa_Backbone", "9b17b028-964a-473c-823d-81423535bd66", "sinemet"),
]


def resolve_dailymed_setid(brand: str, generic: str, pinned: Optional[str]) -> Tuple[str, str, str]:
    query_term = brand.split("(")[0].strip()
    if pinned:
        for q_try in (query_term, generic):
            r = requests.get("https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json", params={"drug_name": q_try, "pagesize": 15}, timeout=25)
            if r.status_code == 200:
                for h in r.json().get("data", []):
                    if h.get("setid") == pinned:
                        return pinned, h.get("published_date", ""), h.get("title", "")
        return pinned, "Pinned_DailyMed_SPL", f"{brand} ({generic})"
    r = requests.get("https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json", params={"drug_name": generic, "pagesize": 15}, timeout=25)
    r.raise_for_status()
    hits = r.json().get("data", [])
    clean = [
        h for h in hits
        if "CARBIDOPA" not in h.get("title", "").upper()
        and "LEVODOPA" not in h.get("title", "").upper()
    ]
    pick = clean[0] if clean else hits[0]
    return pick["setid"], pick.get("published_date", ""), pick.get("title", "")


def audit_dailymed_labels() -> List[dict]:
    ns = {"hl7": "urn:hl7-org:v3"}
    rows = []
    for label_name, generic, cls, pinned, cache_prefix in LABEL_TARGETS:
        setid, pub_dt, title = resolve_dailymed_setid(label_name, generic, pinned)
        xml_fp = LABEL_CACHE / f"{cache_prefix}_{setid}.xml"
        if not xml_fp.exists():
            r = requests.get(f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml", timeout=45)
            r.raise_for_status()
            xml_fp.write_bytes(r.content)
        root = ET.fromstring(xml_fp.read_bytes())

        def get_sec_text(loinc_codes: Tuple[str, ...], exclude_title_pat: Optional[str] = None) -> str:
            chunks = []
            for sec in root.findall(".//hl7:section", ns):
                code_el = sec.find("hl7:code", ns)
                if code_el is not None and code_el.attrib.get("code") in loinc_codes:
                    if exclude_title_pat:
                        # Exclude nested subsections (e.g. Section 5.2 Serotonin Syndrome) whose symptom list mentions diarrhea
                        sub_texts = []
                        for child in sec:
                            if child.tag == f"{{{ns['hl7']}}}component":
                                sub_sec = child.find("hl7:section", ns)
                                if sub_sec is not None:
                                    t_el = sub_sec.find("hl7:title", ns)
                                    t_txt = " ".join(" ".join(x.split()) for x in t_el.itertext()) if t_el is not None else ""
                                    if re.search(exclude_title_pat, t_txt, re.I):
                                        continue
                                    sub_texts.append(" ".join(" ".join(t.split()) for t in sub_sec.itertext() if t and t.strip()))
                            else:
                                sub_texts.append(" ".join(" ".join(t.split()) for t in child.itertext() if t and t.strip()))
                        chunks.append(" ".join(sub_texts))
                    else:
                        txt = " ".join(" ".join(t.split()) for t in sec.itertext() if t and t.strip())
                        chunks.append(txt)
            return " ".join(chunks)

        bw = get_sec_text(("34066-1",))                     # Boxed Warning (PLR 21 CFR 201.57(c)(1) or Pre-PLR 21 CFR 201.80(e))
        s5 = get_sec_text(("43685-7", "34071-1", "42232-9")) # PLR Sec 5 (43685-7) or Pre-PLR Warnings/Precautions (34071-1, 42232-9)
        s5_no_sero = get_sec_text(("43685-7", "34071-1", "42232-9"), exclude_title_pat=r"serotonin\s+syndrome")
        s7 = get_sec_text(("34073-7",))                     # 21 CFR 201.57(c)(8) Drug Interactions
        if len(s7) == 0 and len(s5) > 0:
            m_di = re.search(r"Drug Interactions.*?(?=Carcinogenesis|Pregnancy|Nursing|Pediatric|Geriatric|ADVERSE REACTIONS|$)", s5, re.I)
            if m_di:
                s7 = m_di.group(0)
        s12 = get_sec_text(("34090-1",))                    # 21 CFR 201.57(c)(13) Clinical Pharmacology
        full_txt = " ".join(" ".join(t.split()) for t in root.itertext() if t and t.strip())
        is_plr = len(get_sec_text(("43685-7",))) > 0
        fmt_tag = "PLR_21CFR201.57" if is_plr else "PrePLR_21CFR201.80"
        has_bw = len(bw) > 20
        bw_cfr = ("PLR 21 CFR 201.57(c)(1)" if is_plr else "Pre-PLR 21 CFR 201.80(e)") if has_bw else "None"

        def has_kw(txt: str, pat: str) -> str:
            return "Yes" if re.search(pat, txt, re.I) else "No"

        rows.append({
            "label_name": label_name,
            "generic_name": generic,
            "drug_class": cls,
            "dailymed_setid": setid,
            "spl_published_date": pub_dt,
            "spl_title": title[:110],
            "full_xml_chars": len(full_txt),
            "boxed_warning_present": "Yes" if has_bw else "No",
            "boxed_warning_cfr_citation": bw_cfr,
            "boxed_warning_excerpt": bw[:220] if has_bw else "None",
            "sec5_c6_chars": len(s5),
            "sec5_icd_compulsive": has_kw(s5, r"impulse|compulsive|gambling|hypersexuality"),
            "sec5_serotonin_syndrome": has_kw(s5 + " " + s7, r"serotonin syndrome"),
            "sec5_dyskinesia": has_kw(s5, r"dyskinesia"),
            "sec5_hallucinations_psychosis": has_kw(s5, r"hallucination|psychot|psychosis"),
            "sec5_sleep_attacks": has_kw(s5, r"falling asleep|sleep attack|somnolence"),
            "sec5_orthostatic_hypotension": has_kw(s5, r"orthostatic hypotension|hypotension|syncope"),
            "sec5_hepatotoxicity_dili": has_kw(bw + " " + s5, r"hepatotox|liver failure|liver injury|hepatocellular|transaminase"),
            "sec5_diarrhoea_colitis": has_kw(s5_no_sero, r"colitis|diarrhea\s+and\s+colitis|\bdiarrhea\s*:|\bdiarrhea\s+developed"),
            "sec5_melanoma": has_kw(s5, r"melanoma"),
            "sec7_c8_chars": len(s7),
            "sec7_cyp1a2_or_cyp3a4": has_kw(s7, r"CYP1A2|CYP3A4"),
            "sec12_cyp1a2_or_cyp3a4": has_kw(s12, r"CYP1A2|CYP3A4"),
            "sec7_serotonergic_ad_warning": has_kw(s7, r"SSRI|SNRI|tricyclic|antidepressant|serotonin"),
            "sec12_c13_chars": len(s12),
            "cfr_locators_verified": f"{fmt_tag}: LOINC 34066-1 / 43685-7|34071-1|42232-9 / 34073-7 / 34090-1",
        })
        print(
            f"  SPL {label_name:38s} | pub={pub_dt:13s} | xml={len(full_txt):7,d} | "
            f"BW={bw_cfr:23s} | S5_Diar={rows[-1]['sec5_diarrhoea_colitis']} | "
            f"S7_CYP={rows[-1]['sec7_cyp1a2_or_cyp3a4']} | S12_CYP={rows[-1]['sec12_cyp1a2_or_cyp3a4']} | "
            f"Sero={rows[-1]['sec5_serotonin_syndrome']} | DILI={rows[-1]['sec5_hepatotoxicity_dili']}"
        )
    return rows


def main():
    print("=== Module 3: 39-Quarter Official FDA FAERS QDE (2017Q1-2026Q3), PD-Stratified Disproportionality, Fisher DDIs & 2026 DailyMed Labels ===")

    # 1. Strict 11/11 OpenFDA unit test
    assert test_fetch_json_error_handling() is True
    print("[1/5] Strict OpenFDA API contract unit self-test: PASSED (11/11 assertions).")

    # 2. Live OpenFDA generic_name vs medicinalproduct harmonization audit
    print("[2/5] Running live OpenFDA generic_name vs medicinalproduct harmonization audit...")
    harm = run_openfda_harmonization_audit()
    for dk, dv in harm["drugs"].items():
        print(f"  OpenFDA {dk:15s} (PD): generic_name={dv['generic_total']:,} vs medicinalproduct={dv['medprod_total']:,} (drop-off={dv['dropoff_pct']}%)")

    # 3. Stream & cache all 39 official FDA FAERS QDE quarters (2017Q1-2026Q3)
    print("[3/5] Streaming/verifying all 39 official FDA FAERS QDE quarters (2017Q1-2026Q3)...")
    q_urls = list_qde_quarter_urls()
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(process_single_quarter, qt, u): qt for qt, u in q_urls}
        done_n = 0
        for f in as_completed(futs):
            msg = f.result()
            done_n += 1
            if done_n % 8 == 0 or done_n == len(q_urls):
                print(f"  Progress [{done_n}/{len(q_urls)}]: {msg}")

    # 4. Global FDA-standard deduplication across all 39 quarters
    print("[4/5] Performing global FDA DELETE removal & latest-primaryid caseid deduplication across 39 quarters...")
    all_deleted: Set[str] = set()
    for qt, _ in q_urls:
        del_fp = QDE_CACHE / f"{qt}_deleted.txt"
        for line in del_fp.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s:
                all_deleted.add(s)

    # First pass across all 39 *_bg.tsv.gz: determine surviving latest primaryid per caseid
    # Keep (sort_key, pid, bm, pd_flag)
    best_global: Dict[str, Tuple[Tuple[int, int, int], str, int, int]] = {}
    raw_demo_rows = 0
    deleted_matched_caseids: Set[str] = set()
    for qt, _ in q_urls:
        bg_fp = QDE_CACHE / f"{qt}_bg.tsv.gz"
        with gzip.open(bg_fp, "rt", encoding="utf-8") as fh:
            for line in fh:
                raw_demo_rows += 1
                cid, pid, cver, fdt, bm_s, pd_s = line.rstrip("\n").split("\t")
                if cid in all_deleted:
                    deleted_matched_caseids.add(cid)
                    continue
                key = (_int_or_zero(cver), _int_or_zero(fdt), _int_or_zero(pid))
                prev = best_global.get(cid)
                if prev is None or key > prev[0]:
                    best_global[cid] = (key, pid, int(bm_s), int(pd_s))

    surviving_pids: Set[str] = {v[1] for v in best_global.values()}
    n_global_tot = len(best_global)
    n_pd_exact_tot = 0
    n_pd_broad_tot = 0
    ae_global_counts = [0] * len(AE_ENDPOINTS)
    ae_pd_exact_counts = [0] * len(AE_ENDPOINTS)
    ae_pd_broad_counts = [0] * len(AE_ENDPOINTS)

    for _, _, bm, pd_flag in best_global.values():
        if pd_flag == 2:
            n_pd_exact_tot += 1
        if pd_flag >= 1:
            n_pd_broad_tot += 1
        if bm:
            for i in range(len(AE_ENDPOINTS)):
                if bm & (1 << i):
                    ae_global_counts[i] += 1
                    if pd_flag == 2:
                        ae_pd_exact_counts[i] += 1
                    if pd_flag >= 1:
                        ae_pd_broad_counts[i] += 1
    del best_global

    # Load surviving target cases (PD/Parkinsonism or any of 10 PD drugs)
    raw_target_loaded = 0
    superseded_target_dropped = 0
    surviving_target_by_pid: Dict[str, dict] = {}
    for qt, _ in q_urls:
        cases_fp = QDE_CACHE / f"{qt}_pd_cases.json.gz"
        with gzip.open(cases_fp, "rt", encoding="utf-8") as fh:
            chunk = json.load(fh)
        for rec in chunk:
            raw_target_loaded += 1
            pid = rec["pid"]
            if pid in surviving_pids:
                surviving_target_by_pid[pid] = rec
            else:
                superseded_target_dropped += 1

    target_recs = list(surviving_target_by_pid.values())
    pd_exact_recs = [r for r in target_recs if r["pd_ex"]]
    pd_broad_recs = [r for r in target_recs if r["pd_br"]]

    print(
        f"  39-Qtr Deduplication Audit:\n"
        f"    Raw DEMO rows: {raw_demo_rows:,}\n"
        f"    Distinct DELETE caseids listed across 39 quarters: {len(all_deleted):,}\n"
        f"    DELETE caseids actually removed from 2017Q1-2026Q3 DEMO: {len(deleted_matched_caseids):,}\n"
        f"    Surviving deduplicated Global FAERS reports: {n_global_tot:,}\n"
        f"    Surviving PD-Stratified Report-Level (exact PARKINSON'S DISEASE): {n_pd_exact_tot:,}\n"
        f"    Surviving Broad Parkinsonism Sensitivity (PD or PARKINSONISM): {n_pd_broad_tot:,}\n"
        f"    Target PD/drug cases loaded={raw_target_loaded:,}, superseded/deleted dropped={superseded_target_dropped:,}, surviving={len(target_recs):,}"
    )

    # Save exact dedup audit metadata to cache
    dedup_meta = {
        "quarters": f"{EXPECTED_QUARTERS[0]}-{EXPECTED_QUARTERS[-1]} ({len(EXPECTED_QUARTERS)})",
        "raw_demo_rows": raw_demo_rows,
        "distinct_delete_caseids_listed": len(all_deleted),
        "delete_caseids_removed_from_window": len(deleted_matched_caseids),
        "surviving_global_reports": n_global_tot,
        "surviving_pd_exact_reports": n_pd_exact_tot,
        "surviving_pd_broad_reports": n_pd_broad_tot,
        "target_cases_loaded": raw_target_loaded,
        "target_cases_superseded_or_deleted_dropped": superseded_target_dropped,
        "target_cases_surviving": len(target_recs),
        "openfda_harmonization": harm["drugs"],
    }
    (CACHE_DIR / "dedup_audit_summary.json").write_text(json.dumps(dedup_meta, indent=2), encoding="utf-8")

    # Pre-index per-drug exposure lists across all strata
    faers_rows: List[dict] = []
    strata_specs = [
        ("Global_Suspect",           target_recs,   n_global_tot,   ae_global_counts,   "suspect", "none"),
        ("PD_Exact_Report_Suspect",  pd_exact_recs, n_pd_exact_tot, ae_pd_exact_counts, "suspect", "report"),
        ("PD_Exact_Report_AllRoles", pd_exact_recs, n_pd_exact_tot, ae_pd_exact_counts, "all",     "report"),
        ("PD_Exact_DrugEntry_Suspect", pd_exact_recs, n_pd_exact_tot, ae_pd_exact_counts, "suspect", "drug_entry"),
        ("PD_Broad_Parkinsonism_Sens", pd_broad_recs, n_pd_broad_tot, ae_pd_broad_counts, "suspect", "report"),
    ]

    for drug_name, d_cls, _ in DRUG_DEFS:
        pat = DRUG_REGEXES[drug_name]
        for stratum_name, pool, n_bg_tot, ae_bg_counts, role_mode, indi_mode in strata_specs:
            matched: List[dict] = []
            for rec in pool:
                hit = False
                for dr in rec.get("d", []):
                    if not entry_matches(dr, pat):
                        continue
                    if role_mode == "suspect" and dr.get("r") not in ("PS", "SS"):
                        continue
                    if indi_mode == "drug_entry" and not dr.get("pd_i"):
                        continue
                    hit = True
                    break
                if hit:
                    matched.append(rec)

            n_drug = len(matched)
            med_d, iqr_d, n_dated, dup_str, prec_str = compute_duration_and_dup_screen(matched, pat)
            n_fatal_drug = sum(1 for r in matched if r["f"])

            for bit_i, (eid, ecls, _) in enumerate(AE_ENDPOINTS):
                mask_bit = 1 << bit_i
                a_cnt = sum(1 for r in matched if r["bm"] & mask_bit)
                n_ae_tot = ae_bg_counts[bit_i]
                pct, ror, lo, hi, prr, ic025 = stats_2x2(a_cnt, n_drug, n_ae_tot, n_bg_tot)
                faers_rows.append({
                    "drug": drug_name,
                    "drug_class": d_cls,
                    "stratum": stratum_name,
                    "endpoint": eid,
                    "endpoint_class": ecls,
                    "n_stratum_total": n_bg_tot,
                    "n_drug_reports": n_drug,
                    "n_drug_fatal": n_fatal_drug,
                    "n_ae_drug": a_cnt,
                    "n_ae_stratum": n_ae_tot,
                    "pct_ae_in_drug": f"{pct:.2f}",
                    "ror": f"{ror:.2f}" if ror is not None else "NA",
                    "ror_ci95_lo": f"{lo:.2f}" if lo is not None else "NA",
                    "ror_ci95_hi": f"{hi:.2f}" if hi is not None else "NA",
                    "prr": f"{prr:.2f}" if prr is not None else "NA",
                    "ic025": f"{ic025:+.2f}" if ic025 is not None else "NA",
                    "signal_ic025_gt0_n3": "Yes" if (a_cnt >= 3 and ic025 is not None and ic025 > 0.0) else "No",
                    "median_duration_days": med_d,
                    "iqr_duration_days": iqr_d,
                    "duration_n_dated": n_dated,
                    "dup_screen_age_sex_start": dup_str,
                    "dup_screen_start_precision": prec_str,
                })

    # 5. Exact Two-Sided Fisher DDI Contrasts (inside strictly deduplicated PD-Stratified Report-Level cohort, All Roles PS/SS/C/I!)
    ddi_rows: List[dict] = []
    ddi_raw_pvals: List[float] = []

    def has_any_drug(rec: dict, pat: re.Pattern) -> bool:
        return any(entry_matches(dr, pat) for dr in rec.get("d", []))

    def has_maob(rec: dict) -> bool:
        return any(has_any_drug(rec, DRUG_REGEXES[d]) for d in ("rasagiline", "safinamide", "selegiline"))

    def has_da(rec: dict) -> bool:
        return has_any_drug(rec, DRUG_REGEXES["pramipexole"]) or has_any_drug(rec, DRUG_REGEXES["ropinirole"])

    def has_sero_ad(rec: dict) -> bool:
        return has_any_drug(rec, SEROTONERGIC_AD_RE)

    def has_sys_cyp1a2(rec: dict) -> bool:
        return any(is_systemic_cyp1a2_entry(dr) for dr in rec.get("d", []))

    def route_breakdown_str(recs: List[dict], fn_entry_match) -> str:
        c = Counter()
        for r in recs:
            matched_routes = [classify_route_bucket(dr.get("rt", "")) for dr in r.get("d", []) if fn_entry_match(dr)]
            if "oral" in matched_routes:
                c["oral"] += 1
            elif "other" in matched_routes:
                c["other"] += 1
            elif "unknown" in matched_routes:
                c["unknown"] += 1
            else:
                c["blank"] += 1
        return f"oral={c['oral']};other={c['other']};unknown={c['unknown']};blank={c['blank']}"

    ep_bit_by_name = {eid: (1 << i) for i, (eid, _, _) in enumerate(AE_ENDPOINTS)}

    def _collapse_event_demo_clusters(recs: List[dict], ep_name: str) -> Tuple[int, str]:
        """Cross-manufacturer (country, age, sex, endpoint) duplicate-cluster sensitivity check.
        Collapses reports sharing identical non-empty (country, age, sex) within the same endpoint event."""
        cl_counts = Counter()
        for r in recs:
            has_ev = bool(r["f"]) if ep_name == "Fatal_Outcome" else bool(r["bm"] & ep_bit_by_name[ep_name])
            if not has_ev:
                continue
            cc = (r.get("cc") or "").strip().upper()
            age = (r.get("age") or "").strip()
            sex = (r.get("sex") or "").strip().upper()
            key = (cc, age, sex) if (cc and age and sex) else ("UNQ", r["pid"])
            cl_counts[key] += 1
        n_unique_clusters = len(cl_counts)
        repeats = {k: v for k, v in cl_counts.items() if v > 1}
        n_rep_events = sum(repeats.values())
        if repeats:
            top_k, top_v = max(repeats.items(), key=lambda x: x[1])
            note = f"{len(repeats)}_repeat_clusters({n_rep_events}_events;top={top_k[0]}/{top_k[1]}/{top_k[2]}x{top_v})"
        else:
            note = "0_repeat_clusters"
        return n_unique_clusters, note

    def add_ddi_family(
        family_id: str,
        contrast_label: str,
        exposed_recs: List[dict],
        comparator_recs: List[dict],
        endpoints: List[str],
        route_note: str,
    ):
        for ep in endpoints:
            if ep == "Fatal_Outcome":
                a = sum(1 for r in exposed_recs if r["f"])
                c = sum(1 for r in comparator_recs if r["f"])
            else:
                bit = ep_bit_by_name[ep]
                a = sum(1 for r in exposed_recs if r["bm"] & bit)
                c = sum(1 for r in comparator_recs if r["bm"] & bit)
            b = len(exposed_recs) - a
            d = len(comparator_recs) - c
            pct1, pct0, or_v, lo, hi, ex_lo, ex_hi, pr_v, p_v = fisher_or_ci(a, b, c, d)

            # Programmatic cross-manufacturer (country, age, sex, endpoint) duplicate-cluster sensitivity:
            # keep original non-event counts (b, d) rather than transferring collapsed event reports into non-events!
            a_cl, exp_cl_note = _collapse_event_demo_clusters(exposed_recs, ep)
            c_cl, _ = _collapse_event_demo_clusters(comparator_recs, ep)
            _, p_cl = fisher_exact([[a_cl, b], [c_cl, d]], alternative="two-sided")

            ddi_raw_pvals.append(p_v)
            ddi_rows.append({
                "ddi_family": family_id,
                "contrast": contrast_label,
                "endpoint": ep,
                "n_exposed": len(exposed_recs),
                "n_exposed_ae": a,
                "pct_exposed_ae": f"{pct1:.2f}",
                "n_comparator": len(comparator_recs),
                "n_comparator_ae": c,
                "pct_comparator_ae": f"{pct0:.2f}",
                "fisher_OR": f"{or_v:.2f}" if or_v is not None else "NA",
                "fisher_OR_ci95_lo": f"{lo:.2f}" if lo is not None else "NA",
                "fisher_OR_ci95_hi": f"{hi:.2f}" if hi is not None else "NA",
                "exact_cond_OR_ci95": f"{ex_lo:.2f}-{ex_hi:.2f}" if (ex_lo is not None and ex_hi is not None) else "NA",
                "proportion_ratio_PR": f"{pr_v:.2f}" if pr_v is not None else "NA",
                "fisher_p_two_sided": f"{p_v:.4e}",
                "bh_fdr_q": "",
                "dup_cluster_exposed_events": a_cl,
                "dup_cluster_comparator_events": c_cl,
                "dup_cluster_fisher_p": f"{float(p_cl):.4e}",
                "dup_cluster_exposed_note": exp_cl_note,
                "exposure_route_note": route_note,
            })

    # Family 1: MAO-B Inhibitor + Serotonergic Antidepressant (pooled + rasagiline + safinamide + selegiline)
    maob_pd = [r for r in pd_exact_recs if has_maob(r)]
    maob_sero = [r for r in maob_pd if has_sero_ad(r)]
    maob_nosero = [r for r in maob_pd if not has_sero_ad(r)]
    rb_sero = "Serotonergic_AD_routes:" + route_breakdown_str(maob_sero, lambda dr: entry_matches(dr, SEROTONERGIC_AD_RE))
    add_ddi_family(
        "MAOB_plus_Serotonergic_AD",
        "MAOB_Class + Serotonergic_AD vs MAOB_Class_Alone (PD)",
        maob_sero, maob_nosero,
        ["Serotonin_Syndrome", "Hallucinations_Psychosis", "Fatal_Outcome"],
        rb_sero,
    )
    for m_drug in ("rasagiline", "safinamide", "selegiline"):
        m_all = [r for r in pd_exact_recs if has_any_drug(r, DRUG_REGEXES[m_drug])]
        m_exp = [r for r in m_all if has_sero_ad(r)]
        m_cmp = [r for r in m_all if not has_sero_ad(r)]
        rb_m = f"{m_drug}_SeroAD_routes:" + route_breakdown_str(m_exp, lambda dr: entry_matches(dr, SEROTONERGIC_AD_RE))
        add_ddi_family(
            "MAOB_plus_Serotonergic_AD",
            f"{m_drug.capitalize()} + Serotonergic_AD vs {m_drug.capitalize()}_NoSeroAD (PD)",
            m_exp, m_cmp,
            ["Serotonin_Syndrome", "Hallucinations_Psychosis", "Fatal_Outcome"],
            rb_m,
        )

    # Family 2: Rasagiline + Strict FDA-Labeled Systemic CYP1A2 Inhibitor (amiodarone excluded; non-systemic routes excluded)
    rasa_pd = [r for r in pd_exact_recs if has_any_drug(r, DRUG_REGEXES["rasagiline"])]
    rasa_cyp = [r for r in rasa_pd if has_sys_cyp1a2(r)]
    rasa_nocyp = [r for r in rasa_pd if not has_sys_cyp1a2(r)]
    rasa_nonsys_excl = sum(
        1 for r in rasa_nocyp if any(entry_matches(dr, CYP1A2_RE) and not is_systemic_cyp1a2_entry(dr) for dr in r.get("d", []))
    )
    # Audit the non-labeled amiodarone artifact transparently for documentation
    rasa_amio_sens = [r for r in rasa_pd if has_any_drug(r, AMIODARONE_SENS_RE)]
    bit_oh = ep_bit_by_name["Orthostatic_Hypotension_Syncope"]
    amio_oh_recs = [r for r in rasa_amio_sens if r["bm"] & bit_oh]
    amio_ro80 = sum(1 for r in amio_oh_recs if (r.get("cc") or "").upper() == "RO" and (r.get("age") or "") == "80")
    print(
        f"  [CYP1A2 Audit] Strict FDA-labeled CYP1A2i (amiodarone removed): n={len(rasa_cyp)} exposed; "
        f"separate non-labeled amiodarone sensitivity: {len(amio_oh_recs)}/{len(rasa_amio_sens)} OH/Syncope events "
        f"(including {amio_ro80} demographically matching Romanian age-80 reports)."
    )
    rb_cyp = (
        "Labeled_Systemic_CYP1A2_routes:" + route_breakdown_str(rasa_cyp, is_systemic_cyp1a2_entry)
        + f";non_systemic_excluded={rasa_nonsys_excl};amiodarone_excluded_nonlabeled={len(rasa_amio_sens)}"
    )
    add_ddi_family(
        "Rasagiline_plus_Labeled_CYP1A2_Inhibitor",
        "Rasagiline + Labeled_Systemic_CYP1A2i vs Rasagiline_NoCYP1A2i (PD)",
        rasa_cyp, rasa_nocyp,
        ["Dyskinesia", "Hallucinations_Psychosis", "Orthostatic_Hypotension_Syncope", "Fatal_Outcome"],
        rb_cyp,
    )

    # Family 3: Levodopa + Dopamine Agonist (pramipexole/ropinirole) vs Levodopa without DA (rotigotine/apomorphine/bromocriptine in comparator)
    ld_pd = [r for r in pd_exact_recs if has_any_drug(r, DRUG_REGEXES["levodopa"])]
    ld_da = [r for r in ld_pd if has_da(r)]
    ld_noda = [r for r in ld_pd if not has_da(r)]
    rb_da = "DA_routes:" + route_breakdown_str(
        ld_da, lambda dr: entry_matches(dr, DRUG_REGEXES["pramipexole"]) or entry_matches(dr, DRUG_REGEXES["ropinirole"])
    )
    add_ddi_family(
        "Levodopa_plus_Dopamine_Agonist",
        "Levodopa + DA(Pramipexole/Ropinirole) vs Levodopa_NoDA (PD)",
        ld_da, ld_noda,
        ["Impulse_Control_Disorders", "Single_PT_Pathological_Gambling", "Hallucinations_Psychosis", "Sleep_Attacks_Somnolence", "Orthostatic_Hypotension_Syncope"],
        rb_da,
    )

    # Family 4: Direct head-to-head COMT contrast: Levodopa + Opicapone vs Levodopa + Entacapone (excluding dual-exposed!)
    ld_opi_only = [r for r in ld_pd if has_any_drug(r, DRUG_REGEXES["opicapone"]) and not has_any_drug(r, DRUG_REGEXES["entacapone"])]
    ld_ent_only = [r for r in ld_pd if has_any_drug(r, DRUG_REGEXES["entacapone"]) and not has_any_drug(r, DRUG_REGEXES["opicapone"])]
    n_dual_comt = sum(1 for r in ld_pd if has_any_drug(r, DRUG_REGEXES["opicapone"]) and has_any_drug(r, DRUG_REGEXES["entacapone"]))
    rb_comt = (
        "Opicapone_routes:" + route_breakdown_str(ld_opi_only, lambda dr: entry_matches(dr, DRUG_REGEXES["opicapone"]))
        + f";dual_opi_ent_excluded={n_dual_comt}"
    )
    add_ddi_family(
        "COMT_HeadToHead_Opicapone_vs_Entacapone",
        "Levodopa + Opicapone vs Levodopa + Entacapone (PD, excl dual)",
        ld_opi_only, ld_ent_only,
        ["Dyskinesia", "Broad_DILI_Hepatotoxicity", "Diarrhoea_Colitis", "Hallucinations_Psychosis", "Orthostatic_Hypotension_Syncope"],
        rb_comt,
    )

    # Apply global BH-FDR on FULL-PRECISION floating-point exact Fisher p-values (NEVER rounded strings!)
    _, q_ddi, _, _ = multipletests(ddi_raw_pvals, method="fdr_bh")
    for r, qv in zip(ddi_rows, q_ddi):
        r["bh_fdr_q"] = f"{float(qv):.4e}"

    # 6. Full untruncated 2026 NLM DailyMed SPL XML Label Audit
    print("\n[5/5] Auditing 8 full untruncated 2026 NLM DailyMed FDA SPL XML labels...")
    label_rows = audit_dailymed_labels()

    # Export tracked CSVs
    def write_csv(path: Path, rows: List[dict]):
        assert rows, f"No rows for {path}"
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {path.name} ({len(rows)} rows)")

    write_csv(BASE_DIR / "faers_pd_results.csv", faers_rows)
    write_csv(BASE_DIR / "faers_pd_ddi_results.csv", ddi_rows)
    write_csv(BASE_DIR / "fda_pd_labels_2026.csv", label_rows)

    print("\n=== HEADLINE PD-STRATIFIED SUSPECT SIGNALS (IC025 > 0, n >= 3) ===")
    for r in faers_rows:
        if r["stratum"] == "PD_Exact_Report_Suspect" and r["signal_ic025_gt0_n3"] == "Yes":
            print(
                f"  {r['drug']:15s} | {r['endpoint']:31s} | a={int(r['n_ae_drug']):5d}/{int(r['n_drug_reports']):5d} ({r['pct_ae_in_drug']:5s}%) "
                f"| ROR={r['ror']:>6s} ({r['ror_ci95_lo']}-{r['ror_ci95_hi']}) | PRR={r['prr']:>5s} | IC025={r['ic025']}"
            )

    print("\n=== HEADLINE EXACT FISHER DDI CONTRASTS ===")
    for r in ddi_rows:
        print(
            f"  {r['contrast']:56s} | {r['endpoint']:28s} | "
            f"{r['n_exposed_ae']}/{r['n_exposed']} ({r['pct_exposed_ae']}%) vs {r['n_comparator_ae']}/{r['n_comparator']} ({r['pct_comparator_ae']}%) | "
            f"OR={r['fisher_OR']} ({r['fisher_OR_ci95_lo']}-{r['fisher_OR_ci95_hi']}) | PR={r['proportion_ratio_PR']} | q={r['bh_fdr_q']}"
        )
    print("\n=== Module 3 Complete ===")


if __name__ == "__main__":
    main()

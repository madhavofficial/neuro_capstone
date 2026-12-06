from __future__ import annotations

import logging
import requests
import json

import os
import argparse
import sys
import re
import threading
import time

logger = logging.getLogger(__name__)

# ==========================================
# ️ CONFIGURATION
# ==========================================
PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(PROJECT_ROOT, "data", "context")
os.makedirs(DATA_DIR, exist_ok=True)
    
# APIs
ENSEMBL_URL = "https://rest.ensembl.org/phenotype/gene/human/"
ENSEMBL_VARIATION_URL = "https://rest.ensembl.org/variation/human/"
ENSEMBL_LOOKUP_SYMBOL_URL = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/"
OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/"
VEP_URL = "https://rest.ensembl.org/vep/human/hgvs/"
LITVAR_URL = "https://www.ncbi.nlm.nih.gov/research/litvar2-api/variant/autocomplete/"
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
CLINVAR_ESEARCH = NCBI_EUTILS_BASE + "esearch.fcgi"
CLINVAR_ESUMMARY = NCBI_EUTILS_BASE + "esummary.fcgi"
LOVD_SHARED_API = "https://databases.lovd.nl/shared/api/rest.php/variants"
LOVD_TIMEOUT = 15
LOVD_DOWN_COOLDOWN_SECONDS = 300.0
_LOVD_LOCK = threading.Lock()
_lovd_host_down_until: float = 0.0
CLINGEN_ALLELE_REGISTRY = "https://reg.genome.network/allele"  # Proper endpoint from docs
NCBI_VARIATION_API = "https://api.ncbi.nlm.nih.gov/variation/v0/"  # Variation Services API v0.1.10

# The Target: Remote AlphaMissense File (Hg38)
HEADERS = {
    "User-Agent": "NeuroCapstone/1.0",
    "Content-Type": "application/json",
    "Accept": "application/json"
}

# 3-Letter Amino Acid Map
AA_MAP = {'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys','Q':'Gln','E':'Glu','G':'Gly',
          'H':'His','I':'Ile','L':'Leu','K':'Lys','M':'Met','F':'Phe','P':'Pro','S':'Ser',
          'T':'Thr','W':'Trp','Y':'Tyr','V':'Val'}
AA_MAP_REV = {v.upper(): k for k, v in AA_MAP.items()}

def normalize_variant(variant_code):
    """
    Parses variant code (e.g. A53T, p.A53T, Ala53Thr, p.Ala53Thr, p.(Ala53Thr))
    and returns (old_aa_1letter, pos, new_aa_1letter).
    Returns None if invalid.
    """
    if not variant_code:
        return None
    
    variant_code = variant_code.strip()
    if variant_code.lower().startswith("p."):
        variant_code = variant_code[2:].strip()
    if variant_code.startswith("(") and variant_code.endswith(")"):
        variant_code = variant_code[1:-1].strip()
    
    # Try 1-letter code: A53T
    match_1 = re.match(r"^([A-Z])(\d+)([A-Z])$", variant_code.upper())
    if match_1:
        return match_1.groups()
    
    # Try 3-letter code: Ala53Thr
    # Use case-insensitive matching parts
    match_3 = re.match(r"^([A-Za-z]{3})(\d+)([A-Za-z]{3})$", variant_code)
    if match_3:
        o, p, n = match_3.groups()
        o_upper = o.upper()
        n_upper = n.upper()
        if o_upper in AA_MAP_REV and n_upper in AA_MAP_REV:
            return (AA_MAP_REV[o_upper], p, AA_MAP_REV[n_upper])
            
    return None

# ==========================================
# 1️⃣ IDENTITY LAYER: UniProt
# ==========================================
def get_protein_metadata(query):
    print(f">> [UniProt] Verifying Identity for: '{query}'...")
    search_query = f"(gene:{query} OR protein_name:{query}) AND organism_id:9606 AND reviewed:true"
    params = {"query": search_query, "format": "json", "size": 1}
    
    try:
        response = requests.get(UNIPROT_URL, params=params, headers=HEADERS, timeout=10)
        data = response.json()
        
        if not data.get("results"):
            print("[ERROR] [UniProt] No reviewed human protein found.")
            return None, None, None, None

        result = data["results"][0]
        uniprot_id = result["primaryAccession"]
        try: gene_name = result["genes"][0]["geneName"]["value"]
        except: gene_name = query
        sequence = result["sequence"]["value"]

        # Extract RefSeq IDs
        refseq_ids = []
        for xref in result.get("uniProtKBCrossReferences", []):
            if xref["database"] == "RefSeq":
                rs_id = xref["id"]
                if rs_id.startswith("NP_"):
                    refseq_ids.append(rs_id)
        
        print(f"[OK] [UniProt] Confirmed: {gene_name} (ID: {uniprot_id})")
        return uniprot_id, sequence, gene_name, refseq_ids
    except Exception as e:
        print(f"[ERROR] [UniProt] Error: {e}")
        return None, None, None, None

# ==========================================
# 2️⃣ SNIPER LAYER: AlphaMissense (Raw Access)
# ==========================================
# ==========================================
# 2️⃣ SNIPER LAYER: AlphaMissense (API Sniper)
# ==========================================
def _fetch_uniprot_entry(uniprot_id: str) -> dict | None:
    """Best-effort fetch of full UniProtKB JSON entry for a primary accession."""
    if not uniprot_id:
        return None
    try:
        resp = requests.get(f"{UNIPROT_ENTRY_URL}{uniprot_id}.json", headers=HEADERS, timeout=10)
        if resp.status_code != 200:
            return None
        data = resp.json()
        return data if isinstance(data, dict) else None
    except Exception:
        return None


def _extract_feature_bounds(feat: dict) -> tuple[int | None, int | None]:
    """Return (start, end) integer residue positions from a UniProt feature dict."""
    loc = feat.get("location") or {}
    if not isinstance(loc, dict):
        return None, None
    raw_start = loc.get("start")
    raw_end = loc.get("end")
    start = raw_start.get("value") if isinstance(raw_start, dict) else raw_start
    end = raw_end.get("value") if isinstance(raw_end, dict) else raw_end
    start_int = int(start) if isinstance(start, (int, float)) and not isinstance(start, bool) else None
    end_int = int(end) if isinstance(end, (int, float)) and not isinstance(end, bool) else None
    return start_int, end_int


def extract_uniprot_mature_chain_offsets(uniprot_data: dict | None) -> list[dict]:
    """Extract cleaved mature-chain residue numbering offsets from UniProt features.

    Checks Initiator methionine (INIT_MET), Signal / Signal peptide (SIGNAL),
    Propeptide (PROPEP), and mature Chain start > 1 (CHAIN).
    Returns a deduplicated list of ``{"offset": int, "source": str}`` where
    ``mature_pos = canonical_pos + offset`` (offsets are negative, e.g. -1 for
    SOD1 cleaved initiator Met, -20 for TTR 20-aa signal peptide).
    """
    if not isinstance(uniprot_data, dict):
        return []
    features = uniprot_data.get("features") or []
    if not isinstance(features, list):
        return []

    offsets: list[dict] = []
    seen: set[int] = set()

    def _add(offset_val: int, source: str) -> None:
        if offset_val < 0 and offset_val not in seen:
            seen.add(offset_val)
            offsets.append({"offset": offset_val, "source": source})

    signal_end = 0
    for feat in features:
        if not isinstance(feat, dict):
            continue
        ftype = str(feat.get("type") or "").strip().lower()
        start, end = _extract_feature_bounds(feat)
        if start is None or end is None or end < start:
            continue

        if ftype in {"initiator methionine", "init_met"}:
            desc = str(feat.get("description") or "").lower()
            if not desc or "removed" in desc or "cleaved" in desc:
                _add(-(end - start + 1), "INIT_MET")
        elif ftype in {"signal", "signal peptide"}:
            if start == 1:
                signal_end = max(signal_end, end)
            _add(-(end - start + 1), "SIGNAL")
        elif ftype in {"propeptide", "propep"}:
            # Cumulative cleavage if propeptide starts at 1 or immediately follows signal
            if start == 1 or (signal_end > 0 and start <= signal_end + 1):
                _add(-end, "PROPEP")
            else:
                _add(-(end - start + 1), "PROPEP")
        elif ftype == "chain" and start > 1:
            _add(-(start - 1), "CHAIN")

    return offsets


def _get_uniprot_signal_peptide_length(uniprot_id: str, uniprot_data: dict | None = None) -> int:
    """Best-effort signal peptide length from UniProt features.

    Returns 0 if unknown/unavailable.
    """
    data = uniprot_data if isinstance(uniprot_data, dict) else _fetch_uniprot_entry(uniprot_id)
    if not isinstance(data, dict):
        return 0
    for feat in data.get("features", []) or []:
        if not isinstance(feat, dict):
            continue
        ftype = str(feat.get("type") or "").strip().lower()
        if ftype not in {"signal", "signal peptide"}:
            continue
        start, end = _extract_feature_bounds(feat)
        if start is not None and end is not None and end >= start:
            return int(end - start + 1)
    return 0


def _get_ensembl_protein_ids_from_gene(gene: str) -> list[str]:
    """Best-effort list of ENSP* IDs for a gene symbol."""
    if not gene:
        return []
    try:
        resp = requests.get(
            f"{ENSEMBL_LOOKUP_SYMBOL_URL}{gene}",
            params={"expand": 1},
            headers=HEADERS,
            timeout=10,
        )
        if resp.status_code != 200:
            return []
        data = resp.json()
        transcripts = sorted(
            data.get("Transcript", []) or [],
            key=lambda tr: 0 if (isinstance(tr, dict) and tr.get("is_canonical")) else 1,
        )
        protein_ids: list[str] = []
        for tr in transcripts:
            if not isinstance(tr, dict):
                continue
            translation = tr.get("Translation")
            if isinstance(translation, dict):
                tid = translation.get("id")
                if isinstance(tid, str) and tid.startswith("ENSP"):
                    protein_ids.append(tid)
        # De-duplicate but keep order
        seen: set[str] = set()
        out: list[str] = []
        for pid in protein_ids:
            if pid in seen:
                continue
            seen.add(pid)
            out.append(pid)
        return out
    except Exception:
        return []


def _query_vep_hgvs(hgvs: str):
    url = f"{VEP_URL}{hgvs}"
    params = {"hgvs": 1, "canonical": 1, "mane": 1, "appris": 1, "tsl": 1}
    resp = requests.get(url, params=params, headers=HEADERS, timeout=10)
    if resp.status_code != 200:
        return None
    data = resp.json()
    if not data:
        return None
    if isinstance(data, list) and data:
        return data[0]
    if isinstance(data, dict):
        return data
    return None


def extract_vep_isoform_aliases(
    vep_record: dict | None,
    gene: str,
    old_aa: str,
    pos: int,
    new_aa: str,
    *,
    max_aliases: int = 5,
) -> list[str]:
    """Extract major isoform 1-letter protein aliases from Ensembl VEP transcript consequences.

    Prioritizes MANE Select / MANE Plus Clinical, Ensembl canonical, and TSL1/APPRIS
    protein-coding transcripts so clinically used isoform coordinates (e.g. MAPT S669L ->
    S744L, S352L) are captured without flooding downstream queries.
    """
    if not isinstance(vep_record, dict):
        return []
    consequences = vep_record.get("transcript_consequences") or []
    if not isinstance(consequences, list):
        return []

    gene_upper = str(gene or "").strip().upper()
    canonical_code = f"{old_aa}{pos}{new_aa}".upper()
    scored: list[tuple[tuple[int, int, int, int], str]] = []

    for idx, tc in enumerate(consequences):
        if not isinstance(tc, dict):
            continue
        tc_gene = str(tc.get("gene_symbol") or "").strip().upper()
        if gene_upper and tc_gene and tc_gene != gene_upper:
            continue
        biotype = str(tc.get("biotype") or "").strip().lower()
        if biotype and biotype != "protein_coding":
            continue
        hgvsp = str(tc.get("hgvsp") or "")
        if not hgvsp:
            continue
        m = re.search(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})\b", hgvsp)
        if not m:
            continue
        wt3, iso_pos_str, mut3 = m.groups()
        wt1 = AA_MAP_REV.get(wt3.upper())
        mut1 = AA_MAP_REV.get(mut3.upper())
        if wt1 != old_aa.upper() or mut1 != new_aa.upper():
            continue
        iso_code = f"{wt1}{int(iso_pos_str)}{mut1}"
        if iso_code == canonical_code:
            continue

        is_mane = 0 if (tc.get("mane_select") or tc.get("mane_plus_clinical")) else 1
        is_canonical = 0 if tc.get("canonical") == 1 else 1
        tsl_raw = tc.get("tsl")
        tsl_rank = 0 if tsl_raw == 1 else 1
        appris = str(tc.get("appris") or "").upper()
        if appris.startswith("P"):
            appris_rank = 0
        elif appris.startswith("A"):
            appris_rank = 1
        else:
            appris_rank = 2

        scored.append(((is_mane, is_canonical, tsl_rank, appris_rank, idx), iso_code))

    scored.sort(key=lambda pair: pair[0])
    aliases: list[str] = []
    seen: set[str] = set()
    for _, code in scored:
        if code not in seen:
            seen.add(code)
            aliases.append(code)
            if len(aliases) >= max_aliases:
                break
    return aliases


def extract_clingen_isoform_aliases(
    clingenreg_data: dict | None,
    old_aa: str,
    pos: int,
    new_aa: str,
    *,
    max_aliases: int = 5,
) -> list[str]:
    """Extract protein isoform aliases from ClinGen Allele Registry transcriptAlleles."""
    if not isinstance(clingenreg_data, dict):
        return []
    raw = clingenreg_data.get("raw_data")
    if not isinstance(raw, dict):
        return []
    transcript_alleles = raw.get("transcriptAlleles") or []
    if not isinstance(transcript_alleles, list):
        return []

    canonical_code = f"{old_aa}{pos}{new_aa}".upper()
    aliases: list[str] = []
    seen: set[str] = set()
    for ta in transcript_alleles:
        if not isinstance(ta, dict):
            continue
        pe = ta.get("proteinEffect") or {}
        if not isinstance(pe, dict):
            continue
        hgvs_p = str(pe.get("hgvs") or "")
        m = re.search(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})\b", hgvs_p)
        if not m:
            continue
        wt3, iso_pos_str, mut3 = m.groups()
        wt1 = AA_MAP_REV.get(wt3.upper())
        mut1 = AA_MAP_REV.get(mut3.upper())
        if wt1 != old_aa.upper() or mut1 != new_aa.upper():
            continue
        code = f"{wt1}{int(iso_pos_str)}{mut1}"
        if code != canonical_code and code not in seen:
            seen.add(code)
            aliases.append(code)
            if len(aliases) >= max_aliases:
                break
    return aliases


def build_variant_protein_aliases(
    variant_code: str,
    *,
    uniprot_data: dict | None = None,
    genomic_mapping: dict | None = None,
    clingenreg_data: dict | None = None,
) -> dict:
    """Build mature-chain and isoform protein variant aliases for literature & RAG retrieval.

    Examples:
      - SOD1 V8E (cleaved initiator Met, offset -1) -> mature_chain_aliases=['V7E']
      - TTR V50M (20-aa signal peptide, offset -20) -> mature_chain_aliases=['V30M']
      - MAPT S669L (VEP/ClinGen isoforms) -> isoform_aliases=['S744L', 'S352L', ...]
    """
    parsed = normalize_variant(variant_code)
    if not parsed:
        return {
            "canonical": variant_code or "",
            "mature_chain_aliases": [],
            "isoform_aliases": [],
            "all_aliases": [variant_code] if variant_code else [],
            "all_aliases_3letter": [],
            "mature_chain_offsets": [],
        }

    old_aa, pos_str, new_aa = parsed
    pos_int = int(pos_str)
    canonical_1 = f"{old_aa}{pos_int}{new_aa}"

    # 1. Mature-chain aliases from UniProt cleaved peptides (INIT_MET, SIGNAL, PROPEP, CHAIN)
    mature_offsets = extract_uniprot_mature_chain_offsets(uniprot_data)
    mature_aliases: list[str] = []
    for entry in mature_offsets:
        shifted_pos = pos_int + int(entry["offset"])
        if shifted_pos >= 1 and shifted_pos != pos_int:
            alias = f"{old_aa}{shifted_pos}{new_aa}"
            if alias not in mature_aliases:
                mature_aliases.append(alias)

    # 2. Isoform aliases from VEP genomic_mapping + ClinGen Allele Registry
    isoform_aliases: list[str] = []
    if isinstance(genomic_mapping, dict):
        for alias in genomic_mapping.get("isoform_aliases") or []:
            if isinstance(alias, str) and alias and alias != canonical_1 and alias not in isoform_aliases:
                isoform_aliases.append(alias)
    for alias in extract_clingen_isoform_aliases(clingenreg_data, old_aa, pos_int, new_aa):
        if alias != canonical_1 and alias not in isoform_aliases:
            isoform_aliases.append(alias)

    # Combine 1-letter aliases (canonical first, then mature-chain, then isoforms)
    all_aliases = list(dict.fromkeys([canonical_1] + mature_aliases + isoform_aliases))

    # Build 3-letter & HGVS forms for every alias
    all_aliases_3letter: list[str] = []
    for code in all_aliases:
        p_code = normalize_variant(code)
        if not p_code:
            continue
        w1, p_s, m1 = p_code
        w3 = AA_MAP.get(w1, "")
        m3 = AA_MAP.get(m1, "")
        if w3 and m3:
            all_aliases_3letter.append(f"{w3}{p_s}{m3}")
            all_aliases_3letter.append(f"p.{w3}{p_s}{m3}")
    all_aliases_3letter = list(dict.fromkeys(all_aliases_3letter))

    return {
        "canonical": canonical_1,
        "mature_chain_aliases": mature_aliases,
        "isoform_aliases": isoform_aliases,
        "all_aliases": all_aliases,
        "all_aliases_3letter": all_aliases_3letter,
        "mature_chain_offsets": mature_offsets,
    }


def get_genomic_coordinates(
    gene,
    old_aa,
    pos,
    new_aa,
    *,
    uniprot_id: str | None = None,
    uniprot_data: dict | None = None,
):
    """
    Helper: Converts a protein-level mutation into hg38 genomic coordinates.

    Returns a dict with at least: {chrom, pos}. When Ensembl VEP provides alleles,
    also includes {ref, alt} for more precise downstream queries, plus any
    ``isoform_aliases`` extracted from VEP transcript consequences.
    """
    print(f"   >>  [Mapping] Converting {gene} {old_aa}{pos}{new_aa} to Genome Coordinates...")

    aa_old = AA_MAP.get(old_aa, "")
    aa_new = AA_MAP.get(new_aa, "")
    if not aa_old or not aa_new:
        return None

    try:
        pos_int = int(pos)
    except Exception:
        return None

    # Try with gene symbol and (best-effort) Ensembl protein IDs.
    identifiers: list[str] = [gene]
    ensp_ids = _get_ensembl_protein_ids_from_gene(gene)
    identifiers.extend(ensp_ids[:3])

    offsets: list[int] = [0, 1, -1]
    signal_len = _get_uniprot_signal_peptide_length(uniprot_id, uniprot_data=uniprot_data) if uniprot_id else 0
    if signal_len and signal_len not in offsets:
        offsets.append(signal_len)

    # Try exact position (off == 0) across all identifiers (gene + canonical ENSPs)
    # before trying non-zero numbering offsets (+1/-1/signal peptide).
    for off in offsets:
        for ident in identifiers:
            p = pos_int + off
            if p <= 0:
                continue
            hgvs = f"{ident}:p.{aa_old}{p}{aa_new}"
            try:
                res = _query_vep_hgvs(hgvs)
            except Exception:
                res = None
            if not isinstance(res, dict):
                continue

            chrom = res.get("seq_region_name")
            start = res.get("start")
            allele_string = res.get("allele_string")
            if chrom is None or start is None:
                continue

            mapping = {"chrom": str(chrom), "pos": int(start), "hgvs": hgvs}
            if isinstance(allele_string, str) and "/" in allele_string:
                ref, alt = allele_string.split("/", 1)
                if ref and alt and len(ref) == 1 and len(alt) == 1:
                    # Ensembl VEP returns allele_string on the transcript strand when
                    # strand == -1; complement to forward GRCh38 reference strand so
                    # MyVariant, dbSNP, and Ensembl overlap allele lookups match.
                    if res.get("strand") == -1:
                        comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
                        ref = comp.get(ref.upper(), ref.upper())
                        alt = comp.get(alt.upper(), alt.upper())
                    mapping["ref"] = ref
                    mapping["alt"] = alt

            isoform_aliases = extract_vep_isoform_aliases(res, gene, old_aa, pos_int, new_aa)
            if isoform_aliases:
                mapping["isoform_aliases"] = isoform_aliases

            if "ref" in mapping and "alt" in mapping:
                print(
                    f"      >> Mapped via {ident} (offset {off:+d}) → chr{mapping['chrom']}:{mapping['pos']} {mapping['ref']}>{mapping['alt']}"
                )
            else:
                print(f"      >> Mapped via {ident} (offset {off:+d}) → chr{mapping['chrom']}:{mapping['pos']}")
            return mapping

    return None

def get_alphamissense_sniper(
    gene,
    variant_code,
    *,
    genomic_mapping: dict | None = None,
    uniprot_id: str | None = None,
):
    """
    THE API SNIPER (MyVariant.info) - ROBUST VERSION
    Handles hg38 and nested list responses from the API.
    """
    if not variant_code: return None

    # 1. Parse Variant
    parsed = normalize_variant(variant_code)
    if not parsed: return None
    old_aa, pos, new_aa = parsed

    # 2. Get Coordinates (hg38)
    mapping = genomic_mapping or get_genomic_coordinates(gene, old_aa, pos, new_aa, uniprot_id=uniprot_id)
    if not mapping:
        print("      [WARN] Could not resolve genomic coordinates. Skipping Sniper.")
        return None

    chrom, loc = mapping["chrom"], mapping["pos"]

    print(f"   >> [Sniper] Querying MyVariant Cloud at chr{chrom}:{loc} (hg38)...")
    
    # 3. Query MyVariant exact variant endpoint (/v1/variant/{hgvs_id})
    # Require allele-specific HGVS ID so we never attribute a different SNV/indel
    # at the same genomic position to the queried amino-acid substitution.
    if not (mapping.get("ref") and mapping.get("alt")):
        print("      [WARN] Genomic mapping lacks ref/alt alleles; skipping allele-specific AlphaMissense lookup.")
        return None
    hgvs_id = f"chr{chrom}:g.{loc}{mapping['ref']}>{mapping['alt']}"
    url = f"https://myvariant.info/v1/variant/{hgvs_id}"
    
    try:
        hit = None
        params = {
            "fields": "alphamissense,dbnsfp.alphamissense",
            "assembly": "hg38",
        }
        resp = requests.get(url, params=params, headers=HEADERS, timeout=10)
        if resp.status_code == 200:
            data = resp.json()
            if isinstance(data, list) and data:
                hit = data[0]
            elif isinstance(data, dict) and not data.get("notfound"):
                hit = data

        if hit:
            
            # 4. Extract Data Block
            am_data = None
            if "alphamissense" in hit:
                am_data = hit["alphamissense"]
            elif "dbnsfp" in hit and "alphamissense" in hit["dbnsfp"]:
                am_data = hit["dbnsfp"]["alphamissense"]

            if am_data:
                # API Quirk: am_data might be a list of dicts
                if isinstance(am_data, list):
                    am_data = am_data[0] # Take the first record
                
                # API Quirk: The score itself might be a list [0.98, 0.99]
                raw_score = am_data.get("score", am_data.get("pathogenicity", 0))
                
                final_score = 0.0
                if isinstance(raw_score, list):
                    final_score = float(max(raw_score)) # Take the highest risk score
                else:
                    final_score = float(raw_score)
                
                # Cheng et al., Science 2023 published AlphaMissense cutoffs
                if final_score > 0.564:
                    verdict = "Pathogenic"
                elif final_score < 0.34:
                    verdict = "Benign"
                else:
                    verdict = "Ambiguous"
                
                print(f"      [OK] HIT: AlphaMissense Score {final_score} ({verdict})")
                return {"score": final_score, "verdict": verdict}
            else:
                print("      [INFO]  Variant found, but AlphaMissense score not in DB.")
        else:
            print("      [ERROR] No variant record found (Double-check coordinate mapping / MyVariant coverage).")

    except Exception as e:
        print(f"      [ERROR] Sniper Error: {e}")
        return None
        
    return None


def get_clinvar_myvariant(
    gene: str,
    variant_code: str,
    *,
    genomic_mapping: dict | None = None,
    uniprot_id: str | None = None,
):
    """Fetch ClinVar annotations for a protein variant via Ensembl VEP -> MyVariant.

    Returns a small normalized dict (or None if unavailable).
    """
    if not variant_code:
        return None

    parsed = normalize_variant(variant_code)
    if not parsed:
        return None
    old_aa, pos, new_aa = parsed

    mapping = genomic_mapping or get_genomic_coordinates(gene, old_aa, pos, new_aa, uniprot_id=uniprot_id)
    if not mapping:
        return None

    chrom, loc = mapping["chrom"], mapping["pos"]
    if not (mapping.get("ref") and mapping.get("alt")):
        print("      [INFO]  Genomic mapping lacks ref/alt alleles; skipping allele-specific ClinVar MyVariant lookup.")
        return None
    hgvs_id = f"chr{chrom}:g.{loc}{mapping['ref']}>{mapping['alt']}"

    print(f"   >> [ClinVar] Querying MyVariant (hg38)...")

    url = f"https://myvariant.info/v1/variant/{hgvs_id}"
    try:
        hit = None
        params = {
            "fields": "clinvar,dbnsfp.clinvar",
            "assembly": "hg38",
        }
        resp = requests.get(url, params=params, headers=HEADERS, timeout=10)
        if resp.status_code == 200:
            data = resp.json()
            if isinstance(data, list) and data:
                hit = data[0]
            elif isinstance(data, dict) and not data.get("notfound"):
                hit = data

        if not hit:
            print("      [INFO]  No ClinVar record found.")
            return None
        clinvar = hit.get("clinvar")
        if not clinvar and "dbnsfp" in hit:
            clinvar = hit["dbnsfp"].get("clinvar")
        if not clinvar:
            print("      [INFO]  Variant found, but ClinVar data not present.")
            return None

        # Normalize common fields while keeping raw for debugging.
        rcv = clinvar.get("rcv") if isinstance(clinvar, dict) else None
        if isinstance(rcv, list) and rcv:
            rcv0 = rcv[0]
        elif isinstance(rcv, dict):
            rcv0 = rcv
        else:
            rcv0 = None

        sig = None
        conditions: list[str] = []
        accession = None
        review_status = None

        if isinstance(rcv0, dict):
            accession = rcv0.get("accession")
            sig = rcv0.get("clinical_significance")
            if isinstance(sig, dict):
                review_status = sig.get("review_status")
                sig = sig.get("description")
            conditions_raw = rcv0.get("conditions")
            if isinstance(conditions_raw, dict) and "name" in conditions_raw:
                conditions.append(str(conditions_raw["name"]))
            elif isinstance(conditions_raw, list):
                for item in conditions_raw:
                    if isinstance(item, dict) and item.get("name"):
                        conditions.append(str(item["name"]))

        normalized = {
            "accession": accession,
            "clinical_significance": sig,
            "review_status": review_status,
            "conditions": conditions[:10],
            "mapping": mapping,
            "source": "MyVariant_ClinVar_Exact",
            "variant_match": True,
            "scope": "exact_variant",
            "raw": clinvar,
        }
        if sig:
            print(f"      [OK] ClinVar: {sig}{' (' + accession + ')' if accession else ''}")
        return normalized
    except Exception as e:
        print(f"      [ERROR] ClinVar query error: {e}")
        return None


def get_clinvar_direct(gene: str, variant_code: str, *, uniprot_id: str | None = None):
    """Direct ClinVar search via NCBI E-utilities for better pathogenic variant coverage.
    
    Returns normalized ClinVar data or None if not found.
    """
    if not variant_code:
        return None
    
    parsed = normalize_variant(variant_code)
    if not parsed:
        return None
    old_aa, pos, new_aa = parsed
    
    print(f"   >> [ClinVar-Direct] Querying NCBI ClinVar API...")
    
    # Search the exact protein change first.  Only an exact match may be
    # reported as variant-level ClinVar evidence.  The pathogenic gene query
    # below is retained as a coverage fallback, but is explicitly marked as
    # gene-level so downstream confidence logic cannot mistake it for an
    # assertion about the requested variant.
    search_terms = [
        (f"{gene}[gene] AND ({variant_code} OR p.{AA_MAP.get(old_aa, old_aa)}{pos}"
         f"{AA_MAP.get(new_aa, new_aa)})", True),
        (f"{gene}[gene] AND pathogenic", False),
    ]
    
    try:
        for search_term, exact_query in search_terms:
            # Step 1: Search for variant IDs
            search_params = {
                "db": "clinvar",
                "term": search_term,
                "retmode": "json",
                "retmax": "10",
                "tool": "NeuroCapstone",
                "email": "research@example.com"
            }
            
            search_resp = requests.get(CLINVAR_ESEARCH, params=search_params, timeout=10)
            if search_resp.status_code != 200:
                continue
                
            search_data = search_resp.json()
            id_list = search_data.get("esearchresult", {}).get("idlist", [])
            
            if not id_list:
                continue
                
            if exact_query and id_list:
                summary_params = {
                    "db": "clinvar",
                    "id": ",".join(id_list),
                    "retmode": "json",
                    "tool": "NeuroCapstone",
                    "email": "research@example.com",
                }
                summary_resp = requests.get(CLINVAR_ESUMMARY, params=summary_params, timeout=10)
                summary_resp.raise_for_status()
                summaries = summary_resp.json().get("result", {})

                expected_three = f"{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}".lower()
                expected_one = f"{old_aa}{pos}{new_aa}".lower()
                pattern_three = re.compile(rf"(?<![a-z0-9]){re.escape(expected_three)}(?![a-z0-9])")
                pattern_one = re.compile(rf"(?<![a-z0-9]){re.escape(expected_one)}(?![a-z0-9])")
                for record_id in summaries.get("uids", []):
                    record = summaries.get(str(record_id), {})
                    record_text = json.dumps(record).lower()
                    if not (pattern_three.search(record_text) or pattern_one.search(record_text)):
                        continue

                    classification = record.get("germline_classification", {}) or {}
                    traits = classification.get("trait_set", []) or []
                    conditions = [t.get("trait_name") for t in traits if t.get("trait_name")]
                    print(
                        f"      [OK] ClinVar exact variant match: "
                        f"{classification.get('description', 'classification unavailable')}"
                    )
                    return {
                        "accession": record.get("accession_version") or record.get("accession"),
                        "variation_id": str(record_id),
                        "clinical_significance": classification.get(
                            "description", "Classification unavailable"
                        ),
                        "review_status": classification.get("review_status", ""),
                        "conditions": conditions[:20],
                        "search_term_used": search_term,
                        "source": "NCBI_ClinVar_Exact",
                        "variant_match": True,
                        "scope": "exact_variant",
                    }

            # Gene-level fallback: this establishes database coverage only.
            if not exact_query and id_list:
                normalized = {
                    "accession": f"ClinVar_Gene_Coverage",
                    "clinical_significance": "Gene has pathogenic variants in ClinVar",
                    "review_status": "Direct_ClinVar_Search",
                    "conditions": ["Pathogenic Variants Found"],
                    "search_term_used": search_term,
                    "source": "NCBI_Direct_Simplified",
                    "variant_count": len(id_list),
                    "variant_match": False,
                    "scope": "gene_level",
                }
                print(f"      [OK] ClinVar-Direct: Found {len(id_list)} pathogenic {gene} variants in database")
                return normalized
        
        print(f"      [INFO]  No ClinVar pathogenic variants found for {gene}.")
        return None
        
    except Exception as e:
        print(f"      [ERROR] ClinVar-Direct query error: {e}")
        return None


def get_clinvar_same_position_variants(
    gene: str,
    pos: int,
    wt_aa: str,
    exclude_alt_aa: str,
    *,
    retmax: int = 50,
) -> list[dict]:
    """Single-call NCBI ClinVar lookup for other missense substitutions at `pos` in `gene`.

    Intended to be invoked from orchestration ONLY after a variant is confirmed
    to be a true blank variant. Searches the residue position without an alt
    amino acid (no wildcard) and returns only other missense substitutions at
    `pos`, strictly excluding `exclude_alt_aa`. Returns `[]` on any error.
    """
    if not gene or not wt_aa or not isinstance(pos, int) or pos <= 0:
        return []

    wt1 = str(wt_aa).strip().upper()
    excl1 = str(exclude_alt_aa or "").strip().upper()
    wt3 = AA_MAP.get(wt1)
    if not wt3:
        return []

    search_term = f"{gene}[gene] AND ({wt3}{pos} OR {wt1}{pos})"
    try:
        search_params = {
            "db": "clinvar",
            "term": search_term,
            "retmode": "json",
            "retmax": str(max(int(retmax), 25)),
            "tool": "NeuroCapstone",
            "email": "research@example.com",
        }
        search_resp = requests.get(CLINVAR_ESEARCH, params=search_params, timeout=10)
        if search_resp.status_code != 200:
            return []
        id_list = search_resp.json().get("esearchresult", {}).get("idlist", [])
        if not id_list:
            return []

        summary_params = {
            "db": "clinvar",
            "id": ",".join(str(x) for x in id_list),
            "retmode": "json",
            "tool": "NeuroCapstone",
            "email": "research@example.com",
        }
        summary_resp = requests.get(CLINVAR_ESUMMARY, params=summary_params, timeout=10)
        if summary_resp.status_code != 200:
            return []
        summaries = summary_resp.json().get("result", {})

        pat_three = re.compile(
            rf"(?<![A-Za-z0-9])(?:p\.)?{re.escape(wt3)}{pos}([A-Za-z]{{3}})(?![A-Za-z0-9])",
            re.IGNORECASE,
        )
        pat_one = re.compile(
            rf"(?<![A-Za-z0-9])(?:p\.)?{re.escape(wt1)}{pos}([A-Z])(?![A-Za-z0-9])"
        )

        found: dict[str, dict] = {}
        for record_id in summaries.get("uids", []):
            record = summaries.get(str(record_id), {})
            if not isinstance(record, dict):
                continue

            # Prefer explicit title / protein_change fields before scanning full record
            candidates_text = " ".join(
                str(record.get(k) or "") for k in ("title", "protein_change")
            )
            if not candidates_text.strip():
                candidates_text = json.dumps(record)

            alt1_found: str | None = None
            for m3 in pat_three.finditer(candidates_text):
                cand3 = m3.group(1).upper()
                if cand3 in AA_MAP_REV and AA_MAP_REV[cand3] != wt1:
                    alt1_found = AA_MAP_REV[cand3]
                    break
            if alt1_found is None:
                for m1 in pat_one.finditer(candidates_text):
                    cand1 = m1.group(1).upper()
                    if cand1 in AA_MAP and cand1 != wt1:
                        alt1_found = cand1
                        break

            if not alt1_found or alt1_found == excl1:
                continue

            vcode = f"{wt1}{pos}{alt1_found}"
            classification = record.get("germline_classification", {}) or {}
            sig = str(classification.get("description") or "").strip() or "not_found"
            acc = record.get("accession_version") or record.get("accession")

            if vcode not in found:
                found[vcode] = {
                    "variant": vcode,
                    "clinical_significance": sig,
                    "accession": acc,
                    "variation_id": str(record_id),
                    "source": "NCBI_ClinVar_SamePosition",
                }

        return list(found.values())
    except Exception as exc:
        logger.warning("ClinVar same-position lookup failed for %s %s%s: %s", gene, wt1, pos, exc)
        return []


def _reset_lovd_host_state() -> None:
    """Reset cached LOVD host reachability state (primarily for tests)."""
    global _lovd_host_down_until
    with _LOVD_LOCK:
        _lovd_host_down_until = 0.0


def get_lovd_variants(gene: str, variant_code: str):
    """Search LOVD (Leiden Open Variation Database) for variant information.
    
    LOVD uses a gene-centered database structure. We query the shared LOVD
    installation which aggregates data from multiple gene-specific databases.
    
    Returns normalized variant data or None if not found.
    """
    global _lovd_host_down_until

    if not variant_code:
        return None
    
    parsed = normalize_variant(variant_code)
    if not parsed:
        return None
    old_aa, pos, new_aa = parsed
    
    print(f"   >> [LOVD] Querying Leiden Open Variation Database...")
    
    # LOVD shared database uses gene-specific URLs and API
    # First, try the shared database gene query
    lovd_base = "https://databases.lovd.nl/shared"
    
    # LOVD uses protein notation variants in their search
    # Format: gene name + protein change in HGVS-like notation
    search_terms = [
        f"p.{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}",
        f"p.({AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)})",
        f"{old_aa}{pos}{new_aa}",
    ]

    with _LOVD_LOCK:
        host_known_down = time.monotonic() < _lovd_host_down_until
    any_host_response = False
    timeout_or_connection_failures = 0

    for term in search_terms:
        # Try the gene-specific API if available
        gene_api_url = f"{lovd_base}/api/rest.php/variants/{gene}"
        search_params = {
            "search_VariantOnTranscript/Protein": term,
            "format": "application/json",
            "page_size": "10",
        }

        try:
            resp = requests.get(
                gene_api_url,
                params=search_params,
                headers=HEADERS,
                timeout=LOVD_TIMEOUT,
            )
        except (requests.exceptions.Timeout, requests.exceptions.ConnectionError) as e:
            logger.warning("LOVD query failed for %s %s (%s): %s", gene, variant_code, term, e)
            print(f"      [WARN] LOVD query failed for '{term}': {e}")
            timeout_or_connection_failures += 1
            if host_known_down:
                with _LOVD_LOCK:
                    _lovd_host_down_until = time.monotonic() + LOVD_DOWN_COOLDOWN_SECONDS
                print(
                    f"      [WARN] LOVD host is still unreachable; skipping remaining search terms for {gene} {variant_code}"
                )
                return None
            continue
        except requests.exceptions.RequestException as e:
            logger.warning("LOVD request error for %s %s (%s): %s", gene, variant_code, term, e)
            print(f"      [WARN] LOVD query error for '{term}': {e}")
            continue

        # Host responded — clear any cached down state.
        any_host_response = True
        host_known_down = False
        with _LOVD_LOCK:
            _lovd_host_down_until = 0.0

        if resp.status_code == 200:
            try:
                data = resp.json()
                raw_variants = (
                    data
                    if isinstance(data, list)
                    else (data.get("data") if isinstance(data, dict) and isinstance(data.get("data"), list) else [])
                )
                if raw_variants:
                    # LOVD's /variants/{gene} endpoint can ignore the protein filter and
                    # return all variants in the gene; keep only records matching this exact substitution.
                    expected_3 = f"{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}"
                    expected_1 = f"{old_aa}{pos}{new_aa}"
                    lovd_var_pat = re.compile(
                        rf"(?<![A-Za-z0-9])(?:p\.)?\(?({re.escape(expected_3)}|{re.escape(expected_1)})\)?(?![A-Za-z0-9])",
                        re.IGNORECASE,
                    )
                    matched_variants = []
                    for item in raw_variants:
                        if not isinstance(item, dict):
                            continue
                        vot = item.get("variants_on_transcripts")
                        protein_texts = []
                        if isinstance(vot, dict):
                            for tr_info in vot.values():
                                if isinstance(tr_info, dict):
                                    for pk in ("protein", "Protein", "VariantOnTranscript/Protein"):
                                        if tr_info.get(pk):
                                            protein_texts.append(str(tr_info[pk]))
                        for pk in ("protein", "Protein", "VariantOnTranscript/Protein"):
                            if item.get(pk):
                                protein_texts.append(str(item[pk]))
                        if any(lovd_var_pat.search(pt) for pt in protein_texts):
                            matched_variants.append(item)

                    if matched_variants:
                        print(f"      [OK] LOVD: Found {len(matched_variants)} matching variant(s)")
                        return {
                            "source": "LOVD",
                            "database_coverage": True,
                            "search_term": term,
                            "variants_found": len(matched_variants),
                            "clinical_relevance": "Variant documented in LOVD",
                            "first_variant": matched_variants[0],
                        }
            except json.JSONDecodeError:
                continue

    if not any_host_response and timeout_or_connection_failures == len(search_terms):
        with _LOVD_LOCK:
            _lovd_host_down_until = time.monotonic() + LOVD_DOWN_COOLDOWN_SECONDS

    print(f"      [INFO]  No LOVD records found for {gene} {variant_code}")
    return None


def get_clingenreg_allele(gene: str, variant_code: str, *, genomic_mapping=None, refseq_ids=None):
    """Search ClinGen Allele Registry for standardized allele information.
    
    Uses the proper API endpoint at reg.genome.network with HGVS query parameter.
    Can query by gene:p.notation or by genomic coordinates if mapping is provided.
    
    Returns allele registry data or None if not found.
    """
    if not variant_code:
        return None
        
    parsed = normalize_variant(variant_code)
    if not parsed:
        return None
    old_aa, pos, new_aa = parsed
    
    print(f"   >> [ClinGen] Querying Allele Registry...")
    
    # ClinGen Allele Registry PROPER API endpoint (from official docs)
    clingenreg_api = "https://reg.genome.network/allele"
    
    # Helper function for reverse complement
    def reverse_complement(allele):
        complement = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
        return complement.get(allele, allele)
    
    # Try different HGVS formats according to ClinGen API docs
    # They accept: transcript:c.notation, protein:p.notation, genomic:g.notation
    search_variants = []
    
    # Add protein-level HGVS notations
    # 1. Gene based (e.g. SNCA:p.Ala53Thr)
    search_variants.append(f"{gene}:p.{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}")
    
    # 2. RefSeq based (e.g. NP_000345.1:p.Ala53Thr)
    if refseq_ids:
        for rs_id in refseq_ids:
            search_variants.append(f"{rs_id}:p.{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}")

    # Note: Removed hardcoded genomic search. To add it back generically, we'd need
    # reliable NC_ accession mapping for the chromosome.

    try:
        for hgvs_notation in search_variants:
            # Use the proper query parameter 'hgvs' according to docs
            params = {"hgvs": hgvs_notation}
            
            resp = requests.get(clingenreg_api, params=params, headers=HEADERS, timeout=10)
            if resp.status_code == 200:
                try:
                    data = resp.json()
                    # ClinGen returns a single allele object when found; ignore JSON-LD blank nodes (e.g. "_:PA")
                    if isinstance(data, dict) and data.get("@id"):
                        ca_id = str(data.get("@id", "")).strip()
                        if not ca_id or ca_id.startswith("_:") or not re.search(r"(?:CA|PA)\d+", ca_id):
                            continue
                        print(f"      [OK] ClinGen: Found allele {ca_id}")
                        return {
                            "source": "ClinGen_Allele_Registry",
                            "allele_id": ca_id,
                            "hgvs_used": hgvs_notation,
                            "standardized": True,
                            "community_standard_title": data.get("communityStandardTitle"),
                            "external_records": data.get("externalRecords", {}),
                            "raw_data": data
                        }
                except json.JSONDecodeError:
                    continue
            elif resp.status_code == 404:
                continue  # Not found, try next notation
        
        print(f"      [INFO]  No ClinGen Allele Registry records found")
        return None
        
    except Exception as e:
        print(f"      [ERROR] ClinGen query error: {e}")
        return None


def get_dbsnp_rsid(genomic_mapping):
    """Query NCBI dbSNP for rsID and additional variant information.
    
    Uses proper NCBI Variation Services API v0.1.10 endpoints:
    - /refsnp/{rsid} for rsID lookup
    - /vcf/{chrom}/{pos}/{ref}/{alts}/contextuals for VCF coordinate lookup
    
    Returns dbSNP data or None if not found.
    """
    if not genomic_mapping:
        return None
        
    chrom = genomic_mapping.get("chrom")
    pos = genomic_mapping.get("pos")
    ref = genomic_mapping.get("ref")
    alt = genomic_mapping.get("alt")
    
    if not chrom or not pos or not ref or not alt:
        if chrom and pos:
            print(f"      [INFO]  Genomic mapping lacks ref/alt alleles; skipping allele-specific dbSNP lookup at chr{chrom}:{pos}.")
        return None
    
    print(f"   >> [dbSNP] Querying NCBI dbSNP for chr{chrom}:g.{pos}{ref}>{alt}...")
    
    try:
        # Method 1: Try MyVariant.info exact variant endpoint (/v1/variant/{hgvs_id})
        hgvs_id = f"chr{chrom}:g.{pos}{ref}>{alt}"
        myvariant_url = f"https://myvariant.info/v1/variant/{hgvs_id}"
        params = {
            "fields": "dbsnp,dbnsfp.dbsnp",
            "assembly": "hg38",
        }
        resp = requests.get(myvariant_url, params=params, headers=HEADERS, timeout=10)
        if resp.status_code == 200:
            data = resp.json()
            hit = None
            if isinstance(data, list) and data:
                hit = data[0]
            elif isinstance(data, dict) and not data.get("notfound"):
                hit = data
            if isinstance(hit, dict):
                dbsnp_data = hit.get("dbsnp")
                rsid = None

                if dbsnp_data:
                    if isinstance(dbsnp_data, dict):
                        rsid = dbsnp_data.get("rsid")
                    elif isinstance(dbsnp_data, str) and dbsnp_data.startswith("rs"):
                        rsid = dbsnp_data

                if not rsid:
                    hit_id = hit.get("_id", "")
                    if isinstance(hit_id, str) and hit_id.startswith("rs"):
                        rsid = hit_id

                if rsid:
                    print(f"      [OK] dbSNP: Found {rsid}")
                    return {
                        "source": "NCBI_dbSNP_via_MyVariant",
                        "rsid": rsid,
                        "chromosome": chrom,
                        "position": pos,
                        "reference": ref,
                        "alternative": alt,
                        "dbsnp_data": dbsnp_data,
                        "query_used": hgvs_id
                    }
        
        # Method 2: Try NCBI Variation Services API directly (proper endpoint)
        # Using the /vcf/{chrom}/{pos}/{ref}/{alts}/contextuals endpoint from API docs
        if ref and alt:
            variation_api_url = f"https://api.ncbi.nlm.nih.gov/variation/v0/vcf/{chrom}/{pos}/{ref}/{alt}/contextuals"
            resp = requests.get(variation_api_url, headers=HEADERS, timeout=10)
            if resp.status_code == 200:
                data = resp.json()
                # Extract rsID from variation services response
                if data and isinstance(data, dict):
                    # Variation API returns various contextual info including rsIDs
                    rsid_data = data.get("primary_snapshot_data", {}).get("placements_with_allele", [])
                    for placement in rsid_data:
                        allele_annot = placement.get("allele_annotation", [])
                        for annot in allele_annot:
                            clinical_annot = annot.get("clinical", [])
                            for clin in clinical_annot:
                                rs_match = re.search(r"\b(rs\d+)\b", str(clin))
                                if rs_match:
                                    rs_id = rs_match.group(1)
                                    print(f"      [OK] dbSNP: Found {rs_id} via Variation Services API")
                                    return {
                                        "source": "NCBI_Variation_Services_API",
                                        "rsid": rs_id,
                                        "chromosome": chrom,
                                        "position": pos,
                                        "reference": ref,
                                        "alternative": alt,
                                        "variation_data": data
                                    }
        
        print(f"      [INFO]  No allele-specific dbSNP records found at chr{chrom}:g.{pos}{ref}>{alt}")
        return None
        
    except Exception as e:
        print(f"      [ERROR] dbSNP query error: {e}")
        return None
# ==========================================
# 3️⃣ RECALL LAYER: Ensembl
# ==========================================
def get_ensembl_phenotypes(gene_symbol):
    print(f"     - [Ensembl] Querying Aggregated Phenotypes (Recall Layer)...")
    url = f"{ENSEMBL_URL}{gene_symbol}"
    params = {"include_associated": 1}
    
    try:
        resp = requests.get(url, params=params, headers=HEADERS, timeout=20)
        if resp.status_code == 200:
            data = resp.json()
            if not data: return {"total_associations": 0, "top_diseases": []}
            
            disease_counts = {}
            for entry in data:
                desc = entry.get('description')
                if desc:
                    if desc not in disease_counts:
                        disease_counts[desc] = 0
                    disease_counts[desc] += 1
            
            sorted_diseases = sorted(disease_counts.items(), key=lambda x: x[1], reverse=True)[:5]
            
            results = [{"disease": name, "count": count} for name, count in sorted_diseases]
            print(f"      [OK] Success! Found {len(data)} associations.")
            return {"total_associations": len(data), "top_diseases": results}
        else:
            return {"total_associations": 0, "top_diseases": []}
    except Exception:
        return {"total_associations": 0, "top_diseases": []}

# ==========================================
# 4️⃣ PRECISION LAYER: Open Targets
# ==========================================
def get_opentargets_validation(gene_symbol):
    print(f"     - [OpenTargets] Querying Validation Scores (Precision Layer)...")
    
    search_query = """
    query search($queryString: String!) {
      search(queryString: $queryString, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits { id }
      }
    }
    """
    try:
        resp = requests.post(OT_GRAPHQL_URL, json={"query": search_query, "variables": {"queryString": gene_symbol}}, headers=HEADERS, timeout=10)
        hits = resp.json().get("data", {}).get("search", {}).get("hits", [])
        
        if not hits: return {"total_validated": 0, "top_diseases": []}
        target_id = hits[0]["id"]
        
        data_query = """
        query target($id: String!) {
          target(ensemblId: $id) {
            associatedDiseases {
              rows {
                disease { name }
                score
              }
            }
          }
        }
        """
        resp = requests.post(OT_GRAPHQL_URL, json={"query": data_query, "variables": {"id": target_id}}, headers=HEADERS, timeout=10)
        rows = resp.json().get("data", {}).get("target", {}).get("associatedDiseases", {}).get("rows", [])
        
        results = []
        for item in sorted(rows, key=lambda x: x['score'], reverse=True)[:5]:
            results.append({"disease": item['disease']['name'], "overall_score": round(item['score'], 4)})
            
        print(f"      [OK] Success! Validated {len(rows)} targets.")
        return {"total_validated": len(rows), "top_diseases": results}
    except Exception:
        return {"total_validated": 0, "top_diseases": []}

# ==========================================
# 5️⃣ VARIANT-SPECIFIC CONTEXT LAYER
# ==========================================
_UNIPROT_NON_DISEASE_IN_PREFIXES = (
    "dbsnp:",
    "strain",
    "allele",
    "individuals",
    "healthy",
    "control",
    "normal",
    "general population",
    "african",
    "asian",
    "european",
    "caucasian",
    "japanese",
    "chinese",
    "korean",
)


def _build_uniprot_disease_acronym_map(uniprot_data: dict | None) -> dict[str, str]:
    """Map UniProt DISEASE comment acronyms (e.g. 'ALS1') to full disease names."""
    mapping: dict[str, str] = {}
    if not isinstance(uniprot_data, dict):
        return mapping
    for comment in uniprot_data.get("comments") or []:
        if not isinstance(comment, dict):
            continue
        if str(comment.get("commentType") or "").upper() != "DISEASE":
            continue
        disease = comment.get("disease")
        if not isinstance(disease, dict):
            continue
        acronym = str(disease.get("acronym") or "").strip()
        disease_name = str(disease.get("diseaseId") or "").strip()
        if acronym and disease_name:
            mapping[acronym.upper()] = f"{disease_name} ({acronym})"
    return mapping


def extract_uniprot_variant_annotation(
    uniprot_data: dict | None,
    variant_code: str | None,
) -> dict | None:
    """Extract exact-variant curated UniProt Natural variant annotation (e.g. VAR_007132).

    Preserves only variant-level classification (LP/P vs LB/B vs US), variant-level
    disease associations, dbSNP cross-reference, and primary PubMed PMIDs attached
    directly to the matching feature (never gene-level disease comment PMIDs).
    """
    if not isinstance(uniprot_data, dict) or not variant_code:
        return None
    parsed = normalize_variant(variant_code)
    if not parsed:
        return None
    old_aa, pos_str, new_aa = parsed
    pos_int = int(pos_str)

    features = uniprot_data.get("features") or []
    if not isinstance(features, list):
        return None

    matched_feat = None
    for feat in features:
        if not isinstance(feat, dict):
            continue
        ftype = str(feat.get("type") or "").strip().lower()
        if ftype != "natural variant" and "variant" not in ftype:
            continue
        start, end = _extract_feature_bounds(feat)
        if start != pos_int or end != pos_int:
            continue
        alt_seq = feat.get("alternativeSequence") or {}
        if not isinstance(alt_seq, dict):
            continue
        orig = str(alt_seq.get("originalSequence") or "").strip().upper()
        alts = [str(a).strip().upper() for a in (alt_seq.get("alternativeSequences") or []) if a]
        if orig == old_aa.upper() and new_aa.upper() in alts:
            matched_feat = feat
            if ftype == "natural variant":
                break

    if matched_feat is None:
        return None

    feature_id = str(matched_feat.get("featureId") or "").strip() or None
    description = str(matched_feat.get("description") or "").strip()

    # Extract variant-level PubMed PMIDs strictly from this feature's evidences
    pmids: list[str] = []
    seen_pmids: set[str] = set()
    for ev in matched_feat.get("evidences") or []:
        if not isinstance(ev, dict):
            continue
        src = str(ev.get("source") or "").strip().lower()
        if src != "pubmed":
            continue
        raw_id = str(ev.get("id") or "").strip()
        m_pmid = re.fullmatch(r"(?:PMID:?\s*)?(\d{4,10})", raw_id, flags=re.IGNORECASE)
        if m_pmid and m_pmid.group(1) not in seen_pmids:
            seen_pmids.add(m_pmid.group(1))
            pmids.append(m_pmid.group(1))

    # Extract dbSNP rsID from featureCrossReferences or description
    dbsnp_id = None
    for xref in matched_feat.get("featureCrossReferences") or []:
        if not isinstance(xref, dict):
            continue
        if str(xref.get("database") or "").strip().lower() == "dbsnp" and xref.get("id"):
            dbsnp_id = str(xref["id"]).strip()
            break
    if not dbsnp_id and description:
        m_rs = re.search(r"\bdbSNP:(rs\d+)\b", description, flags=re.IGNORECASE)
        if m_rs:
            dbsnp_id = m_rs.group(1)

    # Parse disease associations strictly from this variant's description
    acronym_map = _build_uniprot_disease_acronym_map(uniprot_data)
    diseases: list[str] = []
    seen_diseases: set[str] = set()
    clauses = [c.strip() for c in description.split(";") if c.strip()]
    for clause in clauses:
        cl_lower = clause.lower()
        if cl_lower.startswith("dbsnp:"):
            continue
        if cl_lower.startswith("in "):
            rest = clause[3:].strip()
            rest_lower = rest.lower()
            if not rest or any(rest_lower.startswith(p) for p in _UNIPROT_NON_DISEASE_IN_PREFIXES):
                continue
            # Handle multiple acronyms/diseases separated by " and " or ", "
            parts = [p.strip() for p in re.split(r"\s+and\s+|,\s+", rest) if p.strip()]
            expanded_any = False
            for part in parts:
                if part.upper() in acronym_map:
                    expanded = acronym_map[part.upper()]
                    if expanded.lower() not in seen_diseases:
                        seen_diseases.add(expanded.lower())
                        diseases.append(expanded)
                    expanded_any = True
            if not expanded_any:
                if rest.lower() not in seen_diseases:
                    seen_diseases.add(rest.lower())
                    diseases.append(rest)
        elif clause.upper() in acronym_map:
            expanded = acronym_map[clause.upper()]
            if expanded.lower() not in seen_diseases:
                seen_diseases.add(expanded.lower())
                diseases.append(expanded)

    # Derive curated classification (LP/P vs LB/B vs US)
    desc_no_dbsnp = re.sub(r"\bin\s+dbSNP:rs\d+\b|\bdbSNP:rs\d+\b", "", description, flags=re.IGNORECASE).strip(" ;,.")
    desc_lower = desc_no_dbsnp.lower()

    has_benign_cue = any(
        cue in desc_lower
        for cue in ("likely benign", "benign", "polymorphism", "no effect", "not associated with")
    )
    has_uncertain_cue = any(
        cue in desc_lower
        for cue in ("uncertain", "unknown significance", "susceptibility", "risk factor")
    )

    if diseases and not has_benign_cue and not has_uncertain_cue:
        classification = "LP/P"
        clinical_significance = "Likely pathogenic/Pathogenic (UniProt curated)"
    elif has_uncertain_cue:
        classification = "US"
        clinical_significance = "Uncertain significance (UniProt curated)"
    elif has_benign_cue or (dbsnp_id and not diseases and not desc_lower):
        classification = "LB/B"
        clinical_significance = "Likely benign/Benign (UniProt curated)"
    elif diseases:
        classification = "US"
        clinical_significance = "Uncertain significance (UniProt curated)"
    else:
        classification = "US"
        clinical_significance = "Uncertain significance (UniProt curated)"

    return {
        "source": "UniProt_Curated_Variant",
        "feature_id": feature_id,
        "variant": f"{old_aa.upper()}{pos_int}{new_aa.upper()}",
        "classification": classification,
        "clinical_significance": clinical_significance,
        "diseases": diseases,
        "description": description,
        "pmids": pmids,
        "dbsnp_id": dbsnp_id,
        "variant_match": True,
        "scope": "exact_variant",
    }


def extract_uniprot_features_summary(uniprot_data: dict | None) -> dict:
    """Extract compact UniProt domains/regions and catalogued missense variants.

    Reads only the already-fetched `uniprot_data` dict (zero extra HTTP calls)
    for use by `evidence_lean.py` same_position, same_domain, and spatial_neighbor tiers.
    """
    if not isinstance(uniprot_data, dict):
        return {"domains_regions": [], "catalogued_variants": []}

    features = uniprot_data.get("features") or []
    if not isinstance(features, list):
        return {"domains_regions": [], "catalogued_variants": []}

    acronym_map = _build_uniprot_disease_acronym_map(uniprot_data)
    domains_regions: list[dict] = []
    catalogued_variants: list[dict] = []
    seen_variants: set[str] = set()

    for feat in features:
        if not isinstance(feat, dict):
            continue
        raw_type = str(feat.get("type") or "").strip()
        ftype = raw_type.lower()
        start, end = _extract_feature_bounds(feat)
        if start is None or end is None:
            continue

        if ftype in {"domain", "region"} and end >= start:
            domains_regions.append({
                "type": raw_type,
                "description": str(feat.get("description") or "").strip(),
                "start": int(start),
                "end": int(end),
            })
            continue

        if ftype != "natural variant":
            continue
        if start != end:
            continue

        alt_seq = feat.get("alternativeSequence") or {}
        if not isinstance(alt_seq, dict):
            continue
        orig = str(alt_seq.get("originalSequence") or "").strip().upper()
        alts = [str(a).strip().upper() for a in (alt_seq.get("alternativeSequences") or []) if a]
        if len(orig) != 1 or orig not in AA_MAP:
            continue

        feature_id = str(feat.get("featureId") or "").strip() or None
        description = str(feat.get("description") or "").strip()

        # Classify this UniProt Natural variant using the same rules as extract_uniprot_variant_annotation
        dbsnp_id = None
        for xref in feat.get("featureCrossReferences") or []:
            if isinstance(xref, dict) and str(xref.get("database") or "").strip().lower() == "dbsnp" and xref.get("id"):
                dbsnp_id = str(xref["id"]).strip()
                break
        if not dbsnp_id and description:
            m_rs = re.search(r"\bdbSNP:(rs\d+)\b", description, flags=re.IGNORECASE)
            if m_rs:
                dbsnp_id = m_rs.group(1)

        diseases: list[str] = []
        for clause in [c.strip() for c in description.split(";") if c.strip()]:
            cl_lower = clause.lower()
            if cl_lower.startswith("dbsnp:"):
                continue
            if cl_lower.startswith("in "):
                rest = clause[3:].strip()
                rest_lower = rest.lower()
                if rest and not any(rest_lower.startswith(p) for p in _UNIPROT_NON_DISEASE_IN_PREFIXES):
                    diseases.append(rest)
            elif clause.upper() in acronym_map:
                diseases.append(acronym_map[clause.upper()])

        desc_no_dbsnp = re.sub(
            r"\bin\s+dbSNP:rs\d+\b|\bdbSNP:rs\d+\b", "", description, flags=re.IGNORECASE
        ).strip(" ;,.")
        desc_lower = desc_no_dbsnp.lower()
        has_benign_cue = any(
            cue in desc_lower
            for cue in ("likely benign", "benign", "polymorphism", "no effect", "not associated with")
        )
        has_uncertain_cue = any(
            cue in desc_lower
            for cue in ("uncertain", "unknown significance", "susceptibility", "risk factor")
        )
        if diseases and not has_benign_cue and not has_uncertain_cue:
            classification = "LP/P"
            clinical_significance = "Likely pathogenic/Pathogenic (UniProt curated)"
        elif has_uncertain_cue:
            classification = "US"
            clinical_significance = "Uncertain significance (UniProt curated)"
        elif has_benign_cue or (dbsnp_id and not diseases and not desc_lower):
            classification = "LB/B"
            clinical_significance = "Likely benign/Benign (UniProt curated)"
        else:
            classification = "US"
            clinical_significance = "Uncertain significance (UniProt curated)"

        for alt in alts:
            if len(alt) != 1 or alt not in AA_MAP or alt == orig:
                continue
            vcode = f"{orig}{int(start)}{alt}"
            if vcode in seen_variants:
                continue
            seen_variants.add(vcode)
            catalogued_variants.append({
                "variant": vcode,
                "pos": int(start),
                "wt_aa": orig,
                "alt_aa": alt,
                "feature_id": feature_id,
                "classification": classification,
                "clinical_significance": clinical_significance,
            })

    seq_block = uniprot_data.get("sequence") or {}
    seq_val = seq_block.get("value") if isinstance(seq_block, dict) else None
    seq_len = len(seq_val) if isinstance(seq_val, str) and seq_val else None

    return {
        "domains_regions": domains_regions,
        "catalogued_variants": catalogued_variants,
        "sequence_length": seq_len,
    }


def get_variant_specific_context(
    gene: str,
    variant_code: str,
    uniprot_id: str,
    genomic_mapping: dict | None,
    *,
    uniprot_data: dict | None = None,
    variant_aliases: dict | None = None,
):
    """
    Fetches context SPECIFIC to this variant (not just the gene).
    Tries multiple IDs: gene symbol, UniProt, HGVS protein, genomic coords.
    Returns counts of how many times the variant was found in different DBs,
    plus ``uniprot_variant`` when an exact curated UniProt variant entry exists.
    """
    print(f"   >> [Variant-Specific] Searching for {gene} {variant_code} across databases...")
    
    results = {
        "variant_ids_tried": [],
        "litvar_publications": 0,
        "ensembl_variant_phenotypes": 0,
        "uniprot_variant_annotations": 0,
        "uniprot_variant": None,
        "sources_with_hits": [],
    }
    
    parsed = normalize_variant(variant_code)
    if not parsed:
        return results
    old_aa, pos, new_aa = parsed
    
    # Build list of IDs to try
    ids_to_try = [
        f"{gene} {variant_code}",
        f"{gene}:{variant_code}",
        f"{uniprot_id}:p.{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}",
        f"{gene}:p.{AA_MAP.get(old_aa, old_aa)}{pos}{AA_MAP.get(new_aa, new_aa)}",
    ]
    if genomic_mapping and genomic_mapping.get("ref") and genomic_mapping.get("alt"):
        ids_to_try.append(f"chr{genomic_mapping['chrom']}:g.{genomic_mapping['pos']}{genomic_mapping['ref']}>{genomic_mapping['alt']}")
    
    results["variant_ids_tried"] = ids_to_try
    
    # 1) LitVar2 - literature count (require gene + exact variant token match, including aliases)
    try:
        alias_1_list = [f"{old_aa}{pos}{new_aa}".upper()]
        if isinstance(variant_aliases, dict):
            for al in variant_aliases.get("all_aliases") or []:
                al_up = str(al or "").strip().upper()
                if al_up and al_up not in alias_1_list:
                    alias_1_list.append(al_up)

        token_alts: list[str] = []
        for al1 in alias_1_list[:4]:
            token_alts.append(re.escape(al1))
            p_al = normalize_variant(al1)
            if p_al:
                w1, p_s, m1 = p_al
                al3 = f"{AA_MAP.get(w1, w1)}{p_s}{AA_MAP.get(m1, m1)}".upper()
                token_alts.append(re.escape(al3))

        gene_pat = re.compile(rf"(?<![A-Z0-9]){re.escape(gene.upper())}(?![A-Z0-9])")
        var_pat = re.compile(rf"(?<![A-Z0-9])(?:{'|'.join(token_alts)})(?![A-Z0-9])")
        for query_tok in alias_1_list[:3]:
            query = f"{gene} {query_tok}"
            litvar_resp = requests.get(
                LITVAR_URL,
                params={"query": query},
                headers={"Accept": "application/json"},
                timeout=10
            )
            if litvar_resp.status_code == 200:
                litvar_data = litvar_resp.json()
                if isinstance(litvar_data, list) and litvar_data:
                    # Check if any result matches our exact gene + variant (or alias)
                    for item in litvar_data:
                        if not isinstance(item, dict):
                            continue
                        name = str(item.get("name", "")).upper()
                        hgvs_val = str(item.get("hgvs", "")).upper()
                        raw_gene = item.get("gene")
                        if isinstance(raw_gene, list):
                            gene_list = [str(g).upper() for g in raw_gene]
                        elif raw_gene is not None:
                            gene_list = [str(raw_gene).upper()]
                        else:
                            gene_list = []
                        gene_matches = bool(gene_pat.search(name)) or (gene.upper() in gene_list)
                        var_matches = bool(var_pat.search(name) or var_pat.search(hgvs_val))
                        if gene_matches and var_matches:
                            # Correct field name is 'pmids_count' (with 's')
                            pub_count = item.get("pmids_count", 0)
                            if pub_count and pub_count > results["litvar_publications"]:
                                results["litvar_publications"] = int(pub_count)
                                if "LitVar" not in results["sources_with_hits"]:
                                    results["sources_with_hits"].append("LitVar")
                            break
            if results["litvar_publications"] > 0:
                break
    except Exception as e:
        logger.warning("LitVar2 query failed for %s %s: %s", gene, variant_code, e)
    
    # 2) UniProt variant annotations
    try:
        resolved_uniprot = uniprot_data
        if resolved_uniprot is None and uniprot_id:
            uniprot_feat_url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
            uniprot_resp = requests.get(uniprot_feat_url, headers=HEADERS, timeout=10)
            if uniprot_resp.status_code == 200:
                resolved_uniprot = uniprot_resp.json()
        if isinstance(resolved_uniprot, dict):
            features = resolved_uniprot.get("features", [])
            variant_count = 0
            for feat in features:
                if not isinstance(feat, dict):
                    continue
                ftype = str(feat.get("type", "")).lower()
                if "variant" not in ftype and "mutagenesis" not in ftype:
                    continue
                loc = feat.get("location", {})
                start = loc.get("start", {}).get("value") if isinstance(loc.get("start"), dict) else loc.get("start")
                end = loc.get("end", {}).get("value") if isinstance(loc.get("end"), dict) else loc.get("end")
                if start == int(pos) or end == int(pos):
                    # Check if AA matches
                    alt_seq = feat.get("alternativeSequence", {})
                    orig = alt_seq.get("originalSequence", "") if isinstance(alt_seq, dict) else ""
                    alts = alt_seq.get("alternativeSequences", []) if isinstance(alt_seq, dict) else []
                    # Match check: both WT and mutant AA must match
                    if orig == old_aa and any(a == new_aa for a in alts):
                        variant_count += 1
            results["uniprot_variant_annotations"] = variant_count
            uniprot_var_record = extract_uniprot_variant_annotation(resolved_uniprot, variant_code)
            if uniprot_var_record:
                results["uniprot_variant"] = uniprot_var_record
            if variant_count > 0 and "UniProt" not in results["sources_with_hits"]:
                results["sources_with_hits"].append("UniProt")
    except Exception:
        pass
    
    # 3) Ensembl variation phenotypes (require ref/alt for allele-specific matching)
    if genomic_mapping and genomic_mapping.get("ref") and genomic_mapping.get("alt"):
        try:
            chrom, gpos = genomic_mapping["chrom"], genomic_mapping["pos"]
            req_ref = genomic_mapping["ref"]
            req_alt = genomic_mapping["alt"]
            # Try to get rsID from Ensembl overlap
            overlap_url = f"https://rest.ensembl.org/overlap/region/human/{chrom}:{gpos}-{gpos}"
            overlap_resp = requests.get(
                overlap_url,
                params={"feature": "variation"},
                headers=HEADERS,
                timeout=10
            )
            if overlap_resp.status_code == 200:
                variants = overlap_resp.json()
                for v in variants:
                    if not isinstance(v, dict):
                        continue
                    vid = v.get("id")
                    if not (vid and vid.startswith("rs")):
                        continue
                    # Require exact single-base allele match
                    if v.get("start") != gpos or v.get("end") != gpos:
                        continue
                    alleles = v.get("alleles") or []
                    if req_alt not in alleles or req_ref not in alleles:
                        continue
                    # Query phenotypes for this rsID
                    pheno_url = f"https://rest.ensembl.org/variation/human/{vid}"
                    pheno_resp = requests.get(
                        pheno_url,
                        params={"phenotypes": 1},
                        headers=HEADERS,
                        timeout=10
                    )
                    if pheno_resp.status_code == 200:
                        pheno_data = pheno_resp.json()
                        phenotypes = pheno_data.get("phenotypes", [])
                        if phenotypes:
                            results["ensembl_variant_phenotypes"] = len(phenotypes)
                            if "Ensembl" not in results["sources_with_hits"]:
                                results["sources_with_hits"].append("Ensembl")
                    break
        except Exception:
            pass
    
    hit_count = len(results["sources_with_hits"])
    if hit_count > 0:
        print(f"      [OK] Variant found in {hit_count} source(s): {', '.join(results['sources_with_hits'])}")
    else:
        print(f"      [INFO]  Variant not found in variant-specific DBs (may be novel).")
    
    return results


# ==========================================
#  MAIN CONTROLLER
# ==========================================
def fetch_all_context(protein_name, variant_input=None):
    print(f"\n--- >> STARTING ROBUST CONTEXT RETRIEVAL: {protein_name} ---")
    
    # 1. Identity Verification
    uid, seq, gene, refseq_ids = get_protein_metadata(protein_name)
    if not uid: return None

    # 2. Variant-layer (AlphaMissense + ClinVar via MyVariant + UniProt curated variant)
    am_data = None
    clinvar_data = None
    genomic_mapping = None
    variant_specific = None
    lovd_data = None
    clingenreg_data = None
    dbsnp_data = None
    uniprot_data = None
    uniprot_variant = None
    variant_aliases = None
    
    if variant_input:
        uniprot_data = _fetch_uniprot_entry(uid)

        # Parse and get genomic mapping once
        parsed = normalize_variant(variant_input)
        if parsed:
            old_aa, pos, new_aa = parsed
            genomic_mapping = get_genomic_coordinates(
                gene, old_aa, pos, new_aa, uniprot_id=uid, uniprot_data=uniprot_data
            )
        
        am_data = get_alphamissense_sniper(gene, variant_input, genomic_mapping=genomic_mapping, uniprot_id=uid)
        
        # Try direct ClinVar first; if it only returned gene-level coverage (not an
        # exact variant match), try MyVariant for an exact variant ClinVar record
        # before falling back to the gene-level coverage record.
        clinvar_data = get_clinvar_direct(gene, variant_input, uniprot_id=uid)
        if not clinvar_data or clinvar_data.get("variant_match") is not True:
            myvariant_clinvar = get_clinvar_myvariant(
                gene, variant_input, genomic_mapping=genomic_mapping, uniprot_id=uid
            )
            if myvariant_clinvar:
                clinvar_data = myvariant_clinvar
        
        # NEW: Additional clinical databases for comprehensive coverage
        lovd_data = get_lovd_variants(gene, variant_input)
        clingenreg_data = get_clingenreg_allele(
            gene,
            variant_input,
            genomic_mapping=genomic_mapping,
            refseq_ids=refseq_ids,
        )
        dbsnp_data = get_dbsnp_rsid(genomic_mapping)

        # Mature-chain & isoform protein alias expansion
        variant_aliases = build_variant_protein_aliases(
            variant_input,
            uniprot_data=uniprot_data,
            genomic_mapping=genomic_mapping,
            clingenreg_data=clingenreg_data,
        )
        
        # NEW: Variant-specific context (including exact UniProt VAR_* extraction)
        variant_specific = get_variant_specific_context(
            gene,
            variant_input,
            uid,
            genomic_mapping,
            uniprot_data=uniprot_data,
            variant_aliases=variant_aliases,
        )
        uniprot_variant = (
            variant_specific.get("uniprot_variant")
            if isinstance(variant_specific, dict)
            else None
        )
        
        #  FILTER LOGIC
        if am_data and am_data['score'] < 0.2:
            print(f"\n   [WARN]  [FILTER WARNING] Variant {variant_input} appears BENIGN.")
            print("       The structural analysis may yield negative results.\n")

    print(">> [Context] Executing Ensembl (Recall) + OpenTargets (Precision)...")
    
    # 3. Gene-level Data Fetch
    recall_data = get_ensembl_phenotypes(gene)
    precision_data = get_opentargets_validation(gene)
    
    # 4. Structure the Final Report
    uniprot_features_summary = extract_uniprot_features_summary(uniprot_data) if uniprot_data else None
    context_data = {
        "gene": gene,
        "uniprot_id": uid,
        "variant": variant_input,
        "variant_aliases": variant_aliases if variant_input else None,
        "alphamissense_sniper": am_data,
        "clinvar": clinvar_data,
        "uniprot_variant": uniprot_variant if variant_input else None,
        "uniprot_features_summary": uniprot_features_summary,
        "lovd": lovd_data if variant_input else None,
        "clingenreg": clingenreg_data if variant_input else None,
        "dbsnp": dbsnp_data if variant_input else None,
        "variant_specific_context": variant_specific,
        "gene_level_context": {
            "recall_layer_ensembl": recall_data,
            "precision_layer_opentargets": precision_data
        },
        "evidence_summary": {
            "gene_ensembl_associations": recall_data.get("total_associations", 0) if isinstance(recall_data, dict) else 0,
            "gene_opentargets_validated": precision_data.get("total_validated", 0) if isinstance(precision_data, dict) else 0,
            "variant_literature_count": variant_specific.get("litvar_publications", 0) if variant_specific else 0,
            "variant_uniprot_annotations": variant_specific.get("uniprot_variant_annotations", 0) if variant_specific else 0,
            "variant_ensembl_phenotypes": variant_specific.get("ensembl_variant_phenotypes", 0) if variant_specific else 0,
            "variant_in_clinvar": bool(
                clinvar_data and clinvar_data.get("variant_match") is True
            ),
            "variant_in_uniprot_curated": bool(
                uniprot_variant and uniprot_variant.get("variant_match") is True
            ),
            "gene_has_clinvar_pathogenic": bool(
                clinvar_data and clinvar_data.get("scope") == "gene_level"
            ),
            "variant_in_alphamissense": am_data is not None,
            "variant_in_lovd": lovd_data is not None,
            "variant_in_clingenreg": clingenreg_data is not None,
            "variant_in_dbsnp": dbsnp_data is not None,
            "total_clinical_databases": sum([
                1 if (clinvar_data and clinvar_data.get("variant_match") is True) else 0,
                1 if (uniprot_variant and uniprot_variant.get("variant_match") is True) else 0,
                1 if lovd_data else 0, 
                1 if clingenreg_data else 0,
                1 if dbsnp_data else 0
            ])
        }
    }
    
    label = f"{gene}_{variant_input}" if variant_input else gene
    save_path = os.path.join(DATA_DIR, f"{label}_context.json")
    with open(save_path, "w") as f:
        json.dump(context_data, f, indent=4)
        
    print(f"[OK] Context saved to {save_path}")
    return context_data

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("protein", type=str, help="Gene Symbol (e.g., SNCA)")
    parser.add_argument("--variant", type=str, help="Optional Variant (e.g., A53T)", default=None)
    args = parser.parse_args()
    
    fetch_all_context(args.protein, args.variant)

"""\
=============================================================================
>> MODULE: Context Retrieval Engine (fetch_context.py)
=============================================================================
PURPOSE
    Fetches context for a protein (gene symbol) and an optional variant.
    The goal is to answer:
      - Is this a real reviewed human protein?
      - Is this variant seen in clinical databases?
      - How much supporting evidence exists (counts + links/IDs where possible)?

WHAT YOU INPUT
    - protein_name: gene symbol (e.g., SNCA, MAPT, SOD1)
    - variant_input (optional): supports both formats:
        * 1-letter: A53T
        * 3-letter: Ala53Thr
      The code normalizes these into a consistent internal form.

PIPELINE OVERVIEW (SIMPLE)
    1) Identity check (UniProt)
       - Confirms the target is a reviewed human protein
       - Returns UniProt accession and a list of RefSeq protein IDs (NP_...) for
         downstream databases that require RefSeq accessions

    2) Variant mapping (Ensembl VEP)
       - Converts protein change (p.) into hg38 genomic coordinates when possible
       - If mapping fails, genomic-only databases are skipped safely

    3) Variant clinical lookups (many sources, best-effort)
       - AlphaMissense (via MyVariant): pathogenicity score if available
       - ClinVar:
           * Direct NCBI E-utilities search (gene-level pathogenic coverage)
           * MyVariant fallback (coordinate-based ClinVar fields)
       - LOVD: variant search in shared LOVD installation
       - ClinGen Allele Registry: tries RefSeq HGVS using UniProt-derived NP_ IDs
       - dbSNP: tries MyVariant first; then NCBI Variation API; then E-utilities

    4) Variant-specific evidence summary
       - LitVar2: publication counts for the variant
       - UniProt: variant/mutagenesis features near the position
       - Ensembl overlap: phenotype/variation hits at the genomic coordinate

    5) Gene-level context
       - Ensembl phenotypes: broad association recall layer
       - Open Targets: evidence-ranked validated targets / associations

WHY THIS IS “UNIVERSAL”
    - No gene is hardcoded (RefSeq IDs come from UniProt for each protein)
    - Each external API is optional: failures degrade gracefully (None) without
      breaking the whole pipeline
    - Variant input supports both 1-letter and 3-letter amino acid formats

IMPORTANT LIMITATION (REAL-WORLD)
    Some databases are strict about reference sequences and numbering.
    Example: a variant commonly written as A4V may correspond to Ala5Val on a
    specific RefSeq protein due to initiator methionine handling.
    When that happens, ClinGen can return “IncorrectReferenceAllele” even though
    the biology is correct.

OUTPUT (WHAT GETS SAVED)
    Writes JSON into data/context/<GENE>_<VARIANT>_context.json containing:
      - gene, uniprot_id, variant
      - per-database blocks: alphamissense_sniper, clinvar, lovd, clingenreg, dbsnp
      - variant_specific_context (LitVar/UniProt/Ensembl evidence)
      - gene_level_context (Ensembl + OpenTargets)
      - evidence_summary (easy-to-compare counts/booleans)
=============================================================================
"""

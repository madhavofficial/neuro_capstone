"""Retrieve one wild-type model for the structural heuristics.

A variant tag does not build a mutant structure. The substitution is applied
later, in silico, by ``analyze_structure.py``.
"""

import requests
import os
import argparse
import sys
import re
import threading

# ==========================================
# ️ CONFIGURATION
# ==========================================
PROJECT_ROOT = os.path.dirname(os.path.abspath(__file__))
STRUCTURE_DIR = os.path.join(PROJECT_ROOT, "data", "structure")
os.makedirs(STRUCTURE_DIR, exist_ok=True)

# URLs
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
ALPHAFOLD_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{}"

# Headers (Essential to avoid being blocked by EBI/UniProt)
HEADERS = {
    "User-Agent": "NeuroCapstone/1.0 (Educational Research)",
    "Accept": "application/json"
}

_THREAD_STATE = threading.local()


def _set_last_structure_error(message):
    _THREAD_STATE.last_error = message


def get_last_structure_error():
    """Return the failure detail from the most recent get_structure call on this thread."""
    return getattr(_THREAD_STATE, "last_error", None)


# ==========================================
#  INTELLIGENCE LAYER (Resolvers)
# ==========================================

def resolve_uniprot_id_with_error(gene_symbol):
    """
    Auto-detects the UniProt ID for a gene symbol.
    Defaults to: Human (9606) + Reviewed (Swiss-Prot).
    Returns (primary_accession, error_message, unreachable).
    """
    print(f"   >> Resolving ID for gene '{gene_symbol}'...")

    # Query: Gene Name + Human + Reviewed (High Confidence)
    query = f"gene_exact:{gene_symbol} AND organism_id:9606 AND reviewed:true"
    params = {
        "query": query,
        "format": "json",
        "size": 1  # We only want the top match
    }

    try:
        response = requests.get(UNIPROT_SEARCH_URL, params=params, headers=HEADERS, timeout=15)
    except Exception as e:
        err = f"UniProt lookup failed for '{gene_symbol}': {type(e).__name__}: {e}"
        print(f"      [ERROR] {err}")
        return None, err, True

    if response.status_code != 200:
        err = f"UniProt lookup failed for '{gene_symbol}' (HTTP {response.status_code})"
        print(f"      [ERROR] {err}")
        return None, err, True

    try:
        data = response.json()
    except ValueError as e:
        err = f"UniProt lookup returned invalid JSON for '{gene_symbol}': {e}"
        print(f"      [ERROR] {err}")
        return None, err, False

    results = data.get("results") if isinstance(data, dict) else None
    if isinstance(results, list) and results and isinstance(results[0], dict) and results[0].get("primaryAccession"):
        primary_accession = results[0]["primaryAccession"]
        desc = results[0].get("proteinDescription")
        rec = desc.get("recommendedName") if isinstance(desc, dict) else None
        full = rec.get("fullName") if isinstance(rec, dict) else None
        protein_name = full.get("value", "unknown") if isinstance(full, dict) else "unknown"
        print(f"      [OK] Found: {primary_accession} ({protein_name})")
        return primary_accession, None, False

    err = f"UniProt lookup returned no reviewed human entry for '{gene_symbol}'"
    print(f"      [ERROR] {err}")
    return None, err, False


def resolve_uniprot_id(gene_symbol):
    """
    Auto-detects the UniProt ID for a gene symbol.
    Defaults to: Human (9606) + Reviewed (Swiss-Prot).
    """
    uniprot_id, _, _ = resolve_uniprot_id_with_error(gene_symbol)
    return uniprot_id

def get_uniprot_sequence(uniprot_id):
    """
    Fetches the canonical amino acid sequence from UniProt.
    """
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.fasta"
    try:
        response = requests.get(url, headers=HEADERS)
        if response.status_code == 200:
            lines = response.text.splitlines()
            # Join lines, skipping the header (>sp|...)
            sequence = "".join([line.strip() for line in lines if not line.startswith(">")])
            return sequence
    except Exception as e:
        print(f"   [ERROR] UniProt Connection Failed: {e}")
        return None
    return None

def get_alphafold_url_via_api(uniprot_id):
    """
    Asks AlphaFold API for the latest PDB URL (No more version guessing).
    """
    api_url = ALPHAFOLD_API_URL.format(uniprot_id)
    try:
        resp = requests.get(api_url, headers=HEADERS, timeout=10)
        
        if resp.status_code == 200:
            data = resp.json()
            if data and isinstance(data, list):
                # The API returns a list; the first entry is usually the best model
                pdb_url = data[0].get("pdbUrl")
                return pdb_url
    except Exception as e:
        print(f"      [WARN]  AlphaFold API Check Failed: {e}")
    
    return None

def apply_mutation(wild_type_seq, mutation_code):
    """
    Parses 'A53T', checks validity against WT, and applies it.
    """
    match = re.match(r"([A-Z])(\d+)([A-Z])", mutation_code.upper())
    if not match:
        print(f"   [ERROR] Error: Invalid mutation format '{mutation_code}'. Use format like 'A53T'.")
        return None

    old_aa, pos_str, new_aa = match.groups()
    position = int(pos_str) - 1 

    if position < 0 or position >= len(wild_type_seq):
        print(f"   [ERROR] Error: Position {pos_str} is outside sequence length.")
        return None

    actual_aa = wild_type_seq[position]
    if actual_aa != old_aa:
        print(f"   [ERROR] BIOLOGY ERROR: Position {pos_str} is '{actual_aa}', not '{old_aa}'. Check your gene/mutation.")
        return None

    seq_list = list(wild_type_seq)
    seq_list[position] = new_aa
    print(f"   [OK] Mutation Verified: Swapped {old_aa} -> {new_aa} at position {pos_str}.")
    return "".join(seq_list)

# ==========================================
#  MAIN LOGIC
# ==========================================

def get_structure(gene_symbol, uniprot_id_arg=None, manual_sequence=None, variant_tag=None):
    _set_last_structure_error(None)
    print(f"\n--- >> STARTING STRUCTURE RETRIEVAL: {gene_symbol} ---")

    save_path = os.path.join(STRUCTURE_DIR, f"{gene_symbol}.pdb")

    # 1. RESOLVE ID
    uniprot_id = uniprot_id_arg
    uniprot_error = None
    uniprot_unreachable = False
    if not uniprot_id:
        uniprot_id, uniprot_error, uniprot_unreachable = resolve_uniprot_id_with_error(gene_symbol)
        if not uniprot_id:
            if uniprot_unreachable and not variant_tag and os.path.isfile(save_path):
                print(
                    f"   [WARN]  {uniprot_error}; using saved local structure at: {save_path}"
                )
                return save_path
            _set_last_structure_error(uniprot_error or f"Could not resolve UniProt ID for '{gene_symbol}'")
            return None  # Cannot proceed without ID or saved local structure

    # ------------------------------------------
    # PATH A: EXPLICIT VARIANT (Force Generation)
    # ------------------------------------------
    if variant_tag:
        label = f"{gene_symbol}_{variant_tag}"
        target_seq = None

        if manual_sequence:
            print(f"    Mode: Manual Variant Sequence Provided.")
            target_seq = manual_sequence
        else:
            print(f"    Mode: Auto-Mutating '{variant_tag}' from Wild Type...")
            wt_seq = get_uniprot_sequence(uniprot_id)
            if wt_seq:
                target_seq = apply_mutation(wt_seq, variant_tag)
        
        if target_seq:
            _set_last_structure_error("Variant structure generation is not supported (ESMFold removed).")
            print("   [ERROR] Variant structure generation is not supported (ESMFold removed). Use a pre-folded PDB.")
            return None
        else:
            _set_last_structure_error(f"Failed to prepare variant sequence for {label}.")
            print("   [ERROR] Failed to prepare variant sequence.")
            return None

    # ------------------------------------------
    # PATH B: CANONICAL (Check AlphaFold API)
    # ------------------------------------------
    print(f"   [INFO]  Mode: Canonical (Wild Type). Checking AlphaFold DB...")
    
    if os.path.isfile(save_path):
        print(f"   [OK] Structure already exists at: {save_path}")
        return save_path

    # Step 1: Discover URL via API
    pdb_url = get_alphafold_url_via_api(uniprot_id)
    
    if pdb_url:
        print(f"      >> Found URL via API: {pdb_url}")
        try:
            # Step 2: Download the file
            pdb_resp = requests.get(pdb_url, headers=HEADERS, timeout=30)
            if pdb_resp.status_code == 200:
                os.makedirs(STRUCTURE_DIR, exist_ok=True)
                with open(save_path, "wb") as f:
                    f.write(pdb_resp.content)
                print(f"   [OK] Success! Downloaded from AlphaFold DB (High Confidence).")
                return save_path
            _set_last_structure_error(
                f"AlphaFold download failed for {gene_symbol} ({uniprot_id}) (HTTP {pdb_resp.status_code})"
            )
        except Exception as e:
            _set_last_structure_error(
                f"AlphaFold download error for {gene_symbol} ({uniprot_id}): {type(e).__name__}: {e}"
            )
            print(f"      [ERROR] Download Error: {e}")
    else:
        _set_last_structure_error(f"No AlphaFold model found for {gene_symbol} ({uniprot_id})")
        print(f"   [WARN]  No AlphaFold model found in API. No fallback available.")

    return None

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("gene", type=str, help="Gene Symbol (e.g., SNCA)")
    
    # Optional Arguments
    parser.add_argument("--id", type=str, help="Optional: UniProt ID. If skipped, auto-detects Human ID.", default=None)
    parser.add_argument("--variant_tag", type=str, help="Mutation Code (e.g., A53T)", default=None)
    parser.add_argument("--seq", type=str, help="Manual sequence override", default=None)
    
    args = parser.parse_args()
    
    # Safety Check
    if args.seq and not args.variant_tag:
        print("[ERROR] CRITICAL ERROR: You provided a sequence but no --variant_tag.")
        sys.exit(1)

    get_structure(args.gene, args.id, args.seq, args.variant_tag)
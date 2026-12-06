"""Deterministic Evidence-Based VUS Prediction (`evidence_lean`) for true blank variants.

A true blank variant has:
  1. No exact-variant ClinVar record (not even VUS or Conflicting).
  2. No exact-variant UniProt VAR_* record.
  3. No mention of the variant (or any mature-chain / isoform alias, 1-letter or 3-letter)
     in the pre-threshold chunked literature corpus.

This module sits beside the existing clinical classification and never modifies
`derive_global_status()`, `STRUCTURAL_DISCOVERY_VUS`, or `PREDICTED_PATHOGENIC_VUS`.
"""

from __future__ import annotations

import logging
import os
import re
from typing import Any, Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

AA_1_TO_3: Dict[str, str] = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
AA_3_TO_1: Dict[str, str] = {v: k for k, v in AA_1_TO_3.items()}
AA_1_TO_TITLE3: Dict[str, str] = {k: v.capitalize() for k, v in AA_1_TO_3.items()}

POSITIVE_RESIDUES = {"ARG", "LYS", "HIP"}
NEGATIVE_RESIDUES = {"ASP", "GLU"}
HELICAL_STRUCTURES = {"Alpha Helix", "Helix-3", "Helix-5"}

ALPHAMISSENSE_PATHOGENIC_CUTOFF = 0.564
ALPHAMISSENSE_BENIGN_CUTOFF = 0.34
THERMOMPNN_DESTABILISING_CUTOFF = 1.0
THERMOMPNN_STABILISING_CUTOFF = -1.0
SPATIAL_NEIGHBOR_RADIUS_A = 8.0
MAX_ROWS_PER_TIER = 8

_TIERS = ("same_position", "same_domain", "spatial_neighbor")


def _parse_missense(variant_code: Optional[str]) -> Optional[Tuple[str, int, str]]:
    """Parse 1-letter or 3-letter missense notation into (wt_1, pos_int, alt_1)."""
    if not variant_code or not isinstance(variant_code, str):
        return None
    s = variant_code.strip()
    if s.lower().startswith("p."):
        s = s[2:].strip()
    if s.startswith("(") and s.endswith(")"):
        s = s[1:-1].strip()

    m1 = re.fullmatch(r"([A-Za-z])(\d+)([A-Za-z])", s)
    if m1:
        w, p, a = m1.group(1).upper(), int(m1.group(2)), m1.group(3).upper()
        if w in AA_1_TO_3 and a in AA_1_TO_3:
            return (w, p, a)

    m3 = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})", s)
    if m3:
        w3, p, a3 = m3.group(1).upper(), int(m3.group(2)), m3.group(3).upper()
        if w3 in AA_3_TO_1 and a3 in AA_3_TO_1:
            return (AA_3_TO_1[w3], p, AA_3_TO_1[a3])

    return None


def _to_three(aa: Optional[str]) -> str:
    """Normalize a 1-letter or 3-letter residue code to uppercase 3-letter (preserving HIP)."""
    if not aa:
        return ""
    up = str(aa).strip().upper()
    if up == "HIP":
        return "HIP"
    if len(up) == 1 and up in AA_1_TO_3:
        return AA_1_TO_3[up]
    return up


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def resolve_target_residue_index(
    variant: str,
    physics_vector: Optional[Dict[str, Any]] = None,
) -> Optional[int]:
    """Read the checked residue index persisted by analyze_structure.analyze_protein().

    Falls back to parsing ``variant`` only when no persisted integer is present
    (e.g., when physics was unavailable or in minimal unit-test fixtures).
    """
    if isinstance(physics_vector, dict):
        struct_wt = physics_vector.get("structural_context_wt")
        if isinstance(struct_wt, dict):
            raw = struct_wt.get("resolved_residue_index")
            if isinstance(raw, int) and not isinstance(raw, bool):
                return raw
        for key in ("resolved_residue_index", "position"):
            raw = physics_vector.get(key)
            if isinstance(raw, int) and not isinstance(raw, bool):
                return raw

    parsed = _parse_missense(variant)
    return parsed[1] if parsed else None


def _build_alias_mention_regex(
    variant: str,
    clinical_context: Optional[Dict[str, Any]],
) -> Optional[re.Pattern[str]]:
    """Build a word-boundary regex matching the variant and all 1-letter & 3-letter aliases."""
    from pipeline import extract_variant_aliases

    alias_1_tokens = extract_variant_aliases(clinical_context, variant)
    patterns: List[str] = []
    seen: set[str] = set()

    def _add_token(tok: str) -> None:
        t = tok.strip()
        if t and t.lower() not in seen:
            seen.add(t.lower())
            patterns.append(re.escape(t))

    for tok in alias_1_tokens:
        _add_token(tok)
        parsed = _parse_missense(tok)
        if parsed:
            w1, pos_int, a1 = parsed
            _add_token(f"{w1}{pos_int}{a1}")
            _add_token(f"p.{w1}{pos_int}{a1}")
            w3 = AA_1_TO_TITLE3.get(w1, "")
            a3 = AA_1_TO_TITLE3.get(a1, "")
            if w3 and a3:
                _add_token(f"{w3}{pos_int}{a3}")
                _add_token(f"p.{w3}{pos_int}{a3}")

    if not patterns:
        return None
    return re.compile(rf"(?<![A-Za-z0-9])(?:{'|'.join(patterns)})(?![A-Za-z0-9])", re.IGNORECASE)


def _corpus_mentions_variant(
    variant: str,
    clinical_context: Optional[Dict[str, Any]],
    corpus_chunks: List[Dict[str, Any]],
) -> bool:
    """Return True if any chunk in the pre-threshold corpus names the variant or an alias."""
    regex = _build_alias_mention_regex(variant, clinical_context)
    if regex is None:
        return False

    for chunk in corpus_chunks:
        if not isinstance(chunk, dict):
            continue
        for field in ("chunk", "text", "title"):
            val = chunk.get(field)
            if isinstance(val, str) and val and regex.search(val):
                return True
    return False


def is_true_blank_variant(
    variant: str,
    clinical_context: Optional[Dict[str, Any]],
    corpus_chunks: Optional[List[Dict[str, Any]]],
) -> bool:
    """Return True strictly when the variant is a true blank (`clinical_record == 'not_found'`).

    A missing corpus (`corpus_chunks is None`) means the corpus check did not run,
    so this returns False rather than falsely treating the variant as blank.
    """
    if corpus_chunks is None:
        return False

    ctx = clinical_context if isinstance(clinical_context, dict) else {}

    # 1. Exact ClinVar record check (Pathogenic, Benign, VUS, or Conflicting all count as a record)
    clinvar = ctx.get("clinvar")
    if isinstance(clinvar, dict):
        if clinvar.get("variant_match") is True:
            return False
        if (
            str(clinvar.get("scope") or "").strip().lower() == "exact_variant"
            and clinvar.get("clinical_significance")
        ):
            return False

    # 2. Exact UniProt VAR_* record check
    uniprot_var = ctx.get("uniprot_variant")
    if not isinstance(uniprot_var, dict):
        vsc = ctx.get("variant_specific_context")
        if isinstance(vsc, dict):
            uniprot_var = vsc.get("uniprot_variant")
    if isinstance(uniprot_var, dict):
        if uniprot_var.get("variant_match") is True:
            return False
        if uniprot_var.get("feature_id") or uniprot_var.get("classification"):
            return False

    # 3. Pre-threshold chunked literature corpus mention check (with aliases)
    if _corpus_mentions_variant(variant, ctx, corpus_chunks):
        return False

    return True


def _charge_reversal_direction(wt_3: str, mut_3: str) -> Optional[str]:
    """Return '+_to_-' or '-_to_+' only for a full opposite-sign formal charge reversal."""
    w = _to_three(wt_3)
    m = _to_three(mut_3)
    if w in POSITIVE_RESIDUES and m in NEGATIVE_RESIDUES:
        return "+_to_-"
    if w in NEGATIVE_RESIDUES and m in POSITIVE_RESIDUES:
        return "-_to_+"
    return None


def compute_same_change_class(
    wt_3: str,
    mut_3: str,
    other_wt_3: str,
    other_mut_3: str,
    secondary_structure: Optional[str],
) -> bool:
    """Return True only when both substitutions share the same physical mechanism class:
      1. Both introduce PRO in a helical secondary structure, OR
      2. Both reverse formal charge in the same direction (+→− and +→−, or −→+ and −→+).
    """
    w1 = _to_three(wt_3)
    m1 = _to_three(mut_3)
    w2 = _to_three(other_wt_3)
    m2 = _to_three(other_mut_3)

    if secondary_structure in HELICAL_STRUCTURES and m1 == "PRO" and m2 == "PRO":
        return True

    dir1 = _charge_reversal_direction(w1, m1)
    if dir1 is not None and dir1 == _charge_reversal_direction(w2, m2):
        return True

    return False


def _classification_polarity(label: Optional[str]) -> Optional[str]:
    """Map a related variant's own ClinVar or UniProt label to 'pathogenic', 'benign', or None."""
    if not label or not isinstance(label, str):
        return None
    low = label.strip().lower()
    if not low or low == "not_found":
        return None
    if any(tok in low for tok in ("conflicting", "uncertain", "vus", "ambiguous")):
        return None
    if low == "lp/p" or "pathogenic" in low:
        return "pathogenic"
    if low == "lb/b" or "benign" in low:
        return "benign"
    return None


def _get_uniprot_summary(clinical_context: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    if not isinstance(clinical_context, dict):
        return {"domains_regions": [], "catalogued_variants": [], "sequence_length": None}
    summary = clinical_context.get("uniprot_features_summary")
    if isinstance(summary, dict):
        seq_len = summary.get("sequence_length")
        return {
            "domains_regions": list(summary.get("domains_regions") or []),
            "catalogued_variants": list(summary.get("catalogued_variants") or []),
            "sequence_length": int(seq_len) if isinstance(seq_len, int) and not isinstance(seq_len, bool) and seq_len > 0 else None,
        }
    return {"domains_regions": [], "catalogued_variants": [], "sequence_length": None}


def _canonical_variant_key(gene: str, variant_code: str) -> str:
    parsed = _parse_missense(variant_code)
    norm_v = f"{parsed[0]}{parsed[1]}{parsed[2]}" if parsed else variant_code.strip().upper()
    return f"{gene.strip().upper()}:{norm_v}"


def _collect_same_position(
    gene: str,
    resolved_pos: int,
    wt_1: str,
    alt_1: str,
    secondary_structure: Optional[str],
    catalogued_variants: List[Dict[str, Any]],
    clinvar_same_pos_records: Optional[List[Dict[str, Any]]],
) -> List[Dict[str, Any]]:
    """Tier 1: other missense substitutions at resolved_pos in the same gene."""
    merged: Dict[str, Dict[str, Any]] = {}
    self_key = f"{gene.strip().upper()}:{wt_1}{resolved_pos}{alt_1}"

    def _upsert(
        other_wt_1: str,
        other_alt_1: str,
        classification: str,
        source: str,
        *,
        prefer_replace: bool = False,
    ) -> None:
        if other_alt_1 == alt_1:
            return
        vcode = f"{other_wt_1}{resolved_pos}{other_alt_1}"
        key = f"{gene.strip().upper()}:{vcode}"
        if key == self_key:
            return
        cls = (classification or "").strip() or "not_found"
        existing = merged.get(key)
        if existing is not None:
            if existing.get("_conflicted"):
                return
            existing_cls = str(existing["their_classification"])
            existing_pol = _classification_polarity(existing_cls)
            new_pol = _classification_polarity(cls)
            if existing_pol is not None and new_pol is not None and existing_pol != new_pol:
                existing_src = existing.get("_source", "prior source")
                existing["their_classification"] = "Conflicting (UniProt vs ClinVar)"
                existing["why"] = (
                    f"Different substitution at residue {resolved_pos} "
                    f"({existing_src}: {existing_cls} vs {source}: {cls})"
                )
                existing["_conflicted"] = True
            elif prefer_replace and new_pol is not None:
                existing["their_classification"] = cls
                existing["why"] = f"Different substitution at residue {resolved_pos} ({source})"
                existing["_source"] = source
            return
        merged[key] = {
            "gene": gene,
            "variant": vcode,
            "tier": "same_position",
            "why": f"Different substitution at residue {resolved_pos} ({source})",
            "distance_angstrom": None,
            "their_classification": cls,
            "same_change_class": compute_same_change_class(
                wt_1, alt_1, other_wt_1, other_alt_1, secondary_structure
            ),
            "_pos": resolved_pos,
            "_source": source,
        }

    # 1a. UniProt catalogued variants already on context_data
    for item in catalogued_variants:
        if not isinstance(item, dict):
            continue
        if item.get("pos") != resolved_pos:
            continue
        parsed = _parse_missense(item.get("variant"))
        if not parsed:
            continue
        ow, opos, oa = parsed
        if opos != resolved_pos or oa == alt_1:
            continue
        cls = item.get("clinical_significance") or item.get("classification") or "not_found"
        fid = item.get("feature_id")
        src = f"UniProt {fid}" if fid else "UniProt"
        _upsert(ow, oa, str(cls), src, prefer_replace=False)

    # 1b. Optional single-call ClinVar same-position records
    for rec in clinvar_same_pos_records or []:
        if not isinstance(rec, dict):
            continue
        parsed = _parse_missense(rec.get("variant"))
        if not parsed:
            continue
        ow, opos, oa = parsed
        if opos != resolved_pos or oa == alt_1:
            continue
        cls = rec.get("clinical_significance") or rec.get("classification") or "not_found"
        acc = rec.get("accession")
        src = f"ClinVar {acc}" if acc else "ClinVar"
        _upsert(ow, oa, str(cls), src, prefer_replace=True)

    rows = list(merged.values())
    rows.sort(
        key=lambda r: (
            0 if r["same_change_class"] else 1,
            0 if _classification_polarity(r["their_classification"]) is not None else 1,
            r["variant"],
        )
    )
    return rows


def _collect_same_domain(
    gene: str,
    resolved_pos: int,
    wt_1: str,
    alt_1: str,
    domains_regions: List[Dict[str, Any]],
    catalogued_variants: List[Dict[str, Any]],
    *,
    sequence_length: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Tier 2 (display only): catalogued UniProt variants in an enclosing Domain (preferred)
    or non-whole-protein Region containing resolved_pos.
    """
    enclosing_domains: List[Dict[str, Any]] = []
    enclosing_regions: List[Dict[str, Any]] = []
    for dom in domains_regions:
        if not isinstance(dom, dict):
            continue
        start = dom.get("start")
        end = dom.get("end")
        if not (isinstance(start, int) and isinstance(end, int) and start <= resolved_pos <= end):
            continue
        dtype = str(dom.get("type") or "").strip().lower()
        if dtype == "domain":
            enclosing_domains.append(dom)
        else:
            # Skip Regions that span most of the protein (>= 60% of sequence length)
            span = end - start + 1
            if sequence_length and sequence_length > 0 and span >= 0.6 * sequence_length:
                continue
            enclosing_regions.append(dom)

    enclosing = enclosing_domains if enclosing_domains else enclosing_regions
    if not enclosing:
        return []

    self_key = f"{gene.strip().upper()}:{wt_1}{resolved_pos}{alt_1}"
    out: Dict[str, Dict[str, Any]] = {}

    for item in catalogued_variants:
        if not isinstance(item, dict):
            continue
        parsed = _parse_missense(item.get("variant"))
        if not parsed:
            continue
        ow, opos, oa = parsed
        if opos == resolved_pos:
            continue
        vcode = f"{ow}{opos}{oa}"
        key = f"{gene.strip().upper()}:{vcode}"
        if key == self_key or key in out:
            continue
        matched_dom = next(
            (d for d in enclosing if d["start"] <= opos <= d["end"]),
            None,
        )
        if matched_dom is None:
            continue
        dtype = str(matched_dom.get("type") or "Region").strip().lower()
        dname = str(matched_dom.get("description") or "").strip()
        label = f"{dname}, residues {matched_dom['start']}–{matched_dom['end']}" if dname else f"residues {matched_dom['start']}–{matched_dom['end']}"
        cls = str(item.get("clinical_significance") or item.get("classification") or "not_found").strip() or "not_found"
        out[key] = {
            "gene": gene,
            "variant": vcode,
            "tier": "same_domain",
            "why": f"Same UniProt {dtype} ({label})",
            "distance_angstrom": None,
            "their_classification": cls,
            "same_change_class": None,
            "_pos": opos,
        }

    rows = list(out.values())
    rows.sort(key=lambda r: (abs(int(r["_pos"]) - resolved_pos), r["variant"]))
    return rows


def _find_ca_neighbors_within_radius(
    pdb_path: Optional[str],
    resolved_pos: int,
    radius: float = SPATIAL_NEIGHBOR_RADIUS_A,
) -> Dict[int, float]:
    """Return {neighbor_resseq: min_ca_distance_angstrom} for WT PDB Cα atoms within radius."""
    if not pdb_path or not isinstance(pdb_path, str) or not os.path.isfile(pdb_path):
        return {}

    try:
        from Bio.PDB import NeighborSearch, PDBParser

        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("wt", pdb_path)
        model = next(structure.get_models(), None)
        if model is None:
            return {}

        target_chain = None
        target_ca = None
        for chain in model:
            for residue in chain:
                if residue.id[0] != " ":
                    continue
                if int(residue.id[1]) == resolved_pos and "CA" in residue:
                    target_chain = chain
                    target_ca = residue["CA"]
                    break
            if target_ca is not None:
                break

        if target_chain is None or target_ca is None:
            return {}

        ca_atoms = [
            res["CA"]
            for res in target_chain
            if res.id[0] == " " and "CA" in res
        ]
        if not ca_atoms:
            return {}

        ns = NeighborSearch(ca_atoms)
        nearby = ns.search(target_ca.get_coord(), radius, level="A")
        distances: Dict[int, float] = {}
        for atom in nearby:
            parent = atom.get_parent()
            if parent is None or parent.id[0] != " ":
                continue
            n_pos = int(parent.id[1])
            if n_pos == resolved_pos:
                continue
            dist = round(float(target_ca - atom), 2)
            if dist <= radius and (n_pos not in distances or dist < distances[n_pos]):
                distances[n_pos] = dist
        return distances
    except Exception as exc:
        logger.warning("Spatial neighbor lookup skipped for %s at %s: %s", pdb_path, resolved_pos, exc)
        return {}


def _collect_spatial_neighbors(
    gene: str,
    resolved_pos: int,
    wt_1: str,
    alt_1: str,
    pdb_path: Optional[str],
    catalogued_variants: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    """Tier 3 (display only): same-gene catalogued variants on residues with Cα <= 8 Å of resolved_pos."""
    neighbor_dists = _find_ca_neighbors_within_radius(pdb_path, resolved_pos)
    if not neighbor_dists:
        return []

    self_key = f"{gene.strip().upper()}:{wt_1}{resolved_pos}{alt_1}"
    out: Dict[str, Dict[str, Any]] = {}

    for item in catalogued_variants:
        if not isinstance(item, dict):
            continue
        parsed = _parse_missense(item.get("variant"))
        if not parsed:
            continue
        ow, opos, oa = parsed
        if opos not in neighbor_dists or opos == resolved_pos:
            continue
        vcode = f"{ow}{opos}{oa}"
        key = f"{gene.strip().upper()}:{vcode}"
        if key == self_key or key in out:
            continue
        dist = neighbor_dists[opos]
        cls = str(item.get("clinical_significance") or item.get("classification") or "not_found").strip() or "not_found"
        out[key] = {
            "gene": gene,
            "variant": vcode,
            "tier": "spatial_neighbor",
            "why": f"Cα {dist:.1f} Å from residue {resolved_pos} on WT structure",
            "distance_angstrom": dist,
            "their_classification": cls,
            "same_change_class": None,
            "_pos": opos,
        }

    rows = list(out.values())
    rows.sort(key=lambda r: (float(r["distance_angstrom"]), r["variant"]))
    return rows


def _dedupe_and_cap_tiers(
    gene: str,
    same_pos_rows: List[Dict[str, Any]],
    same_domain_rows: List[Dict[str, Any]],
    spatial_rows: List[Dict[str, Any]],
    *,
    cap: int = MAX_ROWS_PER_TIER,
) -> Tuple[List[Dict[str, Any]], Dict[str, int]]:
    """Dedupe across tiers preferring same_position > spatial_neighbor > same_domain,
    then cap each tier at `cap` rows and count omitted rows AFTER dedupe.
    """
    seen: set[str] = set()
    deduped: Dict[str, List[Dict[str, Any]]] = {
        "same_position": [],
        "spatial_neighbor": [],
        "same_domain": [],
    }

    # Precedence order: same_position > spatial_neighbor > same_domain
    for tier_name, raw_rows in (
        ("same_position", same_pos_rows),
        ("spatial_neighbor", spatial_rows),
        ("same_domain", same_domain_rows),
    ):
        for row in raw_rows:
            key = _canonical_variant_key(gene, row["variant"])
            if key in seen:
                continue
            seen.add(key)
            clean_row = {
                "gene": row["gene"],
                "variant": row["variant"],
                "tier": row["tier"],
                "why": row["why"],
                "distance_angstrom": row["distance_angstrom"],
                "their_classification": row["their_classification"],
                "same_change_class": row["same_change_class"],
            }
            deduped[tier_name].append(clean_row)

    omitted_counts: Dict[str, int] = {}
    kept_by_tier: Dict[str, List[Dict[str, Any]]] = {}
    for tier_name in _TIERS:
        rows = deduped[tier_name]
        kept_by_tier[tier_name] = rows[:cap]
        omitted_counts[tier_name] = max(0, len(rows) - cap)

    combined = (
        kept_by_tier["same_position"]
        + kept_by_tier["same_domain"]
        + kept_by_tier["spatial_neighbor"]
    )
    return combined, omitted_counts


def _empty_site_statement(
    gene: str,
    variant: str,
    physics_vector: Optional[Dict[str, Any]],
) -> str:
    """Build the strictly residue-only statement when all three related-variant searches are empty."""
    phys = physics_vector if isinstance(physics_vector, dict) else {}
    struct_wt = phys.get("structural_context_wt") if isinstance(phys.get("structural_context_wt"), dict) else {}
    exposure = struct_wt.get("exposure")
    sec_struct = struct_wt.get("secondary_structure")
    raw_ddg = phys.get("monomer_ddg")

    parts: List[str] = []
    if exposure:
        parts.append(f"exposure: {exposure}")
    if sec_struct:
        parts.append(f"secondary structure: {sec_struct}")
    if _is_number(raw_ddg):
        parts.append(f"ThermoMPNN monomer ΔΔG: {float(raw_ddg):+.2f} kcal/mol")

    if parts:
        site_desc = ", ".join(parts)
        return (
            f"No catalogued related variants were found for {gene} {variant}; "
            f"wild-type site context ({site_desc}) describes the residue and is not evidence "
            f"that this substitution is pathogenic."
        )
    return (
        f"No catalogued related variants or structural site metrics were found for {gene} {variant}; "
        f"available data describes the residue context only and is not evidence that this substitution is pathogenic."
    )


def _build_structural_computational_guess(
    gene: str,
    variant: str,
    clinical_context: Optional[Dict[str, Any]],
    physics_vector: Optional[Dict[str, Any]],
) -> Dict[str, Any]:
    """Guess 1: non-diagnostic lean from AlphaMissense plus an agreeing structural flag.

    Pathogenic requires AlphaMissense above 0.564 and either ThermoMPNN ΔΔG >= +1
    or a proline introduced in a helix. Benign requires AlphaMissense below 0.34
    and a ThermoMPNN score that is not destabilising. Site labels are quoted only.
    """
    ctx = clinical_context if isinstance(clinical_context, dict) else {}
    phys = physics_vector if isinstance(physics_vector, dict) else {}
    struct_wt = phys.get("structural_context_wt") if isinstance(phys.get("structural_context_wt"), dict) else {}
    audit = phys.get("stability_audit") if isinstance(phys.get("stability_audit"), dict) else {}

    am = ctx.get("alphamissense_sniper") or ctx.get("alphamissense")
    am_raw = am.get("score") if isinstance(am, dict) else None
    am_val = float(am_raw) if _is_number(am_raw) else None

    ddg_raw = phys.get("monomer_ddg")
    ddg_val = float(ddg_raw) if _is_number(ddg_raw) else None

    exposure = struct_wt.get("exposure")
    sec_struct = struct_wt.get("secondary_structure")
    strain = audit.get("backbone_strain")
    has_strain = bool(strain and str(strain).strip().lower() != "none")

    signals_used: List[str] = []
    am_dir: Optional[str] = None
    if am_val is not None:
        if am_val > ALPHAMISSENSE_PATHOGENIC_CUTOFF:
            am_dir = "pathogenic"
            signals_used.append(f"AlphaMissense {am_val:.3f} (> {ALPHAMISSENSE_PATHOGENIC_CUTOFF}, pathogenic)")
        elif am_val < ALPHAMISSENSE_BENIGN_CUTOFF:
            am_dir = "benign"
            signals_used.append(f"AlphaMissense {am_val:.3f} (< {ALPHAMISSENSE_BENIGN_CUTOFF}, benign)")
        else:
            signals_used.append(f"AlphaMissense {am_val:.3f} (ambiguous)")

    ddg_destabilising = False
    ddg_stabilising = False
    if ddg_val is not None:
        if ddg_val >= THERMOMPNN_DESTABILISING_CUTOFF:
            ddg_destabilising = True
            signals_used.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (destabilising)")
        elif ddg_val <= THERMOMPNN_STABILISING_CUTOFF:
            ddg_stabilising = True
            signals_used.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (stabilising)")
        else:
            signals_used.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (not destabilising)")

    site_bits: List[str] = []
    if exposure:
        site_bits.append(str(exposure))
    if sec_struct:
        site_bits.append(str(sec_struct))
    if has_strain:
        site_bits.append(str(strain))
    if site_bits:
        signals_used.append("WT site: " + ", ".join(site_bits))

    parsed_variant = _parse_missense(variant)
    introduces_helix_proline = bool(
        parsed_variant
        and parsed_variant[2] == "P"
        and sec_struct in HELICAL_STRUCTURES
    )
    structural_agrees = ddg_destabilising or introduces_helix_proline

    # Pathogenic only when AlphaMissense agrees with ThermoMPNN or a helix proline.
    # Benign only when AlphaMissense is benign and ThermoMPNN is not destabilising.
    # AlphaMissense alone, ThermoMPNN alone, and site labels alone abstain.
    # Separate voting drivers from any non-agreeing score in both the sentence and chips.
    voting_signals: List[str] = []
    disagreeing_signals: List[str] = []

    if am_dir == "pathogenic" and structural_agrees:
        lean = "lean_pathogenic"
        drivers: List[str] = [f"AlphaMissense {am_val:.3f} (pathogenic)"]
        voting_signals.append(f"AlphaMissense {am_val:.3f} (> {ALPHAMISSENSE_PATHOGENIC_CUTOFF}, pathogenic)")
        if ddg_destabilising:
            drivers.append(f"destabilising ThermoMPNN ΔΔG ({ddg_val:+.2f} kcal/mol)")
            voting_signals.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (destabilising)")
        if introduces_helix_proline:
            sec_lower = str(sec_struct).lower()
            article = "an" if sec_lower[:1] in {"a", "e", "i", "o", "u"} else "a"
            drivers.append(f"proline introduced in {article} {sec_lower}")
            voting_signals.append(f"Proline in {sec_lower}")

        caveat = ""
        if ddg_val is not None and not ddg_destabilising:
            ddg_label = "stabilising" if ddg_stabilising else "not destabilising"
            caveat = f", although ThermoMPNN ΔΔG ({ddg_val:+.2f} kcal/mol, {ddg_label}) does not agree"
            disagreeing_signals.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol ({ddg_label} · does not agree)")

        statement = (
            f"Based on {', '.join(drivers)}, {gene} {variant} "
            f"leans pathogenic as a non-diagnostic hypothesis{caveat}."
        )
    elif am_dir == "benign" and ddg_destabilising:
        lean = "abstain"
        disagreeing_signals = [
            f"AlphaMissense {am_val:.3f} (< {ALPHAMISSENSE_BENIGN_CUTOFF}, benign)",
            f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (destabilising)",
        ]
        statement = (
            f"Structure and computational signals for {gene} {variant} disagree "
            f"(AlphaMissense {am_val:.3f} is benign while ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol is destabilising); "
            f"this guess abstains."
        )
    elif am_dir == "benign":
        lean = "lean_benign"
        drivers = [f"AlphaMissense {am_val:.3f} (benign)"]
        voting_signals.append(f"AlphaMissense {am_val:.3f} (< {ALPHAMISSENSE_BENIGN_CUTOFF}, benign)")
        if ddg_stabilising:
            drivers.append(f"stabilising ThermoMPNN ΔΔG ({ddg_val:+.2f} kcal/mol)")
            voting_signals.append(f"ThermoMPNN ΔΔG {ddg_val:+.2f} kcal/mol (stabilising)")

        caveat = ""
        if introduces_helix_proline:
            sec_lower = str(sec_struct).lower()
            article = "an" if sec_lower[:1] in {"a", "e", "i", "o", "u"} else "a"
            caveat = f", although introducing proline in {article} {sec_lower} does not agree"
            disagreeing_signals.append(f"Proline in {sec_lower} (does not agree)")

        statement = (
            f"Based on {' and '.join(drivers)}, {gene} {variant} "
            f"leans benign as a non-diagnostic hypothesis{caveat}."
        )
    else:
        lean = "abstain"
        disagreeing_signals = signals_used
        if am_val is None:
            if signals_used:
                detail = "; ".join(signals_used)
                statement = (
                    f"AlphaMissense is unavailable for {gene} {variant}; without an AlphaMissense score, "
                    f"structural signals alone ({detail}) do not set a lean, so this guess abstains."
                )
            else:
                statement = (
                    f"AlphaMissense and structural signals are unavailable for {gene} {variant}; "
                    f"this guess abstains."
                )
        elif am_dir == "pathogenic":
            statement = (
                f"AlphaMissense ({am_val:.3f}) is pathogenic for {gene} {variant}, but neither "
                f"destabilising ThermoMPNN ΔΔG nor a helix proline agrees; this guess abstains."
            )
        else:
            statement = (
                f"AlphaMissense ({am_val:.3f}) is in the ambiguous range (0.34–0.564) for {gene} {variant}; "
                f"structural signals alone do not set a lean, so this guess abstains."
            )

    return {
        "lean": lean,
        "signals_used": voting_signals,
        "disagreeing_signals": disagreeing_signals,
        "statement": statement,
    }


def _build_closest_known_variant_guess(
    gene: str,
    variant: str,
    same_pos_rows: List[Dict[str, Any]],
    spatial_rows: List[Dict[str, Any]],
) -> Dict[str, Any]:
    """Guess 2: pick one known reference variant in strict order:
      1. Another substitution at the same residue with a pathogenic or benign label
         (preferring same_change_class=True when multiple exist).
      2. Otherwise the catalogued variant within 8 Å Cα with a pathogenic or benign
         label and the smallest distance.
      3. Otherwise abstain. Same-domain variants never become Guess 2, and VUS/Conflicting
         rows are not known references.
    """
    # Step 1: Same-position rows with a known pathogenic or benign label
    classified_same_pos = [
        (r, _classification_polarity(r.get("their_classification")))
        for r in same_pos_rows
        if _classification_polarity(r.get("their_classification")) in {"pathogenic", "benign"}
    ]
    if classified_same_pos:
        same_class_pool = [pair for pair in classified_same_pos if pair[0].get("same_change_class") is True]
        pool = same_class_pool if same_class_pool else classified_same_pos
        path_pool = [r for r, pol in pool if pol == "pathogenic"]
        benign_pool = [r for r, pol in pool if pol == "benign"]

        if path_pool and benign_pool:
            p0, b0 = path_pool[0], benign_pool[0]
            return {
                "lean": "abstain",
                "reference_variant": None,
                "reference_classification": None,
                "tier": "same_position",
                "distance_angstrom": None,
                "same_change_class": bool(same_class_pool),
                "statement": (
                    f"Closest known variant guess for {gene} {variant} abstains because same-position "
                    f"variants {gene} {p0['variant']} ({p0['their_classification']}) and "
                    f"{gene} {b0['variant']} ({b0['their_classification']}) disagree."
                ),
            }

        ref = path_pool[0] if path_pool else benign_pool[0]
        lean = "lean_pathogenic" if path_pool else "lean_benign"
        lean_word = "pathogenic" if path_pool else "benign"
        return {
            "lean": lean,
            "reference_variant": ref["variant"],
            "reference_classification": ref["their_classification"],
            "tier": "same_position",
            "distance_angstrom": None,
            "same_change_class": ref.get("same_change_class"),
            "statement": (
                f"Closest known variant is {gene} {ref['variant']} ({ref['their_classification']}) "
                f"at the same position, so {gene} {variant} leans {lean_word} as a related-variant hypothesis."
            ),
        }

    # Step 2: Closest <= 8 Å spatial neighbor with a known pathogenic or benign label
    classified_spatial = [
        (r, _classification_polarity(r.get("their_classification")))
        for r in spatial_rows
        if _classification_polarity(r.get("their_classification")) in {"pathogenic", "benign"}
        and _is_number(r.get("distance_angstrom"))
    ]
    if classified_spatial:
        min_dist = min(float(r["distance_angstrom"]) for r, _ in classified_spatial)
        closest_tied = [
            (r, pol) for r, pol in classified_spatial
            if abs(float(r["distance_angstrom"]) - min_dist) < 1e-6
        ]
        path_tied = [r for r, pol in closest_tied if pol == "pathogenic"]
        benign_tied = [r for r, pol in closest_tied if pol == "benign"]

        if path_tied and benign_tied:
            p0, b0 = path_tied[0], benign_tied[0]
            return {
                "lean": "abstain",
                "reference_variant": None,
                "reference_classification": None,
                "tier": "spatial_neighbor",
                "distance_angstrom": round(min_dist, 2),
                "same_change_class": None,
                "statement": (
                    f"Closest known variant guess for {gene} {variant} abstains because equidistant "
                    f"spatial neighbors at {min_dist:.1f} Å Cα, {gene} {p0['variant']} ({p0['their_classification']}) "
                    f"and {gene} {b0['variant']} ({b0['their_classification']}), disagree."
                ),
            }

        ref = path_tied[0] if path_tied else benign_tied[0]
        lean = "lean_pathogenic" if path_tied else "lean_benign"
        lean_word = "pathogenic" if path_tied else "benign"
        dist = float(ref["distance_angstrom"])
        return {
            "lean": lean,
            "reference_variant": ref["variant"],
            "reference_classification": ref["their_classification"],
            "tier": "spatial_neighbor",
            "distance_angstrom": round(dist, 2),
            "same_change_class": None,
            "statement": (
                f"Closest known variant is {gene} {ref['variant']} ({ref['their_classification']}) "
                f"at {dist:.1f} Å Cα on the wild-type structure, so {gene} {variant} leans {lean_word} "
                f"as a related-variant hypothesis."
            ),
        }

    # Step 3: Neither exists -> abstain (same-domain variants never become Guess 2)
    return {
        "lean": "abstain",
        "reference_variant": None,
        "reference_classification": None,
        "tier": None,
        "distance_angstrom": None,
        "same_change_class": None,
        "statement": (
            f"No known pathogenic or benign variant was found at the same position or within 8 Å Cα "
            f"of {gene} {variant}; closest-variant guess abstains."
        ),
    }


def build_evidence_lean(
    *,
    gene: str,
    variant: str,
    clinical_context: Optional[Dict[str, Any]],
    physics_vector: Optional[Dict[str, Any]],
    corpus_chunks: Optional[List[Dict[str, Any]]],
    pdb_path: Optional[str] = None,
    clinvar_same_pos_records: Optional[List[Dict[str, Any]]] = None,
) -> Optional[Dict[str, Any]]:
    """Build the deterministic `evidence_lean` object for a true blank variant.

    Returns ``None`` if the variant is not a true blank variant (including when
    ``corpus_chunks is None`` or when an exact ClinVar/UniProt record exists).
    """
    if not is_true_blank_variant(variant, clinical_context, corpus_chunks):
        return None

    parsed = _parse_missense(variant)
    if not parsed:
        return None
    wt_1, parsed_pos, alt_1 = parsed
    resolved_pos = resolve_target_residue_index(variant, physics_vector) or parsed_pos

    phys = physics_vector if isinstance(physics_vector, dict) else {}
    struct_wt = phys.get("structural_context_wt") if isinstance(phys.get("structural_context_wt"), dict) else {}
    secondary_structure = struct_wt.get("secondary_structure")

    summary = _get_uniprot_summary(clinical_context)
    catalogued_variants = summary["catalogued_variants"]
    domains_regions = summary["domains_regions"]

    # 3-tier same-gene collection
    same_pos_rows = _collect_same_position(
        gene=gene,
        resolved_pos=resolved_pos,
        wt_1=wt_1,
        alt_1=alt_1,
        secondary_structure=secondary_structure,
        catalogued_variants=catalogued_variants,
        clinvar_same_pos_records=clinvar_same_pos_records,
    )
    same_domain_rows = _collect_same_domain(
        gene=gene,
        resolved_pos=resolved_pos,
        wt_1=wt_1,
        alt_1=alt_1,
        domains_regions=domains_regions,
        catalogued_variants=catalogued_variants,
        sequence_length=summary.get("sequence_length"),
    )
    spatial_rows = _collect_spatial_neighbors(
        gene=gene,
        resolved_pos=resolved_pos,
        wt_1=wt_1,
        alt_1=alt_1,
        pdb_path=pdb_path,
        catalogued_variants=catalogued_variants,
    )

    related_variants, omitted_counts = _dedupe_and_cap_tiers(
        gene,
        same_pos_rows,
        same_domain_rows,
        spatial_rows,
    )

    # ── Deterministic Lean Rule ──────────────────────────────────────────────
    # 1. Default: abstain, basis none
    lean = "abstain"
    basis = "none"
    clinical_record = "not_found"

    # 2. AlphaMissense computational basis (alone still leaves lean = "abstain")
    ctx = clinical_context if isinstance(clinical_context, dict) else {}
    am = ctx.get("alphamissense_sniper") or ctx.get("alphamissense")
    am_score = am.get("score") if isinstance(am, dict) else None
    if _is_number(am_score):
        am_val = float(am_score)
        if am_val > ALPHAMISSENSE_PATHOGENIC_CUTOFF or am_val < ALPHAMISSENSE_BENIGN_CUTOFF:
            basis = "computational"

    # 3. Same-position rule (only tier that can move lean)
    path_matches = [
        r for r in same_pos_rows
        if r.get("same_change_class") is True
        and _classification_polarity(r.get("their_classification")) == "pathogenic"
    ]
    benign_matches = [
        r for r in same_pos_rows
        if r.get("same_change_class") is True
        and _classification_polarity(r.get("their_classification")) == "benign"
    ]

    if path_matches and benign_matches:
        lean = "abstain"
        basis = "related_substitution"
        p_var = path_matches[0]["variant"]
        b_var = benign_matches[0]["variant"]
        statement = (
            f"{gene} {variant} has no clinical record and abstains because same-position "
            f"same-class substitutions {gene} {p_var} ({path_matches[0]['their_classification']}) "
            f"and {gene} {b_var} ({benign_matches[0]['their_classification']}) disagree."
        )
    elif path_matches:
        lean = "lean_pathogenic"
        basis = "related_substitution"
        p_var = path_matches[0]["variant"]
        statement = (
            f"{gene} {variant} has no clinical record, but leans pathogenic as a related-substitution "
            f"hypothesis based on same-position same-class substitution {gene} {p_var} "
            f"({path_matches[0]['their_classification']})."
        )
    elif benign_matches:
        lean = "lean_benign"
        basis = "related_substitution"
        b_var = benign_matches[0]["variant"]
        statement = (
            f"{gene} {variant} has no clinical record, but leans benign as a related-substitution "
            f"hypothesis based on same-position same-class substitution {gene} {b_var} "
            f"({benign_matches[0]['their_classification']})."
        )
    elif not related_variants:
        # 5. All three searches empty
        statement = _empty_site_statement(gene, variant, physics_vector)
    else:
        # 4. Domain / spatial / non-matching same-position hits only -> abstain
        statement = (
            f"{gene} {variant} has no clinical record and abstains because no same-position "
            f"substitution with a matching physical change class and pathogenic or benign "
            f"classification was found."
        )

    structural_computational_guess = _build_structural_computational_guess(
        gene=gene,
        variant=variant,
        clinical_context=clinical_context,
        physics_vector=physics_vector,
    )
    closest_known_variant_guess = _build_closest_known_variant_guess(
        gene=gene,
        variant=variant,
        same_pos_rows=same_pos_rows,
        spatial_rows=spatial_rows,
    )

    return {
        "lean": lean,
        "basis": basis,
        "clinical_record": clinical_record,
        "statement": statement,
        "structural_computational_guess": structural_computational_guess,
        "closest_known_variant_guess": closest_known_variant_guess,
        "related_variants": related_variants,
        "omitted_counts": omitted_counts,
    }

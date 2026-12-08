"""
Assemble Payload Module

Processes ranked evidence chunks from vector_engine and constructs
a structured, machine-readable JSON payload for downstream LLM consumption.

Key responsibilities:
- Threshold filtering (confidence gate)
- Deduplication (max 1-2 chunks per PMID)
- Deterministic sorting (by score, descending)
- Modular confidence_matrix construction (per-engine granular status)
- Global status derivation via the confidence matrix logic gate
- Structured JSON output with LLM system-prompt directive when applicable

───────────────────────────────────────────────────
  CONFIDENCE MATRIX SCHEMA
───────────────────────────────────────────────────
  confidence_matrix: {
    physics_engine:    "HEURISTIC" | "ERROR"
    literature_rag:    "SUCCESS" | "NULL_RESULTS" | "TIMEOUT_ERROR"
    clinical_context:  "HIGH" | "PARTIAL" | "UNAVAILABLE"
  }

───────────────────────────────────────────────────
  GLOBAL STATUS VALUES
───────────────────────────────────────────────────
  SUCCESS                  ≥1 RAG hit above threshold
  LOW_CONFIDENCE           some RAG hits, none above threshold
  STRUCTURAL_DISCOVERY_VUS physics HEURISTIC + clinical HIGH/PARTIAL
                           + RAG NULL_RESULTS or TIMEOUT_ERROR
                           (strong structural math, zero literature)
  PREDICTED_PATHOGENIC_VUS zero evidence + severe physics violation
                           (legacy code-path, kept for compatibility)
"""

import hashlib
import json
import os
import re
from typing import List, Dict, Any, Optional, Tuple

_SAFE_GENE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]{0,31}$")
_SAFE_VARIANT_RE = re.compile(r"^[A-Za-z0-9._*+-]{1,64}$")


def canonical_target_id(gene: str, variant: str) -> str:
    """Validate (gene, variant) and return a collision-free, filesystem-safe target ID."""
    g = str(gene or "").strip()
    v = str(variant or "").strip()
    if (
        not _SAFE_GENE_RE.match(g)
        or not _SAFE_VARIANT_RE.match(v)
        or ".." in g
        or ".." in v
    ):
        raise ValueError(
            f"Invalid gene or variant identifier for filesystem path: gene={gene!r}, variant={variant!r}"
        )
    pair_hash = hashlib.sha256(json.dumps([g, v]).encode("utf-8")).hexdigest()[:12]
    return f"{g}_{v}_{pair_hash}"


# ── General configuration ──────────────────────────────────────────────────────
PROJECT_ROOT           = os.path.dirname(os.path.abspath(__file__))
DATA_DIR               = os.path.join(PROJECT_ROOT, "data")
CONFIDENCE_THRESHOLD   = 0.7
MAX_CHUNKS_PER_PMID    = 1
OUTPUT_PATH            = os.path.join(DATA_DIR, "context_payload.json")

# ── Confidence-matrix value constants ─────────────────────────────────────────
# physics_engine
CM_PHYSICS_HEURISTIC = "HEURISTIC"
CM_PHYSICS_ERROR   = "ERROR"

# literature_rag
CM_RAG_SUCCESS     = "SUCCESS"
CM_RAG_NULL        = "NULL_RESULTS"
CM_RAG_TIMEOUT     = "TIMEOUT_ERROR"

# clinical_context
CM_CLINICAL_HIGH   = "HIGH"
CM_CLINICAL_PARTIAL= "PARTIAL"
CM_CLINICAL_UNAVAIL= "UNAVAILABLE"

# ── LLM system-prompt directive injected when status = STRUCTURAL_DISCOVERY_VUS ──
STRUCTURAL_DISCOVERY_VUS_DIRECTIVE = (
    "SYSTEM DIRECTIVE — STRUCTURAL_DISCOVERY_VUS: "
    "The variant below has no peer-reviewed clinical literature. "
    "A stability claim is allowed only from a ThermoMPNN monomer folding ΔΔG, "
    "with positive meaning destabilizing. Residue-table differences such as ΔV, "
    "Δ hydrophobicity, and Δ charge describe the amino-acid change. They are not "
    "a measured effect and are not a clinical classification. "
    "Treat the absence of clinical literature as a discovery gap, not as evidence "
    "of benignity. State the ThermoMPNN value when it is present, acknowledge the "
    "literature gap, and recommend experimental validation "
    "(ThT aggregation assay, CD spectroscopy, or a cellular toxicity model)."
)

# Labels on site_description. The values are copied for the model to read.
# They are not a folding effect and do not set pathogenic or benign.
WT_MEASUREMENT_LABEL = "wild-type measurement"
AMINO_ACID_TABLE_LABEL = "amino-acid table lookup"
SITE_DESCRIPTION_NOTE = (
    "These values are not a measured folding effect and not proof of pathogenicity."
)


# ──────────────────────────────────────────────────────────────────────────────
#  Internal helpers
# ──────────────────────────────────────────────────────────────────────────────

def _safe_float(val, default: float = 0.0) -> float:
    """Safely coerce a JSON value to float."""
    if val is None:
        return default
    try:
        return float(val)
    except (ValueError, TypeError):
        return default


def _is_number(value: Any) -> bool:
    """True for int and float. Bool is excluded because it subclasses int."""
    return isinstance(value, (int, float)) and not isinstance(value, bool)


# ──────────────────────────────────────────────────────────────────────────────
#  Confidence matrix builder
# ──────────────────────────────────────────────────────────────────────────────

def build_confidence_matrix(
    physics_vector:   Optional[Dict[str, Any]],
    rag_status:       str,
    clinical_context: Optional[Dict[str, Any]],
) -> Dict[str, str]:
    """
    Construct the per-engine confidence_matrix object.

    Args:
        physics_vector:
            Dict loaded from ``*_physics.json``.  If None or empty the engine
            is marked ERROR (BioPython analysis did not complete).
        rag_status:
            One of CM_RAG_SUCCESS / CM_RAG_NULL / CM_RAG_TIMEOUT.  Callers
            are expected to derive this from their retrieval outcome.
        clinical_context:
            Dict loaded from ``*_context.json`` (fetch_context output).
            The matrix inspects for ClinVar or AlphaMissense keys to decide
            between HIGH / PARTIAL / UNAVAILABLE.

    Returns:
        Dict with keys: physics_engine, literature_rag, clinical_context
    """
    # ── physics_engine ────────────────────────────────────────────────────────
    physics_ok = bool(physics_vector and physics_vector.get("deltas"))
    # Current analysis compares amino-acid property tables against a WT
    # AlphaFold model; it does not generate or relax a mutant structure.
    # Therefore this is a heuristic signal, never a validated/high-confidence
    # physical simulation result.
    physics_val = CM_PHYSICS_HEURISTIC if physics_ok else CM_PHYSICS_ERROR

    # ── literature_rag ───────────────────────────────────────────────────────
    # Accept the caller-supplied value; validate it falls in the known set.
    known_rag = {CM_RAG_SUCCESS, CM_RAG_NULL, CM_RAG_TIMEOUT}
    rag_val = rag_status if rag_status in known_rag else CM_RAG_NULL

    # ── clinical_context ─────────────────────────────────────────────────────
    # HIGH   → Exact-variant ClinVar, exact-variant curated UniProt (LP/P or LB/B),
    #          OR AlphaMissense data present
    # PARTIAL → one source present but incomplete (or gene-level coverage only)
    # UNAVAILABLE → no clinical data
    clinical_val = CM_CLINICAL_UNAVAIL
    rich_sources = 0
    any_source = 0
    has_gene_level = False
    if clinical_context:
        clinvar         = clinical_context.get("clinvar") or {}
        has_exact_clinvar = bool(
            isinstance(clinvar, dict) and clinvar.get("variant_match") is True
        )
        has_clinvar     = has_exact_clinvar
        uniprot_var     = clinical_context.get("uniprot_variant") or {}
        has_exact_uniprot = bool(
            isinstance(uniprot_var, dict)
            and uniprot_var.get("variant_match") is True
            and str(uniprot_var.get("scope", "exact_variant")).lower() == "exact_variant"
            and str(uniprot_var.get("classification") or "").strip().upper() in {"LP/P", "LB/B"}
        )
        has_alphamiss   = bool(
            clinical_context.get("alphamissense")
            or clinical_context.get("alphamissense_sniper")
        )
        has_dbsnp       = bool(clinical_context.get("dbsnp"))
        has_clingen     = bool(
            clinical_context.get("clingen")
            or clinical_context.get("clingenreg")
        )

        rich_sources = sum([has_clinvar, has_exact_uniprot, has_alphamiss])
        any_source   = sum([has_clinvar, has_exact_uniprot, has_alphamiss, has_dbsnp, has_clingen])

        has_gene_level = bool(
            isinstance(clinvar, dict) and clinvar.get("scope") == "gene_level"
        )

        if rich_sources >= 1:
            clinical_val = CM_CLINICAL_HIGH
        elif any_source >= 1 or has_gene_level:
            clinical_val = CM_CLINICAL_PARTIAL

    has_monomer_ddg = bool(
        isinstance(physics_vector, dict) and _is_number(physics_vector.get("monomer_ddg"))
    )
    if has_monomer_ddg:
        thermompnn_val = "SCORED"
    elif isinstance(physics_vector, dict) and physics_vector.get("thermompnn_status"):
        thermompnn_val = str(physics_vector["thermompnn_status"]).upper()
    else:
        thermompnn_val = "UNAVAILABLE"

    return {
        "physics_engine":   physics_val,
        "thermompnn_status": thermompnn_val,
        "literature_rag":   rag_val,
        "clinical_context": clinical_val,
        "clinical_context_scope": (
            "EXACT_VARIANT" if rich_sources >= 1 else
            "GENE_LEVEL" if (any_source >= 1 or has_gene_level) else
            "UNAVAILABLE"
        ),
        "physics_evidence_scope": (
            "SITE_PROPERTY_HEURISTIC" if physics_ok else "UNAVAILABLE"
        ),
    }


# ──────────────────────────────────────────────────────────────────────────────
#  Global status logic gate
# ──────────────────────────────────────────────────────────────────────────────

def derive_global_status(
    confidence_matrix: Dict[str, str],
    has_evidence:      bool,
    low_confidence:    bool,
    physics_vector:    Optional[Dict[str, Any]] = None,
) -> str:
    """
    Apply the confidence matrix logic gate to determine the global status string.

    Priority (highest → lowest):
      1. STRUCTURAL_DISCOVERY_VUS
           physics HEURISTIC  AND  clinical HIGH or PARTIAL
           AND  RAG is NULL_RESULTS or TIMEOUT_ERROR
      2. SUCCESS
           has_evidence AND NOT low_confidence
      3. LOW_CONFIDENCE
           has_evidence but none above threshold  (RAG retrieved but weak)
      4. PREDICTED_PATHOGENIC_VUS  (legacy path when physics is severe but
           evidence is absent and clinical_context is UNAVAILABLE)
      5. LOW_CONFIDENCE  (catch-all)

    Args:
        confidence_matrix: Output of build_confidence_matrix().
        has_evidence:      True if the evidence array is non-empty.
        low_confidence:    True if no evidence chunk cleared the score threshold.
        physics_vector:    Needed only for the PREDICTED_PATHOGENIC_VUS legacy check.

    Returns:
        Global status string.
    """
    pe  = confidence_matrix["physics_engine"]
    rag = confidence_matrix["literature_rag"]
    cc  = confidence_matrix["clinical_context"]

    # ── Rule 1: STRUCTURAL_DISCOVERY_VUS ──────────────────────────────────────
    rag_absent = rag in {CM_RAG_NULL, CM_RAG_TIMEOUT}
    clinical_good = cc in {CM_CLINICAL_HIGH, CM_CLINICAL_PARTIAL}

    if pe == CM_PHYSICS_HEURISTIC and rag_absent and clinical_good:
        return "STRUCTURAL_DISCOVERY_VUS"

    # ── Rule 2: SUCCESS ───────────────────────────────────────────────────────
    if has_evidence and not low_confidence:
        return "SUCCESS"

    # ── Rule 3: LOW_CONFIDENCE (RAG retrieved something but score too low) ────
    if has_evidence and low_confidence:
        return "LOW_CONFIDENCE"

    # ── Rule 4: PREDICTED_PATHOGENIC_VUS (legacy: no literature at all,
    #            no useful clinical data, but strong physics) ──────────────────
    if not has_evidence and physics_vector and cc == CM_CLINICAL_UNAVAIL:
        is_severe, _, _ = evaluate_physics_severity(physics_vector)
        if is_severe:
            return "PREDICTED_PATHOGENIC_VUS"

    # ── Rule 5: catch-all ─────────────────────────────────────────────────────
    return "LOW_CONFIDENCE"


# ──────────────────────────────────────────────────────────────────────────────
#  Physics severity evaluator
# ──────────────────────────────────────────────────────────────────────────────

def evaluate_physics_severity(
    physics_vector: Dict[str, Any],
) -> Tuple[bool, List[str], int]:
    """Severe only for a ThermoMPNN monomer ΔΔG of at least +1 kcal/mol.

    Positive is destabilizing, the S669 sign. Volume, hydrophobicity, charge,
    and backbone-strain labels are residue-table or wild-type descriptions.
    They are not violations: the summed table score does not track experimental
    folding ΔΔG.
    """
    raw = physics_vector.get("monomer_ddg")
    if raw is None:
        return False, [], 0
    try:
        ddg = float(raw)
    except (TypeError, ValueError):
        return False, [], 0
    if ddg < 1.0:
        return False, [], 0
    violation = (
        f"ThermoMPNN monomer folding ΔΔG={ddg:+.2f} kcal/mol "
        "(positive is destabilizing; threshold >= +1.00)"
    )
    return True, [violation], 1


def build_site_description(physics_vector: Dict[str, Any]) -> Dict[str, Any]:
    """Label the site numbers the model is allowed to read.

    Wild-type exposure, SASA, secondary structure, and pLDDT come from
    ``structural_context_wt``. Volume, hydrophobicity, and charge at pH 7.4
    come from ``deltas``. ``delta_aggregation`` is copied only when the
    physics dict holds a number. Mutant SASA, mutant pLDDT, salt bridges,
    hydrogen bonds, and interface contacts are left out: a null mutant
    structure is not a structural change.

    Each present value is ``{"value", "label"}``. The top-level note states
    that these values are not a measured folding effect and not proof of
    pathogenicity. This function does not decide severity.
    """
    context = physics_vector.get("structural_context_wt")
    deltas = physics_vector.get("deltas")
    if not isinstance(context, dict):
        context = {}
    if not isinstance(deltas, dict):
        deltas = {}

    description: Dict[str, Any] = {"note": SITE_DESCRIPTION_NOTE}
    for field in ("exposure", "sasa", "secondary_structure", "plddt_confidence"):
        if field in context and context[field] is not None:
            description[field] = {
                "value": context[field],
                "label": WT_MEASUREMENT_LABEL,
            }
    # delta_charge is the amino-acid table difference at pH 7.4.
    for field in ("delta_volume", "delta_hydrophobicity", "delta_charge"):
        if field in deltas and deltas[field] is not None:
            description[field] = {
                "value": deltas[field],
                "label": AMINO_ACID_TABLE_LABEL,
            }
    if "delta_aggregation" in physics_vector and _is_number(physics_vector["delta_aggregation"]):
        description["delta_aggregation"] = {
            "value": physics_vector["delta_aggregation"],
            "label": AMINO_ACID_TABLE_LABEL,
        }
    return description


# ──────────────────────────────────────────────────────────────────────────────
#  Note / directive builders
# ──────────────────────────────────────────────────────────────────────────────

def build_vus_note(
    physics_vector: Dict[str, Any],
    violations:     List[str],
    status:         str = "PREDICTED_PATHOGENIC_VUS",
) -> str:
    """
    Build the human-readable ``note`` field appended to VUS-class payloads.
    Works for both STRUCTURAL_DISCOVERY_VUS and PREDICTED_PATHOGENIC_VUS.
    """
    variant = physics_vector.get("variant", "Unknown variant")
    comp    = physics_vector.get("comparison_view", {})
    wt_res  = comp.get("residue", {}).get("wt", "?")
    mut_res = comp.get("residue", {}).get("mut", "?")
    ctx     = physics_vector.get("structural_context_wt", {})
    sec     = ctx.get("secondary_structure", "unknown region")
    plddt   = _safe_float(ctx.get("plddt_confidence"), 100.0)

    if plddt < 50:
        plddt_note = (
            f" The AlphaFold confidence score for this site is low (pLDDT={plddt:.1f}), "
            "indicating the residue sits within an intrinsically disordered region "
            "where mutations are often functionally consequential."
        )
    elif plddt < 70:
        plddt_note = (
            f" The site has moderate AlphaFold confidence (pLDDT={plddt:.1f}), "
            "consistent with a structurally dynamic region."
        )
    else:
        plddt_note = ""

    raw_ddg = physics_vector.get("monomer_ddg")
    if raw_ddg is None:
        ddg_note = ""
    else:
        ddg_note = (
            f" ThermoMPNN predicts a monomer folding ΔΔG of {float(raw_ddg):+.2f} kcal/mol"
            " (positive is destabilizing)."
        )

    bullet_str = ("\n  • " + "\n  • ".join(violations)) if violations else ""

    if status == "STRUCTURAL_DISCOVERY_VUS":
        intro = (
            f"Variant {variant} ({wt_res}→{mut_res}) has no retrievable peer-reviewed "
            f"literature in indexed databases (Europe PMC / PubMed), but ClinVar / "
            f"AlphaMissense clinical data was successfully cross-referenced. "
        )
        classification = (
            "The deterministic structural model classifies this as a "
            "STRUCTURAL_DISCOVERY_VUS — a variant with a strong predicted "
            "pathogenic structural signal that currently lacks peer-reviewed literature "
            "confirmation (a discovery gap, not a computational failure)."
        )
    else:
        intro = (
            f"No peer-reviewed literature or clinical database records were retrieved "
            f"for {variant} ({wt_res}→{mut_res}). "
        )
        classification = (
            "This evidence-free structural signal warrants classification as a "
            "Variant of Uncertain Significance with Predicted Pathogenic Impact "
            "(PREDICTED_PATHOGENIC_VUS)."
        )

    note = (
        f"{intro}"
        f"The computational structural analysis identifies {len(violations)} severe "
        f"biophysical violation(s) at a {sec} site:{bullet_str}. "
        f"{classification}{plddt_note}{ddg_note} "
        f"Independent experimental validation (e.g., ThT aggregation assay, "
        f"CD spectroscopy, or cellular toxicity study) is strongly recommended "
        f"before clinical interpretation."
    )
    return note


# ──────────────────────────────────────────────────────────────────────────────
#  RAG filtering helpers (unchanged)
# ──────────────────────────────────────────────────────────────────────────────

def filter_by_threshold(
    results:   List[Dict[str, Any]],
    threshold: float = CONFIDENCE_THRESHOLD,
) -> Tuple[List[Dict[str, Any]], bool]:
    """
    Apply confidence threshold filtering.

    Returns:
        (filtered_results, low_confidence_flag)
    """
    if not results:
        return [], True

    passed = [r for r in results if r.get("rerank_score", 0) >= threshold]
    if passed:
        return passed, False

    return [], True   # no chunks met confidence threshold


def deduplicate_by_pmid(
    results:     List[Dict[str, Any]],
    max_per_pmid: int = MAX_CHUNKS_PER_PMID,
) -> List[Dict[str, Any]]:
    """Keep only the best available chunk per paper for source-diverse evidence.

    Keys by PMID when present, falling back to normalized title when PMID is
    missing. Records lacking both PMID and title are not collapsed together
    under a shared ``None`` key.
    """
    if max_per_pmid <= 0:
        return []

    counts: Dict[str, int] = {}
    out: List[Dict[str, Any]] = []
    for r in results:
        pmid = str(r.get("pmid") or "").strip()
        if pmid:
            key: Optional[str] = f"pmid:{pmid}"
        else:
            norm_title = " ".join(str(r.get("title") or "").casefold().split())
            key = f"title:{norm_title}" if norm_title else None

        if key is None:
            out.append(r)
            continue

        counts.setdefault(key, 0)
        if counts[key] < max_per_pmid:
            out.append(r)
            counts[key] += 1
    return out


def sort_by_score(
    results:    List[Dict[str, Any]],
    descending: bool = True,
) -> List[Dict[str, Any]]:
    """Sort deterministically by rerank_score."""
    return sorted(results, key=lambda x: x.get("rerank_score", 0), reverse=descending)


def construct_evidence_item(result: Dict[str, Any]) -> Dict[str, Any]:
    """Flatten a ranked result into a clean evidence dict."""
    return {
        "text":  result.get("chunk", ""),
        "pmid":  result.get("pmid", ""),
        "title": result.get("title", ""),
        "score": result.get("rerank_score", 0.0),
        "score_type": "raw_cross_encoder_score",
    }


# ──────────────────────────────────────────────────────────────────────────────
#  Primary assembler
# ──────────────────────────────────────────────────────────────────────────────

def assemble_payload(
    query:             str,
    ranked_results:    List[Dict[str, Any]],
    confidence_threshold: float = CONFIDENCE_THRESHOLD,
    physics_vector:    Optional[Dict[str, Any]] = None,
    rag_status:        str  = CM_RAG_NULL,
    clinical_context:  Optional[Dict[str, Any]] = None,
    gene:              Optional[str] = None,
    variant:           Optional[str] = None,
    pdb_path:          Optional[str] = None,
    corpus_chunks:     Optional[List[Dict[str, Any]]] = None,
    clinvar_same_pos_records: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """
    Orchestrate the assembly of a structured JSON payload.

    Process:
    1. RAG threshold filtering → deduplication → sorting
    2. Build confidence_matrix (per-engine granular status)
    3. Derive global status via the confidence matrix logic gate
    4. Attach directives / notes for VUS-class results

    Args:
        query:                Original search query string.
        ranked_results:       Top-K ranked chunks from vector_engine.
        confidence_threshold: Minimum rerank_score threshold (default 0.7).
        physics_vector:       Dict from ``*_physics.json``; enables VUS promotion.
        rag_status:           One of CM_RAG_SUCCESS / CM_RAG_NULL / CM_RAG_TIMEOUT.
                              Callers derive this from the retrieval outcome.
        clinical_context:     Dict from ``*_context.json``; used to populate the
                              clinical_context cell of the confidence_matrix.

    Returns:
        Structured payload dict.  Always contains:
          status, confidence_matrix, query, evidence
        When physics_vector is a dict, also contains site_description.
        The key is omitted when there is no physics dict.
        VUS-class results additionally contain:
          note, physics_violations, llm_directive (STRUCTURAL_DISCOVERY_VUS only)
    """
    # ── Step 1: RAG processing ────────────────────────────────────────────────
    filtered, low_confidence = filter_by_threshold(ranked_results, threshold=confidence_threshold)
    deduplicated = deduplicate_by_pmid(filtered)
    sorted_results = sort_by_score(deduplicated, descending=True)
    evidence = [construct_evidence_item(r) for r in sorted_results]

    # ── Step 2: Confidence matrix ─────────────────────────────────────────────
    matrix = build_confidence_matrix(physics_vector, rag_status, clinical_context)

    # ── Step 3: Global status ─────────────────────────────────────────────────
    status = derive_global_status(
        matrix,
        has_evidence=bool(evidence),
        low_confidence=low_confidence,
        physics_vector=physics_vector,
    )

    # ── Step 4: Assemble base payload ─────────────────────────────────────────
    payload: Dict[str, Any] = {
        "status":            status,
        "confidence_matrix": matrix,
        "query":             query,
        "evidence_score_type": "raw_cross_encoder_score",
        "evidence":          evidence,
    }

    # Labeled site numbers for the model. Status still comes from the gate
    # above; volume and hydrophobicity deltas do not set pathogenic or benign.
    if isinstance(physics_vector, dict):
        payload["site_description"] = build_site_description(physics_vector)
        if _is_number(physics_vector.get("monomer_ddg")):
            payload["thermompnn"] = {
                "status": "scored",
                "monomer_ddg": float(physics_vector["monomer_ddg"]),
            }
        else:
            payload["thermompnn"] = {
                "status": str(physics_vector.get("thermompnn_status") or "unavailable"),
                "monomer_ddg": None,
                "error": physics_vector.get("thermompnn_error"),
            }

    # ── Step 5: Attach VUS artefacts ─────────────────────────────────────────
    if status == "STRUCTURAL_DISCOVERY_VUS" and physics_vector:
        is_severe, violations, n_viol = evaluate_physics_severity(physics_vector)
        payload["note"]             = build_vus_note(physics_vector, violations, status="STRUCTURAL_DISCOVERY_VUS")
        payload["llm_directive"]    = STRUCTURAL_DISCOVERY_VUS_DIRECTIVE
        payload["physics_violations"] = {
            "count":   n_viol,
            "details": violations,
        }

    elif status == "PREDICTED_PATHOGENIC_VUS" and physics_vector:
        is_severe, violations, n_viol = evaluate_physics_severity(physics_vector)
        payload["note"]             = build_vus_note(physics_vector, violations, status="PREDICTED_PATHOGENIC_VUS")
        payload["physics_violations"] = {
            "count":   n_viol,
            "details": violations,
        }

    # ── Step 6: Deterministic evidence_lean for true blank variants ──────────
    # Sits beside the existing clinical record and never alters derive_global_status().
    resolved_gene = gene or (clinical_context.get("gene") if isinstance(clinical_context, dict) else None)
    resolved_variant = (
        variant
        or (clinical_context.get("variant") if isinstance(clinical_context, dict) else None)
        or (physics_vector.get("variant") if isinstance(physics_vector, dict) else None)
    )
    if resolved_gene and resolved_variant and corpus_chunks is not None:
        from evidence_lean import build_evidence_lean

        payload["evidence_lean"] = build_evidence_lean(
            gene=str(resolved_gene),
            variant=str(resolved_variant),
            clinical_context=clinical_context,
            physics_vector=physics_vector,
            corpus_chunks=corpus_chunks,
            pdb_path=pdb_path,
            clinvar_same_pos_records=clinvar_same_pos_records,
        )
    else:
        payload["evidence_lean"] = None

    return payload


# ──────────────────────────────────────────────────────────────────────────────
#  I/O helpers
# ──────────────────────────────────────────────────────────────────────────────

def save_payload(payload: Dict[str, Any], output_path: str = OUTPUT_PATH) -> str:
    """Persist payload to JSON file atomically; returns path written."""
    import tempfile

    output_dir = os.path.dirname(output_path) or "."
    os.makedirs(output_dir, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(dir=output_dir, suffix=".json.tmp")
    os.close(fd)
    try:
        with open(tmp_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, ensure_ascii=False)
        os.replace(tmp_path, output_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise
    return output_path


def run(
    query:            str,
    ranked_results:   List[Dict[str, Any]],
    output_path:      Optional[str] = None,
    confidence_threshold: float = CONFIDENCE_THRESHOLD,
    physics_vector:   Optional[Dict[str, Any]] = None,
    rag_status:       str = CM_RAG_NULL,
    clinical_context: Optional[Dict[str, Any]] = None,
    gene:             Optional[str] = None,
    variant:          Optional[str] = None,
    pdb_path:         Optional[str] = None,
    corpus_chunks:    Optional[List[Dict[str, Any]]] = None,
    clinvar_same_pos_records: Optional[List[Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """
    Complete pipeline: assemble, print summary, and save payload.

    Args:
        query:            Search query.
        ranked_results:   Top-K reranked results from vector_engine.
        output_path:      Optional custom output file path.
        physics_vector:   Optional physics dict for VUS promotion.
        rag_status:       Retrieval outcome hint (default: NULL_RESULTS).
        clinical_context: Optional clinical context dict.

    Returns:
        The assembled payload dict.
    """
    payload = assemble_payload(
        query,
        ranked_results,
        confidence_threshold=confidence_threshold,
        physics_vector=physics_vector,
        rag_status=rag_status,
        clinical_context=clinical_context,
        gene=gene,
        variant=variant,
        pdb_path=pdb_path,
        corpus_chunks=corpus_chunks,
        clinvar_same_pos_records=clinvar_same_pos_records,
    )

    final_path = output_path or OUTPUT_PATH
    saved_path = save_payload(payload, final_path)

    status = payload["status"]
    print(f"[OK] Payload assembled and saved: {saved_path}")
    print(f"   - Status:         {status}")
    print(f"   - Evidence items: {len(payload['evidence'])}")
    matrix = payload.get("confidence_matrix", {})
    print(f"   - Physics engine: {matrix.get('physics_engine', '?')}")
    print(f"   - RAG:            {matrix.get('literature_rag', '?')}")
    print(f"   - Clinical:       {matrix.get('clinical_context', '?')}")
    if status in {"STRUCTURAL_DISCOVERY_VUS", "PREDICTED_PATHOGENIC_VUS"}:
        n = payload.get("physics_violations", {}).get("count", 0)
        print(f"   - Physics violations (severe): {n}")

    return payload


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1:
        print(f"Running assemble_payload with query: {sys.argv[1]}")
    else:
        print("Usage: python assemble_payload.py '<query>'")
        print("Note: This is typically called from the orchestration controller")

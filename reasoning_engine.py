"""
Phase 8 — Multi-Modal LLM Reasoning Engine (OpenRouter Integration)

Connects:
  - Phase 2: Structural Physics (ΔV, ΔH, ΔQ, ΔSASA, DSSP, pLDDT)
  - Phase 7: Clinical Context (ClinVar, AlphaMissense, dbSNP)
  - Phase 6: Dual-RAG Literature (Bi-Encoder + Cross-Encoder Reranked Chunks)
  
Generates:
  1. Unstructured Output: Comprehensive Clinical Verdict & Molecular Reasoning Narrative
  2. Structured Output: Executive Bottom Line, Molecular Mechanism, Clinical Phenotypes, Experimental Highlights

Integrity Guarantees:
  - Strict server-side PMID validation across all output fields (free-text narrative, cited_pmids, experimental_highlights).
  - No fabricated defaults on missing inputs: missing data remains missing (VUS / INSUFFICIENT_EVIDENCE).
  - ClinVar exact-variant matches are preserved and clearly labeled (e.g. CLINVAR_PATHOGENIC).
  - Multi-tier API key rotation and model cascade.
"""

from __future__ import annotations

import os
import re
import json
import logging
from typing import Any, Dict, List, Optional, Set
import httpx

from assemble_payload import STRUCTURAL_DISCOVERY_VUS_DIRECTIVE

logger = logging.getLogger(__name__)

OPENROUTER_API_URL = "https://openrouter.ai/api/v1/chat/completions"

DEFAULT_MODELS_CASCADE = [
    "nvidia/nemotron-3-ultra-550b-a55b:free",
]


def get_openrouter_api_keys() -> List[str]:
    """
    Retrieve all OpenRouter API keys from environment or local .env file.
    Supports OPENROUTER_API_KEYS (comma or newline separated) and OPENROUTER_API_KEY.
    """
    keys: List[str] = []

    # 1. Check environment variables
    env_keys = os.getenv("OPENROUTER_API_KEYS")
    if env_keys:
        for k in re.split(r"[,\n;]+", env_keys):
            k = k.strip().strip('"').strip("'")
            if k and k not in keys:
                keys.append(k)

    single_key = os.getenv("OPENROUTER_API_KEY")
    if single_key:
        single_key = single_key.strip().strip('"').strip("'")
        if single_key and single_key not in keys:
            keys.append(single_key)

    # 2. Check local .env file
    env_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".env")
    if os.path.isfile(env_path):
        try:
            with open(env_path, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if line.startswith("OPENROUTER_API_KEYS="):
                        val = line.split("=", 1)[1].strip().strip('"').strip("'")
                        for k in re.split(r"[,\n;]+", val):
                            k = k.strip()
                            if k and k not in keys:
                                keys.append(k)
                    elif line.startswith("OPENROUTER_API_KEY="):
                        val = line.split("=", 1)[1].strip().strip('"').strip("'")
                        if val and val not in keys:
                            keys.append(val)
        except Exception as e:
            logger.warning(f"Failed to read .env file for keys: {e}")

    return keys


def get_preferred_model() -> str:
    """Retrieve preferred model from environment or fallback cascade."""
    model = os.getenv("OPENROUTER_MODEL")
    if model and model.strip():
        return model.strip()
        
    env_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".env")
    if os.path.isfile(env_path):
        try:
            with open(env_path, "r", encoding="utf-8") as f:
                for line in f:
                    line = line.strip()
                    if line.startswith("OPENROUTER_MODEL="):
                        val = line.split("=", 1)[1].strip().strip('"').strip("'")
                        if val:
                            return val
        except Exception:
            pass

    return DEFAULT_MODELS_CASCADE[0]


def clean_and_parse_json(raw_text: str) -> Optional[Dict[str, Any]]:
    """Robustly extract and parse JSON object from LLM response text."""
    if not isinstance(raw_text, str):
        return None
        
    # 1. Strip think / internal chain-of-thought blocks (closed and unclosed)
    text = re.sub(r'<think>.*?</think>', '', raw_text, flags=re.DOTALL)
    text = re.sub(r'<think>.*$', '', text, flags=re.DOTALL).strip()
    
    # 2. Strip markdown code fences
    if text.startswith("```json"):
        text = text[7:]
    elif text.startswith("```"):
        text = text[3:]
    if text.endswith("```"):
        text = text[:-3]
    text = text.strip()

    # 3. Direct parse
    try:
        parsed = json.loads(text)
        if isinstance(parsed, dict):
            return parsed
    except Exception:
        pass

    # 4. Extract outermost JSON object with regex
    match = re.search(r"(\{.*\})", text, re.DOTALL)
    if match:
        candidate = match.group(1).strip()
        try:
            parsed = json.loads(candidate)
            if isinstance(parsed, dict):
                return parsed
        except Exception:
            pass

    return None


def sanitize_narrative_pmids(text: str, valid_pmids: Set[str]) -> str:
    """
    Sanitize PMIDs embedded in free-text narrative.
    Removes citations to PMIDs not in the retrieved evidence set (case-insensitive,
    including multi-PMID brackets and PubMed URLs).
    """
    if not text or not isinstance(text, str):
        return ""

    # 1. Bracketed single or multi-PMID citations: [PMID: 123456], [PMIDs: 11111111, 22222222]
    def _replace_bracketed(match: re.Match) -> str:
        ids = re.findall(r"\b(\d{4,10})\b", match.group(1))
        kept = [pid for pid in ids if pid in valid_pmids]
        if not kept:
            return ""
        return " ".join(f"[PMID: {pid}]" for pid in kept)

    sanitized = re.sub(
        r"\[\s*PMIDs?:?\s*([^\]]+)\]",
        _replace_bracketed,
        text,
        flags=re.IGNORECASE,
    )

    # 2. Bare PMID mentions: PMID: 123456, pmid 123456
    def _replace_bare(match: re.Match) -> str:
        pmid_digits = match.group(1)
        if pmid_digits in valid_pmids:
            return f"[PMID: {pmid_digits}]"
        return ""

    sanitized = re.sub(
        r"(?<!\[)\bPMIDs?:?\s*(\d{4,10})\b(?!\])",
        _replace_bare,
        sanitized,
        flags=re.IGNORECASE,
    )

    # 3. PubMed URLs pointing to unretrieved PMIDs
    def _replace_url(match: re.Match) -> str:
        pmid_digits = match.group(1)
        if pmid_digits in valid_pmids:
            return match.group(0)
        return ""

    sanitized = re.sub(
        r"https?://pubmed\.ncbi\.nlm\.nih\.gov/(\d{4,10})/?",
        _replace_url,
        sanitized,
        flags=re.IGNORECASE,
    )

    # Clean up double spaces or dangling punctuation from removed citations
    sanitized = re.sub(r"\s{2,}", " ", sanitized)
    sanitized = re.sub(r"\s+([.,;:!?])", r"\1", sanitized)
    return sanitized.strip()


def validate_and_sanitize_reasoning(
    unstructured_verdict: str,
    structured_data: Dict[str, Any],
    evidence: List[Dict[str, Any]],
) -> tuple[str, Dict[str, Any]]:
    """
    Strict server-side validation and sanitization of LLM output.
    Validates all cited PMIDs in unstructured narrative, structured text fields,
    cited_pmids array, and experimental highlights against retrieved evidence.
    """
    valid_pmids: Set[str] = set()
    for item in evidence:
        if not isinstance(item, dict):
            continue
        raw_pmid = item.get("pmid", item.get("PMID"))
        if raw_pmid is None:
            continue
        m = re.search(r"\b(\d{4,10})\b", str(raw_pmid).strip())
        if m:
            valid_pmids.add(m.group(1))

    # 1. Sanitize free-text narrative
    sanitized_narrative = sanitize_narrative_pmids(unstructured_verdict, valid_pmids)

    # 2. Sanitize structured_data
    if not isinstance(structured_data, dict):
        structured_data = {}

    if isinstance(structured_data.get("executive_bottom_line"), str):
        structured_data["executive_bottom_line"] = sanitize_narrative_pmids(
            structured_data["executive_bottom_line"], valid_pmids
        )

    mech = structured_data.get("molecular_mechanism")
    if isinstance(mech, dict):
        for field in ("key_disruption", "biophysical_rationale", "affected_motif"):
            if isinstance(mech.get(field), str):
                mech[field] = sanitize_narrative_pmids(mech[field], valid_pmids)

    raw_cited = structured_data.get("cited_pmids", [])
    if isinstance(raw_cited, list):
        sanitized_cited = []
        for p in raw_cited:
            m = re.search(r"\b(\d{4,10})\b", str(p).strip())
            if m and m.group(1) in valid_pmids and m.group(1) not in sanitized_cited:
                sanitized_cited.append(m.group(1))
    else:
        sanitized_cited = []
    structured_data["cited_pmids"] = sanitized_cited

    # 3. Sanitize experimental highlights
    raw_highlights = structured_data.get("experimental_highlights", [])
    sanitized_highlights = []
    if isinstance(raw_highlights, list):
        for h in raw_highlights:
            if isinstance(h, dict):
                raw_h_pmid = str(h.get("pmid", "")).strip() if h.get("pmid") else ""
                m = re.search(r"\b(\d{4,10})\b", raw_h_pmid)
                h_pmid = m.group(1) if m else None
                clean_system = sanitize_narrative_pmids(
                    str(h.get("system", "Experimental Model")), valid_pmids
                )
                clean_finding = sanitize_narrative_pmids(
                    str(h.get("finding", "Biomedical finding")), valid_pmids
                )
                sanitized_highlights.append({
                    "system": clean_system or "Experimental Model",
                    "finding": clean_finding or "Biomedical finding",
                    "pmid": h_pmid if (h_pmid and h_pmid in valid_pmids) else None,
                })
    structured_data["experimental_highlights"] = sanitized_highlights

    return sanitized_narrative, structured_data


def _safe_dict(value: Any) -> Dict[str, Any]:
    return value if isinstance(value, dict) else {}


def construct_reasoning_prompt(
    gene: str,
    variant: str,
    physics_data: Optional[Dict[str, Any]],
    context_data: Optional[Dict[str, Any]],
    evidence: List[Dict[str, Any]],
    status: Optional[str] = None,
    llm_directive: Optional[str] = None,
    evidence_lean: Optional[Dict[str, Any]] = None,
) -> str:
    """Construct a rigorous, grounded clinical reasoning prompt."""
    physics_dict = _safe_dict(physics_data)
    deltas = _safe_dict(physics_dict.get("deltas"))
    struct_ctx = _safe_dict(physics_dict.get("structural_context_wt"))
    dv = deltas.get("delta_volume", "Unavailable")
    dq = deltas.get("delta_charge", "Unavailable")
    dh = deltas.get("delta_hydrophobicity", "Unavailable")
    sasa = struct_ctx.get("sasa", "Unavailable")
    exposure = struct_ctx.get("exposure", "Unavailable")
    sec_struct = struct_ctx.get("secondary_structure", "Unavailable")
    plddt = struct_ctx.get("plddt_confidence", struct_ctx.get("plddt", "Unavailable"))
    raw_ddg = physics_dict.get("monomer_ddg")
    if isinstance(raw_ddg, (int, float)) and not isinstance(raw_ddg, bool):
        ddg_str = (
            f"{raw_ddg:+.2f} kcal/mol "
            "(positive is destabilising, >= +1.00 severe; <= -1.00 is stabilising)"
        )
    else:
        ddg_str = "Unavailable"

    context_dict = _safe_dict(context_data)
    clinvar = _safe_dict(context_dict.get("clinvar"))
    is_exact_clinvar = bool(
        clinvar.get("variant_match") is True
        or str(clinvar.get("scope", "")).lower() == "exact_variant"
    )
    if is_exact_clinvar and clinvar.get("clinical_significance"):
        clin_sig = clinvar.get("clinical_significance")
        conditions = clinvar.get("conditions", [])
        if isinstance(conditions, list):
            conditions_str = ", ".join(str(c) for c in conditions if c) or "None specified in ClinVar"
        else:
            conditions_str = str(conditions)
    elif clinvar.get("clinical_significance"):
        clin_sig = "No exact variant record in ClinVar (gene-level data only — do not treat as variant classification)"
        conditions_str = "None specified for this exact variant in ClinVar"
    else:
        clin_sig = "Not found in ClinVar"
        conditions_str = "None specified in ClinVar"

    am = _safe_dict(context_dict.get("alphamissense_sniper") or context_dict.get("alphamissense"))
    am_score = am.get("score", "Unavailable")
    am_class = am.get("verdict") or am.get("class") or "Unavailable"

    uniprot_var = _safe_dict(context_dict.get("uniprot_variant"))
    is_exact_uniprot = bool(
        uniprot_var.get("variant_match") is True
        and str(uniprot_var.get("scope", "exact_variant")).lower() == "exact_variant"
        and uniprot_var.get("classification")
    )
    if is_exact_uniprot:
        u_fid = uniprot_var.get("feature_id") or "UniProt"
        u_cls = uniprot_var.get("classification")
        u_sig = uniprot_var.get("clinical_significance") or u_cls
        u_diseases = uniprot_var.get("diseases") or []
        u_diseases_str = ", ".join(str(d) for d in u_diseases if d) or "None specified"
        u_pmids = [str(p) for p in (uniprot_var.get("pmids") or []) if p]
        u_pmids_str = ", ".join(u_pmids) if u_pmids else "None linked"
        uniprot_line = (
            f"\n- UniProt Curated Exact-Variant Record ({u_fid}): {u_cls} ({u_sig}); "
            f"Associated Disease(s): {u_diseases_str}; Linked Primary PMIDs: {u_pmids_str}"
        )
    else:
        uniprot_line = ""

    evidence_blocks = []
    for i, item in enumerate(evidence[:5], 1):
        pmid = item.get("pmid", "Unknown")
        title = item.get("title", "Untitled")
        score = item.get("score", item.get("rerank_score", 0.0))
        text = item.get("text", item.get("chunk", "")).strip()
        evidence_blocks.append(
            f"[Paper {i} | PMID: {pmid} | Relevance Score: {score}]\n"
            f"Title: {title}\n"
            f"Excerpt: {text}"
        )
    evidence_str = "\n\n".join(evidence_blocks) if evidence_blocks else "No literature evidence retrieved."

    resolved_directive = (llm_directive or "").strip()
    if not resolved_directive and status == "STRUCTURAL_DISCOVERY_VUS":
        resolved_directive = STRUCTURAL_DISCOVERY_VUS_DIRECTIVE

    status_note = ""
    if status:
        status_note = f"\n- Pipeline Confidence Gate Status: {status}"
    if resolved_directive:
        status_note += f"\n\n{resolved_directive}"
    elif status == "PREDICTED_PATHOGENIC_VUS" or not evidence_blocks:
        status_note += (
            "\n- Epistemic Guardrail: No peer-reviewed literature was retrieved for this variant. "
            "Frame any structural/computational lean as a hypothesis, not a literature-confirmed diagnosis."
        )

    evidence_lean_block = ""
    if isinstance(evidence_lean, dict):
        # Pass only the two user-facing guesses, clinical_record, and related_variants;
        # omit legacy top-level lean/basis/statement so the model does not narrate a third lean.
        prompt_lean_view = {
            "clinical_record": evidence_lean.get("clinical_record"),
            "structural_computational_guess": evidence_lean.get("structural_computational_guess"),
            "closest_known_variant_guess": evidence_lean.get("closest_known_variant_guess"),
            "related_variants": evidence_lean.get("related_variants", []),
        }
        lean_json = json.dumps(prompt_lean_view, indent=2, ensure_ascii=False)
        evidence_lean_block = (
            "\n\n=== 4. DETERMINISTIC COMPUTATIONAL HYPOTHESES (READ-ONLY — DO NOT MODIFY) ===\n"
            f"{lean_json}\n"
            "Rules for Section 4:\n"
            "- Follow `structural_computational_guess` and `closest_known_variant_guess` in your narrative without contradicting them.\n"
            "- The `related_variants` list is display context only and does not change either guess.\n"
            "- Do NOT override either guess, do NOT invent any related variant not listed above, "
            "and do NOT cite any PMID that was not retrieved for the queried variant in Section 3.\n"
            "- Keep the clinical classification of the queried variant as VUS / not found."
        )

    prompt = f"""You are a senior clinical bioinformatician and structural biologist specializing in neurodegenerative diseases.
Analyze the following multi-modal evidence for the missense variant {gene} {variant}.

=== 1. STRUCTURAL BIOPHYSICS LAYER (Phase 2) ===
- Volume Delta (ΔV): {dv} Å³
- Charge Delta (ΔQ): {dq}
- Hydrophobicity Shift (ΔH): {dh}
- Solvent Accessible Surface Area (SASA): {sasa} Å² ({exposure})
- Secondary Structure Context: {sec_struct}
- AlphaFold Confidence (pLDDT): {plddt}
- ThermoMPNN Monomer Folding ΔΔG: {ddg_str}

=== 2. CLINICAL BENCHMARK CONTEXT (Phase 7) ===
- ClinVar Clinical Significance: {clin_sig}
- Associated Phenotypes / Diseases: {conditions_str}
- AlphaMissense Pathogenicity: Score {am_score} ({am_class}){uniprot_line}{status_note}

=== 3. RERANKED PEER-REVIEWED LITERATURE (Phase 6 Dual-RAG) ===
{evidence_str}{evidence_lean_block}

=== INSTRUCTIONS ===
Generate a dual-output clinical synthesis strictly adhering to the JSON schema below.
Strict Grounding Rules:
1. Only make claims supported by the structural physics, clinical databases, or cited PMIDs.
2. If data is unavailable, explicitly state that evidence is unavailable; NEVER invent metrics or phenotypes.
3. Only cite PMIDs that appear in the supplied literature above. Do not invent PMIDs.

JSON Schema:
{{
  "unstructured_verdict": "Detailed multi-paragraph clinical reasoning narrative summarizing the consensus between structural physics, clinical database classifications, and experimental literature. Cite PMIDs like [PMID: 12345678] only from the supplied list.",
  "structured_data": {{
    "executive_bottom_line": "One punchy sentence summarizing the definitive structural and clinical impact of this variant based only on available data.",
    "molecular_mechanism": {{
      "key_disruption": "Short title (e.g. Steric Bulk & Helical Destabilization, or Data Unavailable)",
      "biophysical_rationale": "Clear explanation of how ΔV, ΔH, ΔQ, SASA, or ThermoMPNN ΔΔG affect protein folding, or state if unavailable.",
      "affected_motif": "Specific structural region or domain affected, or Unavailable"
    }},
    "clinical_phenotypes": [
      {{ "disease": "Disease Name", "confidence": "Definitive / Strong / Moderate / Uncertain" }}
    ],
    "experimental_highlights": [
      {{ "system": "Experimental Model", "finding": "Key biological finding from supplied paper", "pmid": "PMID from supplied list" }}
    ],
    "verdict_badge": "PATHOGENIC / LIKELY_PATHOGENIC / VUS / BENIGN / INSUFFICIENT_EVIDENCE",
    "confidence_assessment": "High (Multi-Modal Consensus) / Moderate / VUS / Low (Insufficient Evidence)",
    "cited_pmids": ["List of PMIDs cited from the supplied list"]
  }}
}}

Output ONLY the JSON object.
"""
    return prompt


def generate_reasoning(
    gene: str,
    variant: str,
    physics_data: Optional[Dict[str, Any]] = None,
    context_data: Optional[Dict[str, Any]] = None,
    evidence: Optional[List[Dict[str, Any]]] = None,
    status: Optional[str] = None,
    llm_directive: Optional[str] = None,
    evidence_lean: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """
    Execute Phase 8 LLM Reasoning via OpenRouter with API key pool rotation and multi-model cascading.
    Validates and sanitizes all PMIDs against retrieved evidence before returning.
    """
    evidence = evidence or []
    api_keys = get_openrouter_api_keys()

    if not api_keys:
        logger.warning("No OpenRouter API keys found. Using local deterministic reasoning engine.")
        res = _fallback_reasoning(gene, variant, physics_data, context_data, evidence, status, "Local Deterministic Synthesis (No API Keys)")
        res["evidence_lean"] = evidence_lean
        return res

    prompt = construct_reasoning_prompt(
        gene, variant, physics_data, context_data, evidence, status,
        llm_directive=llm_directive,
        evidence_lean=evidence_lean,
    )
    
    preferred = get_preferred_model()
    models_to_try = [preferred] + [m for m in DEFAULT_MODELS_CASCADE if m != preferred]

    # Loop through model hierarchy
    for model_id in models_to_try:
        for key_idx, api_key in enumerate(api_keys, 1):
            key_preview = f"...{api_key[-6:]}" if len(api_key) > 6 else "key"
            headers = {
                "Authorization": f"Bearer {api_key}",
                "HTTP-Referer": "http://localhost:5173",
                "X-Title": "NeuroCapstone Research Platform",
                "Content-Type": "application/json",
            }
            payload = {
                "model": model_id,
                "messages": [
                    {
                        "role": "system",
                        "content": "You are a clinical bioinformatics reasoning engine. You output strictly valid JSON conforming to the requested schema without conversational filler.",
                    },
                    {"role": "user", "content": prompt},
                ],
                "temperature": 0.2,
                "max_tokens": 4096,
                "reasoning": {"effort": "low"},
            }

            try:
                logger.info(f"Querying [{model_id}] using API Key {key_idx}/{len(api_keys)} ({key_preview})...")
                with httpx.Client(timeout=180.0) as client:
                    response = client.post(OPENROUTER_API_URL, headers=headers, json=payload)

                if response.status_code == 200:
                    data = response.json()
                    choices = data.get("choices")
                    if choices and len(choices) > 0:
                        raw_content = choices[0].get("message", {}).get("content", "")
                        parsed = clean_and_parse_json(raw_content)

                        if parsed:
                            unstructured = parsed.get("unstructured_verdict", parsed.get("grounded_summary", ""))
                            structured = parsed.get("structured_data", parsed)
                            
                            # Server-side PMID validation & sanitization
                            sanitized_narrative, sanitized_structured = validate_and_sanitize_reasoning(
                                unstructured, structured, evidence
                            )
                            # Strip any model-emitted lean keys; always keep deterministic evidence_lean
                            if isinstance(sanitized_structured, dict):
                                sanitized_structured.pop("lean", None)
                                sanitized_structured.pop("evidence_lean", None)

                            logger.info(f"OpenRouter reasoning successfully generated via [{model_id}] with Key #{key_idx}.")
                            return {
                                "unstructured_verdict": sanitized_narrative,
                                "structured_data": sanitized_structured,
                                "evidence_lean": evidence_lean,
                                "model_used": model_id,
                                "source": f"OpenRouter ({model_id} via Key #{key_idx})",
                            }

                if response.status_code in (402, 429):
                    logger.warning(f"Key #{key_idx} exhausted/rate-limited on {model_id} (Status {response.status_code}). Rotating to next key in pool...")
                    continue
                else:
                    logger.warning(f"Model {model_id} with Key #{key_idx} returned {response.status_code}. Trying next key...")
                    continue

            except Exception as exc:
                logger.warning(f"Exception querying {model_id} with Key #{key_idx}: {exc}. Rotating to next key...")
                continue

        logger.warning(f"All {len(api_keys)} API key(s) exhausted on [{model_id}]. Cascading to next model tier...")

    logger.warning("All models and API keys exhausted. Utilizing local deterministic reasoning engine.")
    res = _fallback_reasoning(gene, variant, physics_data, context_data, evidence, status, "Local Deterministic Synthesis (All Keys & Models Exhausted)")
    res["evidence_lean"] = evidence_lean
    return res


def _fallback_reasoning(
    gene: str,
    variant: str,
    physics_data: Optional[Dict[str, Any]],
    context_data: Optional[Dict[str, Any]],
    evidence: List[Dict[str, Any]],
    status: Optional[str],
    source_note: str,
) -> Dict[str, Any]:
    """
    Evidence-grounded deterministic fallback.
    Never hallucinates missing data:
    - ClinVar results preserved ONLY when exact match exists (e.g. CLINVAR_PATHOGENIC).
    - Missing clinical or physics data explicitly reported as unavailable.
    - Defaults to VUS / INSUFFICIENT_EVIDENCE when evidence is absent.
    """
    evidence = evidence or []
    physics_dict = _safe_dict(physics_data)
    deltas = _safe_dict(physics_dict.get("deltas"))
    has_physics = bool(deltas)
    struct_ctx = _safe_dict(physics_dict.get("structural_context_wt")) if has_physics else {}
    raw_ddg = physics_dict.get("monomer_ddg")
    has_ddg = isinstance(raw_ddg, (int, float)) and not isinstance(raw_ddg, bool)

    context_dict = _safe_dict(context_data)
    clinvar = _safe_dict(context_dict.get("clinvar"))
    uniprot_var = _safe_dict(context_dict.get("uniprot_variant"))
    am = _safe_dict(context_dict.get("alphamissense_sniper") or context_dict.get("alphamissense"))

    # Exact ClinVar matching check
    is_exact_clinvar = bool(
        clinvar.get("variant_match") is True
        or str(clinvar.get("scope", "")).lower() == "exact_variant"
    )
    raw_clin_sig = clinvar.get("clinical_significance") if is_exact_clinvar else None

    # Exact UniProt curated variant check (never conflate gene-level descriptions)
    is_exact_uniprot = bool(
        uniprot_var.get("variant_match") is True
        and str(uniprot_var.get("scope", "exact_variant")).lower() == "exact_variant"
    )
    uniprot_cls = str(uniprot_var.get("classification") or "").strip().upper() if is_exact_uniprot else ""
    uniprot_sig = uniprot_var.get("clinical_significance") if is_exact_uniprot else None
    uniprot_fid = str(uniprot_var.get("feature_id") or "UniProt").strip()
    uniprot_diseases = (
        [str(d).strip() for d in (uniprot_var.get("diseases") or []) if str(d).strip()]
        if is_exact_uniprot
        else []
    )
    
    conditions = clinvar.get("conditions", []) if (is_exact_clinvar and isinstance(clinvar.get("conditions"), list)) else []
    if not conditions and uniprot_diseases:
        conditions = uniprot_diseases
    conditions_str = ", ".join(str(c) for c in conditions if c) or "No disease associations cataloged"

    am_score = am.get("score")
    am_class = am.get("verdict") or am.get("class")

    # Determine grounded verdict badge
    if raw_clin_sig:
        sig_lower = str(raw_clin_sig).lower()
        if "conflicting" in sig_lower or "uncertain" in sig_lower:
            verdict_badge = "VUS"
            conf_assessment = "Uncertain (ClinVar Conflicting / VUS)"
        elif "pathogenic" in sig_lower:
            verdict_badge = "CLINVAR_PATHOGENIC"
            conf_assessment = "High (ClinVar Exact Match)"
        elif "benign" in sig_lower:
            verdict_badge = "CLINVAR_BENIGN"
            conf_assessment = "High (ClinVar Exact Match)"
        else:
            verdict_badge = f"CLINVAR_{str(raw_clin_sig).upper().replace(' ', '_')}"
            conf_assessment = "Moderate (ClinVar Classification)"
    elif uniprot_cls == "LP/P":
        verdict_badge = "UNIPROT_PATHOGENIC"
        conf_assessment = f"High (UniProt Curated Exact Match: {uniprot_fid})"
    elif uniprot_cls == "LB/B":
        verdict_badge = "UNIPROT_BENIGN"
        conf_assessment = f"High (UniProt Curated Exact Match: {uniprot_fid})"
    elif am_class and str(am_class).lower() == "pathogenic":
        verdict_badge = "ALPHAMISSENSE_PATHOGENIC"
        conf_assessment = "Moderate (AlphaMissense Prediction)"
    else:
        verdict_badge = "VUS / INSUFFICIENT_EVIDENCE"
        conf_assessment = "Low / Insufficient Multi-Modal Evidence"

    # Physics values
    dv = str(deltas.get("delta_volume", "Unavailable"))
    dq = str(deltas.get("delta_charge", "Unavailable"))
    dh = str(deltas.get("delta_hydrophobicity", "Unavailable"))
    sasa = str(struct_ctx.get("sasa", "Unavailable"))
    exposure = str(struct_ctx.get("exposure", "Unavailable"))
    sec_struct = str(struct_ctx.get("secondary_structure", "Unavailable"))
    ddg_clause = f" ThermoMPNN monomer ΔΔG is {raw_ddg:+.2f} kcal/mol." if has_ddg else ""

    # Valid retrieved PMIDs
    valid_pmids = [
        str(item.get("pmid")).strip()
        for item in evidence
        if item.get("pmid") and str(item.get("pmid")).strip().isdigit()
    ]
    cite_str = " ".join([f"[PMID: {p}]" for p in valid_pmids[:3]]) if valid_pmids else ""

    # Grounded narrative construction
    narrative_paragraphs = []
    
    if raw_clin_sig:
        narrative_paragraphs.append(
            f"Clinical evidence for {gene} {variant} from NCBI ClinVar classifies the variant as {raw_clin_sig} ({conditions_str})."
        )
    elif uniprot_cls in {"LP/P", "LB/B"}:
        narrative_paragraphs.append(
            f"Curated UniProt exact-variant annotation ({uniprot_fid}) for {gene} {variant} classifies the variant as {uniprot_cls} ({uniprot_sig}; {conditions_str})."
        )
    elif am_score is not None:
        narrative_paragraphs.append(
            f"Clinical database records are absent in ClinVar for {gene} {variant}. AlphaMissense computational analysis yields a pathogenicity score of {am_score} ({am_class})."
        )
    else:
        narrative_paragraphs.append(
            f"Clinical database annotations and computational pathogenicity scores are currently unavailable for {gene} {variant} in ClinVar, UniProt, LOVD, and AlphaMissense."
        )

    if has_physics:
        narrative_paragraphs.append(
            f"Structural biophysical profiling indicates a volume delta ΔV = {dv} Å³, charge shift ΔQ = {dq}, "
            f"and hydrophobicity shift ΔH = {dh} within a {sec_struct} context (SASA = {sasa} Å², {exposure}).{ddg_clause}"
        )
    else:
        narrative_paragraphs.append(
            f"Structural biophysics metrics (volume delta, SASA, secondary structure context) are unavailable for {gene} {variant}."
        )

    if valid_pmids:
        narrative_paragraphs.append(
            f"The literature retrieval layer retrieved {len(valid_pmids)} peer-reviewed evidence item(s) {cite_str} "
            f"relevant to {gene} {variant}."
        )
    else:
        narrative_paragraphs.append(
            f"No peer-reviewed literature evidence was retrieved for {gene} {variant}."
        )

    unstructured_verdict = "\n\n".join(narrative_paragraphs)

    # Executive bottom line
    if raw_clin_sig:
        bottom_line = f"{gene} {variant} is classified as {raw_clin_sig} in ClinVar ({conditions_str})."
    elif uniprot_cls in {"LP/P", "LB/B"}:
        bottom_line = f"{gene} {variant} is classified as {uniprot_cls} in UniProt ({uniprot_fid}; {conditions_str})."
    elif has_physics:
        bottom_line = f"{gene} {variant} exhibits a {dv} Å³ volume shift; clinical classifications remain uncharacterized."
    else:
        bottom_line = f"Insufficient multi-modal evidence available to classify {gene} {variant} definitively."

    # Molecular mechanism
    if has_physics:
        mol_mech = {
            "key_disruption": f"Residue Perturbation (ΔV: {dv} Å³, ΔH: {dh})",
            "biophysical_rationale": f"Substitution alters local biophysics (ΔV = {dv} Å³, ΔH = {dh}, SASA = {sasa} Å²).",
            "affected_motif": f"{gene} (Residue {variant})"
        }
    else:
        mol_mech = {
            "key_disruption": "Biophysical Disruption Unavailable",
            "biophysical_rationale": "No structural model or biophysical calculations were returned.",
            "affected_motif": "Unavailable"
        }

    # Clinical phenotypes
    if conditions:
        clinical_phenotypes = [
            {"disease": cond, "confidence": "Definitive" if i == 0 else "Strong"}
            for i, cond in enumerate(conditions[:3])
        ]
    else:
        clinical_phenotypes = [
            {"disease": "Unspecified / Insufficient Phenotype Data", "confidence": "Uncertain"}
        ]

    # Experimental highlights from genuine evidence only
    experimental_highlights = [
        {
            "system": item.get("title", "Biomedical Study")[:50] + "...",
            "finding": item.get("text", item.get("chunk", ""))[:120] + "...",
            "pmid": str(item.get("pmid")) if item.get("pmid") else None
        }
        for item in evidence[:3] if item.get("title") or item.get("text")
    ]

    structured_data = {
        "executive_bottom_line": bottom_line,
        "molecular_mechanism": mol_mech,
        "clinical_phenotypes": clinical_phenotypes,
        "experimental_highlights": experimental_highlights,
        "verdict_badge": verdict_badge,
        "confidence_assessment": conf_assessment,
        "cited_pmids": valid_pmids,
    }

    return {
        "unstructured_verdict": unstructured_verdict,
        "structured_data": structured_data,
        "model_used": "Deterministic Synthesis Engine",
        "source": source_note,
    }

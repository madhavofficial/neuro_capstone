"""Offline unit tests for deterministic Evidence-Based VUS Predictions (`evidence_lean`).

Zero live API calls are made in this suite.
"""

from __future__ import annotations

import os
import tempfile
import unittest
from unittest.mock import patch

import assemble_payload
import evidence_lean
import reasoning_engine


def _write_minimal_pdb(path: str, residues: list[tuple[int, str, float, float, float]]) -> None:
    """Write a minimal single-chain PDB with CA atoms at given (resseq, resname, x, y, z)."""
    lines = []
    for atom_serial, (resseq, resname, x, y, z) in enumerate(residues, start=1):
        lines.append(
            f"ATOM  {atom_serial:5d}  CA  {resname:>3s} A{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 85.00           C\n"
        )
    lines.append("END\n")
    with open(path, "w", encoding="utf-8") as f:
        f.writelines(lines)


def _blank_physics(
    variant: str = "P305L",
    resseq: int = 305,
    sec_struct: str = "Alpha Helix",
    exposure: str = "Buried",
    monomer_ddg: float | None = 1.45,
) -> dict:
    return {
        "variant": variant,
        "deltas": {"delta_volume": 54.0, "delta_hydrophobicity": 5.4, "delta_charge": 0.0},
        "structural_context_wt": {
            "resolved_residue_index": resseq,
            "sasa": 4.2,
            "exposure": exposure,
            "secondary_structure": sec_struct,
            "plddt_confidence": 91.2,
        },
        "monomer_ddg": monomer_ddg,
    }


def _blank_context(
    gene: str = "PINK1",
    variant: str = "P305L",
    am_score: float | None = None,
    domains: list[dict] | None = None,
    catalogued: list[dict] | None = None,
    variant_aliases: dict | None = None,
) -> dict:
    ctx: dict = {
        "gene": gene,
        "variant": variant,
        "clinvar": {
            "scope": "gene_level",
            "variant_match": False,
            "clinical_significance": "Gene has pathogenic variants in ClinVar",
        },
        "uniprot_variant": None,
        "uniprot_features_summary": {
            "domains_regions": domains or [],
            "catalogued_variants": catalogued or [],
        },
    }
    if am_score is not None:
        ctx["alphamissense_sniper"] = {
            "score": am_score,
            "verdict": "Pathogenic" if am_score > 0.564 else ("Benign" if am_score < 0.34 else "Ambiguous"),
        }
    if variant_aliases is not None:
        ctx["variant_aliases"] = variant_aliases
    return ctx


class TestEvidenceLean(unittest.TestCase):
    def test_1_blank_variant_no_same_position_alphamissense_pathogenic_abstains(self):
        ctx = _blank_context(gene="PINK1", variant="P305L", am_score=0.92)
        phys = _blank_physics(variant="P305L", resseq=305)
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["clinical_record"], "not_found")
        self.assertEqual(res["basis"], "computational")
        self.assertEqual(res["lean"], "abstain")
        self.assertEqual(res["related_variants"], [])

    def test_2_blank_variant_same_position_helix_proline_pathogenic_leans_pathogenic(self):
        # Queried variant introduces PRO in a helix (L305P); same-position ClinVar hit is A305P / R305P -> let's use
        # queried L305P and another helix proline substitution at 305 (same WT L -> different alt isn't PRO, so
        # for same WT residue at pos 305, another substitution introducing PRO only happens if alt == PRO, wait:
        # at the same position both have the same WT residue, so two distinct substitutions can both be PRO only
        # if one is an isoform/annotated WT difference, OR test compute_same_change_class directly + same-direction
        # charge reversal K305E vs K305D at same position! Let's test BOTH helix proline and same-direction charge!)
        self.assertTrue(
            evidence_lean.compute_same_change_class("LEU", "PRO", "VAL", "PRO", "Alpha Helix")
        )
        # Same-position charge reversal in same direction: K305E (+ -> -) beside K305D (+ -> -)
        ctx = _blank_context(gene="PINK1", variant="K305E")
        phys = _blank_physics(variant="K305E", resseq=305, sec_struct="Alpha Helix")
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="K305E",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            clinvar_same_pos_records=[
                {
                    "variant": "K305D",
                    "clinical_significance": "Pathogenic",
                    "accession": "VCV000999999.1",
                }
            ],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "lean_pathogenic")
        self.assertEqual(res["basis"], "related_substitution")
        self.assertEqual(res["clinical_record"], "not_found")
        self.assertIn("related-substitution hypothesis", res["statement"])
        self.assertIn("K305E", res["statement"])
        self.assertIn("K305D", res["statement"])
        self.assertEqual(len(res["related_variants"]), 1)
        self.assertTrue(res["related_variants"][0]["same_change_class"])

    def test_3_same_position_pathogenic_different_change_class_abstains_but_lists_row(self):
        ctx = _blank_context(gene="PINK1", variant="P305L")
        phys = _blank_physics(variant="P305L", resseq=305, sec_struct="Alpha Helix")
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            clinvar_same_pos_records=[
                {
                    "variant": "P305A",
                    "clinical_significance": "Pathogenic",
                    "accession": "VCV000123456.1",
                }
            ],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "abstain")
        self.assertEqual(len(res["related_variants"]), 1)
        self.assertFalse(res["related_variants"][0]["same_change_class"])
        self.assertEqual(res["related_variants"][0]["variant"], "P305A")

    def test_4_opposite_direction_charge_reversal_k_to_e_vs_e_to_k_is_false(self):
        self.assertFalse(
            evidence_lean.compute_same_change_class("LYS", "GLU", "GLU", "LYS", "Alpha Helix")
        )
        # Verify HIP is treated as positive (same direction as LYS -> GLU)
        self.assertTrue(
            evidence_lean.compute_same_change_class("LYS", "GLU", "HIP", "ASP", "Loop")
        )
        # Generic HIS is neutral -> False
        self.assertFalse(
            evidence_lean.compute_same_change_class("LYS", "GLU", "HIS", "ASP", "Loop")
        )

    def test_5_conflicting_same_position_matches_abstain_and_name_both(self):
        ctx = _blank_context(gene="PINK1", variant="K305E")
        phys = _blank_physics(variant="K305E", resseq=305)
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="K305E",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            clinvar_same_pos_records=[
                {"variant": "K305D", "clinical_significance": "Pathogenic", "accession": "VCV1"},
                {"variant": "R305D", "clinical_significance": "Benign", "accession": "VCV2"},
            ],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "abstain")
        self.assertEqual(res["basis"], "related_substitution")
        self.assertEqual(len(res["related_variants"]), 2)
        self.assertIn("K305D", res["statement"])
        self.assertIn("R305D", res["statement"])
        self.assertIn("disagree", res["statement"].lower())

    def test_6_domain_and_spatial_neighbors_dedupe_cap_and_omitted_counts_after_dedupe(self):
        # Create 10 domain variants (306..315); residue 306 is ALSO a spatial neighbor within 8 Å
        # so 306 is promoted to spatial_neighbor and removed from same_domain BEFORE capping at 8.
        # Remaining same_domain rows = 9 -> 8 kept, 1 omitted (not 2!).
        catalogued = [
            {
                "variant": f"A{pos}V",
                "pos": pos,
                "wt_aa": "A",
                "alt_aa": "V",
                "feature_id": f"VAR_{pos}",
                "classification": "LP/P",
                "clinical_significance": "Likely pathogenic/Pathogenic (UniProt curated)",
            }
            for pos in range(306, 316)
        ]
        domains = [{"type": "Domain", "description": "Protein kinase", "start": 156, "end": 509}]
        ctx = _blank_context(gene="PINK1", variant="P305L", domains=domains, catalogued=catalogued)
        phys = _blank_physics(variant="P305L", resseq=305)

        with tempfile.TemporaryDirectory() as tmpdir:
            pdb_path = os.path.join(tmpdir, "wt.pdb")
            _write_minimal_pdb(
                pdb_path,
                [
                    (305, "PRO", 0.0, 0.0, 0.0),
                    (306, "ALA", 3.8, 0.0, 0.0),   # 3.8 Å -> spatial_neighbor
                    (310, "ALA", 20.0, 0.0, 0.0),  # 20.0 Å -> NOT spatial_neighbor
                ],
            )
            res = evidence_lean.build_evidence_lean(
                gene="PINK1",
                variant="P305L",
                clinical_context=ctx,
                physics_vector=phys,
                corpus_chunks=[],
                pdb_path=pdb_path,
            )

        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "abstain")
        spatial = [r for r in res["related_variants"] if r["tier"] == "spatial_neighbor"]
        domain = [r for r in res["related_variants"] if r["tier"] == "same_domain"]
        self.assertEqual(len(spatial), 1)
        self.assertEqual(spatial[0]["variant"], "A306V")
        self.assertAlmostEqual(spatial[0]["distance_angstrom"], 3.8, places=1)
        self.assertIsNone(spatial[0]["same_change_class"])
        # A306V must NOT appear in same_domain
        self.assertNotIn("A306V", [r["variant"] for r in domain])
        self.assertEqual(len(domain), 8)
        for row in domain:
            self.assertIsNone(row["distance_angstrom"])
            self.assertIsNone(row["same_change_class"])
        # 10 total - 1 promoted to spatial_neighbor = 9 in domain -> 8 kept, 1 omitted
        self.assertEqual(res["omitted_counts"]["same_domain"], 1)
        self.assertEqual(res["omitted_counts"]["spatial_neighbor"], 0)

    def test_7_all_searches_empty_returns_residue_only_caveat_statement(self):
        ctx = _blank_context(gene="PINK1", variant="P305L")
        phys = _blank_physics(variant="P305L", resseq=305, exposure="Buried", sec_struct="Alpha Helix", monomer_ddg=1.82)
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "abstain")
        self.assertEqual(res["related_variants"], [])
        self.assertIn("Buried", res["statement"])
        self.assertIn("Alpha Helix", res["statement"])
        self.assertIn("+1.82", res["statement"])
        self.assertIn("not evidence", res["statement"].lower())

    def test_8_self_exclusion_guard_never_lists_queried_variant(self):
        ctx = _blank_context(
            gene="PINK1",
            variant="P305L",
            catalogued=[
                {"variant": "P305L", "pos": 305, "wt_aa": "P", "alt_aa": "L", "classification": "LP/P"},
            ],
        )
        phys = _blank_physics(variant="P305L", resseq=305)
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            clinvar_same_pos_records=[
                {"variant": "P305L", "clinical_significance": "Pathogenic", "accession": "VCV_SELF"},
            ],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["related_variants"], [])
        self.assertEqual(res["lean"], "abstain")

    def test_9_settled_and_existing_vus_variants_return_none(self):
        for sig in ("Pathogenic", "Benign", "Uncertain significance", "Conflicting classifications of pathogenicity"):
            ctx = _blank_context(gene="PINK1", variant="P305L")
            ctx["clinvar"] = {
                "variant_match": True,
                "scope": "exact_variant",
                "clinical_significance": sig,
            }
            res = evidence_lean.build_evidence_lean(
                gene="PINK1",
                variant="P305L",
                clinical_context=ctx,
                physics_vector=_blank_physics(),
                corpus_chunks=[],
            )
            self.assertIsNone(res, f"Expected None when exact ClinVar record is {sig!r}")

    def test_10_pre_threshold_corpus_mention_and_mature_chain_alias_mark_non_blank(self):
        # Mature-chain alias V30M for TTR V50M mentioned only in pre-threshold corpus
        ctx = _blank_context(
            gene="TTR",
            variant="V50M",
            variant_aliases={
                "canonical": "V50M",
                "mature_chain_aliases": ["V30M"],
                "isoform_aliases": [],
                "all_aliases": ["V50M", "V30M"],
            },
        )
        phys = _blank_physics(variant="V50M", resseq=50)
        # 1-letter alias mention
        res1 = evidence_lean.build_evidence_lean(
            gene="TTR",
            variant="V50M",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[{"chunk": "Transthyretin Val30Met (V30M) causes familial amyloid polyneuropathy.", "pmid": "11111111"}],
        )
        self.assertIsNone(res1)

        # 3-letter alias mention only
        res2 = evidence_lean.build_evidence_lean(
            gene="TTR",
            variant="V50M",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[{"chunk": "Carriers of p.Val30Met develop peripheral neuropathy.", "pmid": "22222222"}],
        )
        self.assertIsNone(res2)

        # Missing corpus (None) must NOT count as blank
        res_missing = evidence_lean.build_evidence_lean(
            gene="TTR",
            variant="V50M",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=None,
        )
        self.assertIsNone(res_missing)

    def test_11_missing_pdb_yields_empty_spatial_list_and_valid_payload(self):
        catalogued = [
            {
                "variant": "P305R",
                "pos": 305,
                "wt_aa": "P",
                "alt_aa": "R",
                "feature_id": "VAR_1",
                "classification": "LP/P",
                "clinical_significance": "Likely pathogenic/Pathogenic (UniProt curated)",
            },
            {
                "variant": "A310V",
                "pos": 310,
                "wt_aa": "A",
                "alt_aa": "V",
                "feature_id": "VAR_2",
                "classification": "LP/P",
                "clinical_significance": "Likely pathogenic/Pathogenic (UniProt curated)",
            },
        ]
        domains = [{"type": "Domain", "description": "Protein kinase", "start": 156, "end": 509}]
        ctx = _blank_context(gene="PINK1", variant="P305L", domains=domains, catalogued=catalogued)
        phys = _blank_physics(variant="P305L", resseq=305)

        payload = assemble_payload.assemble_payload(
            query="PINK1 P305L",
            ranked_results=[],
            physics_vector=phys,
            rag_status="NULL_RESULTS",
            clinical_context=ctx,
            gene="PINK1",
            variant="P305L",
            pdb_path="/nonexistent/path/PINK1.pdb",
            corpus_chunks=[],
        )
        # Global status gate is untouched
        self.assertEqual(payload["status"], "STRUCTURAL_DISCOVERY_VUS")
        el = payload["evidence_lean"]
        self.assertIsNotNone(el)
        tiers = {r["tier"] for r in el["related_variants"]}
        self.assertIn("same_position", tiers)
        self.assertIn("same_domain", tiers)
        self.assertNotIn("spatial_neighbor", tiers)

    def test_12_reasoning_engine_keeps_deterministic_evidence_lean_and_omits_lean_from_schema(self):
        det_lean = {
            "lean": "abstain",
            "basis": "computational",
            "clinical_record": "not_found",
            "statement": "LEGACY_SINGLE_LEAN_ABSTAIN_TEXT",
            "structural_computational_guess": {
                "lean": "lean_pathogenic",
                "signals_used": ["AlphaMissense 0.988 (> 0.564, pathogenic)"],
                "statement": "Based on AlphaMissense 0.988 (pathogenic) and proline introduced in a alpha helix, PINK1 L346P leans pathogenic.",
            },
            "closest_known_variant_guess": {
                "lean": "lean_pathogenic",
                "reference_variant": "L347P",
                "reference_classification": "Likely pathogenic/Pathogenic (UniProt curated)",
                "tier": "spatial_neighbor",
                "distance_angstrom": 3.83,
                "same_change_class": None,
                "statement": "Closest known variant is PINK1 L347P at 3.8 Å Cα.",
            },
            "related_variants": [],
            "omitted_counts": {"same_position": 0, "same_domain": 0, "spatial_neighbor": 0},
        }
        prompt = reasoning_engine.construct_reasoning_prompt(
            gene="PINK1",
            variant="L346P",
            physics_data=_blank_physics(variant="L346P", resseq=346, monomer_ddg=-2.99),
            context_data=_blank_context(gene="PINK1", variant="L346P"),
            evidence=[],
            status="LOW_CONFIDENCE",
            evidence_lean=det_lean,
        )
        self.assertIn("DETERMINISTIC COMPUTATIONAL HYPOTHESES", prompt)
        self.assertIn("<= -1.00 is stabilising", prompt)
        # Legacy single-lean abstain text must NOT be shown to the model
        self.assertNotIn("LEGACY_SINGLE_LEAN_ABSTAIN_TEXT", prompt)
        self.assertIn("structural_computational_guess", prompt)
        self.assertIn("closest_known_variant_guess", prompt)
        # Schema section must not ask the LLM to emit `lean`
        schema_part = prompt.split("JSON Schema:", 1)[1]
        self.assertNotIn('"lean"', schema_part)

        with patch.object(reasoning_engine, "get_openrouter_api_keys", return_value=[]):
            out = reasoning_engine.generate_reasoning(
                gene="PINK1",
                variant="P305L",
                physics_data=_blank_physics(),
                context_data=_blank_context(),
                evidence=[],
                status="STRUCTURAL_DISCOVERY_VUS",
                evidence_lean=det_lean,
            )
        self.assertEqual(out["evidence_lean"], det_lean)

    def test_13_same_variant_cross_source_conflict_does_not_vote(self):
        # UniProt marks K305D pathogenic while ClinVar marks the SAME K305D benign.
        # Must NOT overwrite to benign or move lean to lean_benign.
        ctx = _blank_context(
            gene="PINK1",
            variant="K305E",
            catalogued=[
                {
                    "variant": "K305D",
                    "pos": 305,
                    "wt_aa": "K",
                    "alt_aa": "D",
                    "feature_id": "VAR_999",
                    "classification": "LP/P",
                    "clinical_significance": "Likely pathogenic/Pathogenic (UniProt curated)",
                }
            ],
        )
        phys = _blank_physics(variant="K305E", resseq=305)
        res = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="K305E",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            clinvar_same_pos_records=[
                {
                    "variant": "K305D",
                    "clinical_significance": "Benign",
                    "accession": "VCV000777777.1",
                },
                {
                    "variant": "K305D",
                    "clinical_significance": "Pathogenic",
                    "accession": "VCV000888888.1",
                },
            ],
        )
        self.assertIsNotNone(res)
        self.assertEqual(res["lean"], "abstain")
        self.assertEqual(len(res["related_variants"]), 1)
        row = res["related_variants"][0]
        self.assertEqual(row["variant"], "K305D")
        self.assertIn("conflicting", row["their_classification"].lower())
        self.assertIn("Likely pathogenic/Pathogenic", row["why"])
        self.assertIn("Benign", row["why"])

    def test_14_same_domain_prefers_domain_and_skips_protein_spanning_region(self):
        # Case A: Both a tight Domain (280..320) and a huge Region (1..500) enclose 305.
        # Only variants inside the Domain (310), not outside it (450), should be included.
        catalogued = [
            {"variant": "A310V", "pos": 310, "wt_aa": "A", "alt_aa": "V", "classification": "LP/P"},
            {"variant": "A450V", "pos": 450, "wt_aa": "A", "alt_aa": "V", "classification": "LP/P"},
        ]
        ctx_a = _blank_context(
            gene="PINK1",
            variant="P305L",
            domains=[
                {"type": "Domain", "description": "Kinase core", "start": 280, "end": 320},
                {"type": "Region", "description": "Disordered", "start": 1, "end": 500},
            ],
            catalogued=catalogued,
        )
        ctx_a["uniprot_features_summary"]["sequence_length"] = 581
        res_a = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx_a,
            physics_vector=_blank_physics(variant="P305L", resseq=305),
            corpus_chunks=[],
        )
        self.assertEqual([r["variant"] for r in res_a["related_variants"]], ["A310V"])

        # Case B: Only a protein-spanning Region (1..500 of 581 aa = 86%) encloses 305 -> skipped.
        ctx_b = _blank_context(
            gene="PINK1",
            variant="P305L",
            domains=[{"type": "Region", "description": "Full chain region", "start": 1, "end": 500}],
            catalogued=catalogued,
        )
        ctx_b["uniprot_features_summary"]["sequence_length"] = 581
        res_b = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305L",
            clinical_context=ctx_b,
            physics_vector=_blank_physics(variant="P305L", resseq=305),
            corpus_chunks=[],
        )
        self.assertEqual(res_b["related_variants"], [])

    def test_15_guess1_structural_computational_pathogenic_benign_and_conflict(self):
        # Pathogenic: AM > 0.564
        r_path = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=_blank_context(gene="PINK1", variant="P305W", am_score=0.91),
            physics_vector=_blank_physics(variant="P305W", resseq=305, monomer_ddg=1.4),
            corpus_chunks=[],
        )
        self.assertEqual(r_path["structural_computational_guess"]["lean"], "lean_pathogenic")

        # Benign: AM < 0.34 and non-destabilising ThermoMPNN
        r_ben = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=_blank_context(gene="PINK1", variant="P305W", am_score=0.12),
            physics_vector=_blank_physics(variant="P305W", resseq=305, monomer_ddg=-0.2),
            corpus_chunks=[],
        )
        self.assertEqual(r_ben["structural_computational_guess"]["lean"], "lean_benign")

        # Conflict: AM benign (< 0.34) vs destabilising ThermoMPNN (>= +1.0) -> abstain
        r_conf = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=_blank_context(gene="PINK1", variant="P305W", am_score=0.12),
            physics_vector=_blank_physics(variant="P305W", resseq=305, monomer_ddg=1.8),
            corpus_chunks=[],
        )
        self.assertEqual(r_conf["structural_computational_guess"]["lean"], "abstain")
        self.assertIn("disagree", r_conf["structural_computational_guess"]["statement"].lower())
        self.assertEqual(r_conf["structural_computational_guess"]["signals_used"], [])
        self.assertEqual(len(r_conf["structural_computational_guess"]["disagreeing_signals"]), 2)

        # AlphaMissense pathogenic alone (ThermoMPNN not destabilising, not a helix proline) abstains
        r_am_only = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=_blank_context(gene="PINK1", variant="P305W", am_score=0.91),
            physics_vector=_blank_physics(variant="P305W", resseq=305, monomer_ddg=-0.4),
            corpus_chunks=[],
        )
        self.assertEqual(r_am_only["structural_computational_guess"]["lean"], "abstain")
        self.assertEqual(r_am_only["structural_computational_guess"]["signals_used"], [])
        self.assertTrue(len(r_am_only["structural_computational_guess"]["disagreeing_signals"]) > 0)

        # No AlphaMissense, destabilising ThermoMPNN at a buried helix abstains and explicitly blames missing AlphaMissense
        r_struct = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=_blank_context(gene="PINK1", variant="P305W", am_score=None),
            physics_vector=_blank_physics(variant="P305W", resseq=305, exposure="Buried", sec_struct="Alpha Helix", monomer_ddg=1.6),
            corpus_chunks=[],
        )
        self.assertEqual(r_struct["structural_computational_guess"]["lean"], "abstain")
        self.assertIn("AlphaMissense is unavailable", r_struct["structural_computational_guess"]["statement"])

        # AlphaMissense pathogenic plus a helix proline with non-destabilising ddG (-0.4):
        # cites AlphaMissense + helix proline as drivers, and notes ddG is "not destabilising" (not "stabilising")
        r_pro = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="L305P",
            clinical_context=_blank_context(gene="PINK1", variant="L305P", am_score=0.91),
            physics_vector=_blank_physics(variant="L305P", resseq=305, sec_struct="Alpha Helix", monomer_ddg=-0.4),
            corpus_chunks=[],
        )
        g1_pro = r_pro["structural_computational_guess"]
        self.assertEqual(g1_pro["lean"], "lean_pathogenic")
        self.assertIn("not destabilising) does not agree", g1_pro["statement"])
        self.assertNotIn("stabilising)", g1_pro["statement"].replace("not destabilising)", ""))

        # L346P case: AM=0.988 + helix proline + stabilising ddG (-2.99 <= -1.0):
        # puts -2.99 in a second clause saying stabilising ThermoMPNN does not agree
        r_l346p = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="L346P",
            clinical_context=_blank_context(gene="PINK1", variant="L346P", am_score=0.988),
            physics_vector=_blank_physics(variant="L346P", resseq=346, sec_struct="Alpha Helix", monomer_ddg=-2.99),
            corpus_chunks=[],
        )
        g1_l346p = r_l346p["structural_computational_guess"]
        self.assertEqual(g1_l346p["lean"], "lean_pathogenic")
        self.assertIn("although ThermoMPNN ΔΔG (-2.99 kcal/mol, stabilising) does not agree", g1_l346p["statement"])
        self.assertEqual(len(g1_l346p["signals_used"]), 2)
        self.assertTrue(all("ThermoMPNN" not in s and "WT site" not in s for s in g1_l346p["signals_used"]))
        self.assertEqual(len(g1_l346p["disagreeing_signals"]), 1)
        self.assertIn("does not agree", g1_l346p["disagreeing_signals"][0])

        # Both ThermoMPNN (>= +1.0) and helix proline agree with pathogenic AM -> cite both, no disagreement clause
        r_both = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="L346P",
            clinical_context=_blank_context(gene="PINK1", variant="L346P", am_score=0.95),
            physics_vector=_blank_physics(variant="L346P", resseq=346, sec_struct="Alpha Helix", monomer_ddg=1.5),
            corpus_chunks=[],
        )
        g1_both = r_both["structural_computational_guess"]
        self.assertEqual(g1_both["lean"], "lean_pathogenic")
        self.assertIn("destabilising ThermoMPNN", g1_both["statement"])
        self.assertIn("proline introduced", g1_both["statement"])
        self.assertNotIn("does not agree", g1_both["statement"])

        # Benign AM + stabilising ddG + helix proline -> benign drivers, helix proline in disagreement clause
        r_ben_pro = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="L346P",
            clinical_context=_blank_context(gene="PINK1", variant="L346P", am_score=0.12),
            physics_vector=_blank_physics(variant="L346P", resseq=346, sec_struct="Alpha Helix", monomer_ddg=-1.5),
            corpus_chunks=[],
        )
        g1_ben_pro = r_ben_pro["structural_computational_guess"]
        self.assertEqual(g1_ben_pro["lean"], "lean_benign")
        self.assertIn("stabilising ThermoMPNN ΔΔG (-1.50 kcal/mol)", g1_ben_pro["statement"])
        self.assertIn("although introducing proline in an alpha helix does not agree", g1_ben_pro["statement"])

    def test_16_guess2_closest_known_variant_priority_and_vus_exclusion(self):
        # 1. Closer spatial neighbor (3.5 Å) is VUS -> skipped; next closest (6.2 Å) is Pathogenic -> picked!
        catalogued = [
            {"variant": "A306V", "pos": 306, "wt_aa": "A", "alt_aa": "V", "classification": "US", "clinical_significance": "Uncertain significance (UniProt curated)"},
            {"variant": "G307D", "pos": 307, "wt_aa": "G", "alt_aa": "D", "classification": "LP/P", "clinical_significance": "Likely pathogenic/Pathogenic (UniProt curated)"},
            {"variant": "L400P", "pos": 400, "wt_aa": "L", "alt_aa": "P", "classification": "LB/B", "clinical_significance": "Likely benign/Benign (UniProt curated)"},
        ]
        domains = [{"type": "Domain", "description": "Kinase", "start": 156, "end": 511}]
        ctx = _blank_context(gene="PINK1", variant="P305W", domains=domains, catalogued=catalogued)
        phys = _blank_physics(variant="P305W", resseq=305)

        with tempfile.TemporaryDirectory() as tmpdir:
            pdb_path = os.path.join(tmpdir, "wt.pdb")
            _write_minimal_pdb(
                pdb_path,
                [
                    (305, "PRO", 0.0, 0.0, 0.0),
                    (306, "ALA", 3.5, 0.0, 0.0),  # VUS -> must NOT be chosen
                    (307, "GLY", 6.2, 0.0, 0.0),  # LP/P -> chosen!
                    (400, "LEU", 25.0, 0.0, 0.0), # same-domain only -> never Guess 2
                ],
            )
            res = evidence_lean.build_evidence_lean(
                gene="PINK1",
                variant="P305W",
                clinical_context=ctx,
                physics_vector=phys,
                corpus_chunks=[],
                pdb_path=pdb_path,
            )
        g2 = res["closest_known_variant_guess"]
        self.assertEqual(g2["lean"], "lean_pathogenic")
        self.assertEqual(g2["reference_variant"], "G307D")
        self.assertEqual(g2["tier"], "spatial_neighbor")
        self.assertAlmostEqual(g2["distance_angstrom"], 6.2, places=1)
        self.assertIn("G307D", g2["statement"])
        self.assertIn("6.2 Å", g2["statement"])

        # 2. Only same-domain variants (no PDB / no same-position) -> Guess 2 abstains
        res_dom = evidence_lean.build_evidence_lean(
            gene="PINK1",
            variant="P305W",
            clinical_context=ctx,
            physics_vector=phys,
            corpus_chunks=[],
            pdb_path=None,
        )
        self.assertEqual(res_dom["closest_known_variant_guess"]["lean"], "abstain")
        self.assertIsNone(res_dom["closest_known_variant_guess"]["reference_variant"])

    def test_17_clingen_blank_node_and_lovd_gene_level_entries_are_rejected(self):
        import fetch_context

        class _FakeResp:
            def __init__(self, payload, status_code=200):
                self._payload = payload
                self.status_code = status_code

            def json(self):
                return self._payload

        # ClinGen blank node "_:PA" must return None
        with patch.object(fetch_context.requests, "get", return_value=_FakeResp({"@id": "_:PA"})):
            self.assertIsNone(fetch_context.get_clingenreg_allele("PINK1", "E240R"))

        # LOVD gene-level variants that do NOT match E240R must return None
        lovd_unrelated = [
            {"symbol": "PINK1", "variants_on_transcripts": {"NM_032409.2": {"protein": "p.(Leu347Pro)"}}},
            {"symbol": "PINK1", "variants_on_transcripts": {"NM_032409.2": {"protein": "p.(Glu240Lys)"}}},
        ]
        fetch_context._reset_lovd_host_state()
        with patch.object(fetch_context.requests, "get", return_value=_FakeResp(lovd_unrelated)):
            self.assertIsNone(fetch_context.get_lovd_variants("PINK1", "E240R"))

        # LOVD record that DOES match E240R is kept (count = 1, not 3)
        lovd_with_match = lovd_unrelated + [
            {"symbol": "PINK1", "variants_on_transcripts": {"NM_032409.2": {"protein": "p.(Glu240Arg)"}}}
        ]
        with patch.object(fetch_context.requests, "get", return_value=_FakeResp(lovd_with_match)):
            matched = fetch_context.get_lovd_variants("PINK1", "E240R")
        self.assertIsNotNone(matched)
        self.assertEqual(matched["variants_found"], 1)


if __name__ == "__main__":
    unittest.main()

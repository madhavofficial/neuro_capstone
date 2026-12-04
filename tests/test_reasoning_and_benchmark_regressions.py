"""
Regression Test Suite for NeuroCapstone:
1. Reasoning import/API failure gracefully falls back without 500 or UnboundLocalError.
2. Empty inputs never yield fabricated pathogenic disease claims or invented metrics.
3. Invented PMIDs are removed from every output field (free text narrative, cited_pmids, experimental_highlights).
4. Benchmark `physics_only` actually invokes the real physics stage.
"""

import sys
import unittest
from pathlib import Path
from unittest.mock import patch, MagicMock

# Ensure project root is in sys.path
root_dir = Path(__file__).resolve().parent.parent
if str(root_dir) not in sys.path:
    sys.path.insert(0, str(root_dir))

backend_dir = root_dir / "User Interface" / "backend"
if str(backend_dir) not in sys.path:
    sys.path.insert(0, str(backend_dir))

from reasoning_engine import (
    _fallback_reasoning,
    clean_and_parse_json,
    construct_reasoning_prompt,
    validate_and_sanitize_reasoning,
    sanitize_narrative_pmids,
    generate_reasoning,
)


class TestReasoningAndBenchmarkRegressions(unittest.TestCase):

    def test_empty_inputs_never_yield_pathogenic_or_invented_claims(self):
        """Test 2: Empty inputs must return VUS/INSUFFICIENT_EVIDENCE, never invent diseases or metrics."""
        res = _fallback_reasoning(
            gene="TEST",
            variant="A1V",
            physics_data=None,
            context_data=None,
            evidence=[],
            status="NULL_RESULTS",
            source_note="Test Fallback",
        )

        structured = res["structured_data"]
        narrative = res["unstructured_verdict"]

        # 1. Verdict badge must be VUS or INSUFFICIENT_EVIDENCE
        self.assertEqual(structured["verdict_badge"], "VUS / INSUFFICIENT_EVIDENCE")
        self.assertIn("Insufficient", structured["confidence_assessment"])

        # 2. No fabricated disease claims (e.g. Parkinson, Lewy Body)
        diseases = [p["disease"].lower() for p in structured["clinical_phenotypes"]]
        self.assertFalse(any("parkinson" in d for d in diseases))
        self.assertFalse(any("lewy" in d for d in diseases))
        self.assertNotIn("parkinson", narrative.lower())
        self.assertNotIn("lewy", narrative.lower())

        # 3. Structural biophysics metrics must be marked Unavailable
        mech = structured["molecular_mechanism"]
        self.assertEqual(mech["affected_motif"], "Unavailable")
        self.assertIn("Unavailable", mech["key_disruption"])
        self.assertIn("unavailable", narrative.lower())

        # 4. Citations and highlights must be empty
        self.assertEqual(structured["cited_pmids"], [])
        self.assertEqual(structured["experimental_highlights"], [])

    def test_clinvar_exact_match_preserved_honestly(self):
        """Test 2b: ClinVar exact match is preserved and distinguished from model inference."""
        context_data = {
            "clinvar": {
                "variant_match": True,
                "clinical_significance": "Pathogenic",
                "conditions": ["Early-onset dystonia"],
            }
        }
        res = _fallback_reasoning(
            gene="DYT1",
            variant="GAG_del",
            physics_data=None,
            context_data=context_data,
            evidence=[],
            status="SUCCESS",
            source_note="Test Fallback",
        )

        structured = res["structured_data"]
        narrative = res["unstructured_verdict"]

        self.assertEqual(structured["verdict_badge"], "CLINVAR_PATHOGENIC")
        self.assertIn("ClinVar", structured["confidence_assessment"])
        self.assertTrue(any("Early-onset dystonia" in p["disease"] for p in structured["clinical_phenotypes"]))
        self.assertIn("Early-onset dystonia", narrative)

    def test_invented_pmids_removed_from_all_output_fields(self):
        """Test 3: Invented PMIDs are stripped from free-text narrative, cited_pmids, and highlights."""
        genuine_evidence = [
            {"pmid": "11111111", "title": "Real study 1", "text": "Finding 1"},
            {"pmid": "22222222", "title": "Real study 2", "text": "Finding 2"},
        ]

        # LLM output contains genuine (11111111) and invented (99999999, 88888888) PMIDs
        raw_narrative = (
            "Study [PMID: 11111111] found proteostasis deficits. "
            "Another study [PMID: 99999999] reported fabricated results. "
            "Also PMID: 88888888 claimed ungrounded effects."
        )
        raw_structured = {
            "cited_pmids": ["11111111", "99999999", "88888888"],
            "experimental_highlights": [
                {"system": "iPSC model", "finding": "Valid finding", "pmid": "11111111"},
                {"system": "Fabricated model", "finding": "Fake finding", "pmid": "99999999"},
            ],
        }

        sanitized_narrative, sanitized_structured = validate_and_sanitize_reasoning(
            raw_narrative, raw_structured, genuine_evidence
        )

        # 1. Free-text narrative: invented PMIDs are stripped
        self.assertIn("[PMID: 11111111]", sanitized_narrative)
        self.assertNotIn("99999999", sanitized_narrative)
        self.assertNotIn("88888888", sanitized_narrative)

        # 2. cited_pmids: only genuine PMIDs preserved
        self.assertEqual(sanitized_structured["cited_pmids"], ["11111111"])

        # 3. experimental_highlights: invalid PMID set to None
        highlights = sanitized_structured["experimental_highlights"]
        self.assertEqual(highlights[0]["pmid"], "11111111")
        self.assertIsNone(highlights[1]["pmid"])

    def test_api_reasoning_failure_gracefully_returns_response(self):
        """Test 1: If reasoning engine throws an exception, api handles it without UnboundLocalError / 500."""
        from fastapi.testclient import TestClient
        import api

        client = TestClient(api.app)

        # Mock run_pipeline to return immediately
        with patch("api.run_pipeline") as mock_pipe, \
             patch("reasoning_engine.generate_reasoning", side_effect=RuntimeError("Reasoning API exploded")):
            
            mock_pipe.return_value = (None, None, None)

            response = client.post("/analyze", json={"gene": "SNCA", "variant": "A53T"})
            self.assertEqual(response.status_code, 200)
            data = response.json()
            self.assertEqual(data["gene"], "SNCA")
            self.assertEqual(data["variant"], "A53T")
            # Clinical narrative was populated by fallback builders despite reasoning failure
            self.assertIsNotNone(data["clinical_narrative"])
            self.assertGreater(len(data["clinical_narrative"]), 0)

    def test_benchmark_physics_only_invokes_physics_stage(self):
        """Test 4: Benchmark physics_only actually executes real physics without empty mock deltas."""
        from benchmark.benchmark import default_pipeline

        with patch("pipeline.run_pipeline") as mock_run_pipe, \
             patch("assemble_payload.run") as mock_assemble:

            mock_run_pipe.return_value = ("/fake/path.pdb", None, "/fake/analysis.json")
            mock_assemble.return_value = {"status": "SUCCESS", "physics_vector": {"deltas": {"delta_volume": 25.0}}}

            with patch("pathlib.Path.read_text", return_value='{"deltas": {"delta_volume": 25.0}}'):
                payload = default_pipeline("SNCA", "A53T", ablation="physics_only")

                # Verify run_pipeline was called with run_structure=True and run_analysis=True
                mock_run_pipe.assert_called_once()
                _, kwargs = mock_run_pipe.call_args
                self.assertTrue(kwargs.get("run_structure"))
                self.assertTrue(kwargs.get("run_analysis"))
                self.assertFalse(kwargs.get("run_context"))
                self.assertFalse(kwargs.get("run_fetch_literature"))

    def test_none_context_fields_do_not_crash_prompt_or_fallback(self):
        """Regression: clinvar=None / alphamissense_sniper=None must not raise AttributeError."""
        context_data = {"clinvar": None, "alphamissense_sniper": None}
        physics_data = {
            "deltas": {"delta_volume": 27.5, "delta_charge": 0, "delta_hydrophobicity": -2.5},
            "structural_context_wt": {"sasa": 51.5, "exposure": "Exposed", "plddt_confidence": 89.62},
            "monomer_ddg": -0.21,
        }
        prompt = construct_reasoning_prompt("SNCA", "A53T", physics_data, context_data, [], status="STRUCTURAL_DISCOVERY_VUS")
        self.assertIn("89.62", prompt)
        self.assertIn("-0.21 kcal/mol", prompt)
        self.assertIn("STRUCTURAL_DISCOVERY_VUS", prompt)
        self.assertIn("SYSTEM DIRECTIVE — STRUCTURAL_DISCOVERY_VUS:", prompt)
        self.assertIn("ThT aggregation assay", prompt)

        custom_prompt = construct_reasoning_prompt(
            "SNCA", "A53T", physics_data, context_data, [], status="SUCCESS", llm_directive="CUSTOM_DIRECTIVE_TOKEN"
        )
        self.assertIn("CUSTOM_DIRECTIVE_TOKEN", custom_prompt)

        res = _fallback_reasoning("SNCA", "A53T", physics_data, context_data, [], status="STRUCTURAL_DISCOVERY_VUS", source_note="test")
        self.assertEqual(res["structured_data"]["verdict_badge"], "VUS / INSUFFICIENT_EVIDENCE")
        self.assertIn("-0.21 kcal/mol", res["unstructured_verdict"])

    def test_conflicting_clinvar_is_not_classified_pathogenic(self):
        """Regression: ClinVar 'Conflicting classifications of pathogenicity' must map to VUS, not CLINVAR_PATHOGENIC."""
        context_data = {
            "clinvar": {
                "variant_match": True,
                "scope": "exact_variant",
                "clinical_significance": "Conflicting classifications of pathogenicity",
                "conditions": ["Autosomal dominant Parkinson disease 8"],
            },
            "alphamissense_sniper": {"score": 0.5756, "verdict": "Pathogenic"},
        }
        res = _fallback_reasoning("LRRK2", "L119P", None, context_data, [], status="SUCCESS", source_note="test")
        self.assertEqual(res["structured_data"]["verdict_badge"], "VUS")
        self.assertNotIn("PATHOGENIC", res["structured_data"]["verdict_badge"])

        prompt = construct_reasoning_prompt("LRRK2", "L119P", None, context_data, [])
        self.assertIn("Score 0.5756 (Pathogenic)", prompt)

    def test_pmid_sanitization_covers_lowercase_multi_urls_and_structured_fields(self):
        """Regression: lowercase pmid, multi-PMID brackets, PubMed URLs, and structured fields are sanitized."""
        evidence = [{"pmid": "11111111", "title": "Real", "text": "Real"}]
        narrative = (
            "Confirmed by [PMIDs: 11111111, 99999999], lowercase pmid: 88888888, "
            "and https://pubmed.ncbi.nlm.nih.gov/77777777/."
        )
        structured = {
            "executive_bottom_line": "Pathogenic [PMID: 11111111] and fake pmid 66666666.",
            "molecular_mechanism": {
                "key_disruption": "Helix break",
                "biophysical_rationale": "See [PMID: 55555555] and [PMID: 11111111].",
                "affected_motif": "N-term",
            },
            "cited_pmids": ["11111111", "99999999"],
            "experimental_highlights": [],
        }
        clean_narr, clean_struct = validate_and_sanitize_reasoning(narrative, structured, evidence)
        self.assertIn("[PMID: 11111111]", clean_narr)
        for fake in ("99999999", "88888888", "77777777"):
            self.assertNotIn(fake, clean_narr)
        self.assertNotIn("66666666", clean_struct["executive_bottom_line"])
        self.assertIn("[PMID: 11111111]", clean_struct["executive_bottom_line"])
        self.assertNotIn("55555555", clean_struct["molecular_mechanism"]["biophysical_rationale"])
        self.assertEqual(clean_struct["cited_pmids"], ["11111111"])

    def test_clean_and_parse_json_rejects_non_dict(self):
        self.assertIsNone(clean_and_parse_json('["not", "a", "dict"]'))
        self.assertEqual(clean_and_parse_json('<think>unfinished thinking... {"a": 1}'), None)
        self.assertEqual(clean_and_parse_json('<think>done</think>\n```json\n{"a": 1}\n```'), {"a": 1})


if __name__ == "__main__":
    unittest.main()

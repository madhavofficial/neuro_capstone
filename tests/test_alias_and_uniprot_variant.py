"""Unit tests for mature-chain/isoform alias expansion and UniProt curated VAR_* evidence."""

import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import assemble_payload
import fetch_context
import nlp_formation
import pipeline
import reasoning_engine
import vector_engine


def _sod1_uniprot_entry():
    return {
        "primaryAccession": "P00441",
        "comments": [
            {
                "commentType": "DISEASE",
                "disease": {
                    "acronym": "ALS1",
                    "diseaseId": "Amyotrophic lateral sclerosis 1",
                },
                # Gene-level disease PMIDs must NEVER leak into uniprot_variant["pmids"]
                "evidences": [{"source": "PubMed", "id": "99999999"}],
            }
        ],
        "features": [
            {
                "type": "Initiator methionine",
                "location": {"start": {"value": 1}, "end": {"value": 1}},
                "description": "Removed",
            },
            {
                "type": "Chain",
                "location": {"start": {"value": 2}, "end": {"value": 154}},
                "description": "Superoxide dismutase [Cu-Zn]",
            },
            {
                "type": "Natural variant",
                "featureId": "VAR_007132",
                "location": {"start": {"value": 8}, "end": {"value": 8}},
                "description": "in ALS1; dbSNP:rs1568807330",
                "featureCrossReferences": [{"database": "dbSNP", "id": "rs1568807330"}],
                "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "7980516"}],
                "alternativeSequence": {"originalSequence": "V", "alternativeSequences": ["E"]},
            },
        ],
    }


def _ttr_uniprot_entry():
    return {
        "primaryAccession": "P02766",
        "comments": [
            {
                "commentType": "DISEASE",
                "disease": {
                    "acronym": "AMYLD1",
                    "diseaseId": "Amyloidosis, hereditary, transthyretin-related",
                },
            }
        ],
        "features": [
            {
                "type": "Signal",
                "location": {"start": {"value": 1}, "end": {"value": 20}},
                "description": "",
            },
            {
                "type": "Chain",
                "location": {"start": {"value": 21}, "end": {"value": 147}},
                "description": "Transthyretin",
            },
            {
                "type": "Natural variant",
                "featureId": "VAR_007554",
                "location": {"start": {"value": 50}, "end": {"value": 50}},
                "description": "in AMYLD1; amyloid polyneuropathy; dbSNP:rs28933979",
                "featureCrossReferences": [{"database": "dbSNP", "id": "rs28933979"}],
                "evidences": [{"source": "PubMed", "id": "12050338"}],
                "alternativeSequence": {"originalSequence": "V", "alternativeSequences": ["M"]},
            },
            {
                "type": "Natural variant",
                "featureId": "VAR_007550",
                "location": {"start": {"value": 26}, "end": {"value": 26}},
                "description": "in dbSNP:rs1800458",
                "featureCrossReferences": [{"database": "dbSNP", "id": "rs1800458"}],
                "evidences": [{"source": "PubMed", "id": "10211412"}],
                "alternativeSequence": {"originalSequence": "G", "alternativeSequences": ["S"]},
            },
        ],
    }


def _mapt_vep_record():
    return {
        "seq_region_name": "17",
        "start": 46018675,
        "allele_string": "C/T",
        "strand": 1,
        "transcript_consequences": [
            {
                "gene_symbol": "MAPT",
                "biotype": "protein_coding",
                "transcript_id": "ENST00000262410",
                "hgvsp": "ENSP00000262410.6:p.Ser744Leu",
                "canonical": 1,
                "mane_select": "NM_001377265.1",
                "appris": "A2",
                "tsl": 1,
            },
            {
                "gene_symbol": "MAPT",
                "biotype": "protein_coding",
                "transcript_id": "ENST00000351559",
                "hgvsp": "ENSP00000303214.7:p.Ser352Leu",
                "appris": "A2",
                "tsl": 1,
            },
            {
                "gene_symbol": "MAPT",
                "biotype": "protein_coding",
                "transcript_id": "ENST00000571987",
                "hgvsp": "ENSP00000458742.1:p.Ser669Leu",
                "appris": "A2",
                "tsl": 5,
            },
            {
                "gene_symbol": "MAPT",
                "biotype": "nonsense_mediated_decay",
                "transcript_id": "ENST00000703978",
                "hgvsp": "ENSP00000515600.1:p.Ser999Leu",
                "tsl": 1,
            },
        ],
    }


class TestMatureChainAndIsoformAliases(unittest.TestCase):
    def test_sod1_v8e_expands_to_v7e_via_cleaved_initiator_met(self):
        aliases = fetch_context.build_variant_protein_aliases(
            "V8E", uniprot_data=_sod1_uniprot_entry()
        )
        self.assertEqual(aliases["canonical"], "V8E")
        self.assertEqual(aliases["mature_chain_aliases"], ["V7E"])
        self.assertIn("V7E", aliases["all_aliases"])
        self.assertIn("Val7Glu", aliases["all_aliases_3letter"])
        self.assertIn("p.Val7Glu", aliases["all_aliases_3letter"])

    def test_ttr_v50m_expands_to_v30m_via_signal_peptide(self):
        aliases = fetch_context.build_variant_protein_aliases(
            "V50M", uniprot_data=_ttr_uniprot_entry()
        )
        self.assertEqual(aliases["canonical"], "V50M")
        self.assertEqual(aliases["mature_chain_aliases"], ["V30M"])
        self.assertIn("V30M", aliases["all_aliases"])
        self.assertIn("Val30Met", aliases["all_aliases_3letter"])

    def test_mapt_s669l_expands_to_s744l_and_s352l_via_vep_isoforms(self):
        isoforms = fetch_context.extract_vep_isoform_aliases(
            _mapt_vep_record(), "MAPT", "S", 669, "L"
        )
        self.assertEqual(isoforms[0], "S744L")
        self.assertIn("S352L", isoforms)
        self.assertNotIn("S669L", isoforms)
        self.assertNotIn("S999L", isoforms)  # nonsense_mediated_decay filtered out

        aliases = fetch_context.build_variant_protein_aliases(
            "S669L", genomic_mapping={"isoform_aliases": isoforms}
        )
        self.assertEqual(aliases["isoform_aliases"], ["S744L", "S352L"])
        self.assertIn("S352L", aliases["all_aliases"])
        self.assertIn("Ser352Leu", aliases["all_aliases_3letter"])

    def test_nlp_formation_and_literature_query_include_aliases_without_verdict_leak(self):
        clinical_context = {
            "gene": "SOD1",
            "variant": "V8E",
            "variant_aliases": {
                "canonical": "V8E",
                "mature_chain_aliases": ["V7E"],
                "isoform_aliases": [],
                "all_aliases": ["V8E", "V7E"],
            },
            "uniprot_variant": fetch_context.extract_uniprot_variant_annotation(
                _sod1_uniprot_entry(), "V8E"
            ),
        }
        physics = {
            "variant": "V8E",
            "comparison_view": {"residue": {"wt": "VAL", "mut": "GLU"}},
            "deltas": {"delta_volume": 15.0, "delta_hydrophobicity": -7.7, "delta_charge": -1.0},
            "structural_context_wt": {
                "sasa": 3.0,
                "exposure": "Buried",
                "secondary_structure": "Beta Sheet",
                "plddt_confidence": 96.0,
            },
        }
        query, hints = nlp_formation.create_nlp_query(
            physics, clinical_context=clinical_context, gene="SOD1"
        )
        self.assertIn("V7E", query)
        self.assertIn("rs1568807330", query)
        self.assertIn("Amyotrophic lateral sclerosis 1", query)
        self.assertNotIn("LP/P", query)
        self.assertNotIn("Pathogenic", query)
        self.assertIn("V7E", hints)
        self.assertIn("Val7Glu", hints)
        self.assertIn("p.Val7Glu", hints)

        epmc_q = pipeline._literature_query(
            "SOD1", "V8E", aliases=pipeline.extract_variant_aliases(clinical_context, "V8E")
        )
        self.assertEqual(epmc_q, '"SOD1" AND ("V8E" OR "V7E")')

    def test_vector_engine_rerank_boosts_mature_chain_alias_in_title_or_chunk(self):
        candidates = [
            {
                "chunk_id": "v7e_paper",
                "title": "Familial ALS caused by the SOD1 V7E mutation",
                "chunk": "Patients carrying the V7E substitution developed rapid motor neuron loss.",
            },
            {
                "chunk_id": "unrelated",
                "title": "General SOD1 structure review",
                "chunk": "Superoxide dismutase folds as a beta-barrel homodimer.",
            },
        ]
        fake_ce = MagicMock()
        fake_ce.predict.return_value = [-0.5, -0.2]

        ranked = vector_engine.rerank(
            "SOD1 V8E (Val8Glu, V7E)",
            candidates,
            fake_ce,
            keyword_boost_hints=["V8E", "Val8Glu", "V7E", "Val7Glu"],
        )
        self.assertEqual(ranked[0]["chunk_id"], "v7e_paper")
        self.assertGreater(ranked[0]["rerank_score"], ranked[1]["rerank_score"])


class TestUniProtCuratedVariantExtraction(unittest.TestCase):
    def test_extracts_sod1_var_007132_lp_p_and_variant_only_pmids(self):
        ann = fetch_context.extract_uniprot_variant_annotation(_sod1_uniprot_entry(), "V8E")
        self.assertIsNotNone(ann)
        self.assertEqual(ann["feature_id"], "VAR_007132")
        self.assertEqual(ann["classification"], "LP/P")
        self.assertTrue(ann["variant_match"])
        self.assertEqual(ann["scope"], "exact_variant")
        self.assertEqual(ann["pmids"], ["7980516"])
        self.assertNotIn("99999999", ann["pmids"])  # gene-level PMID excluded
        self.assertEqual(ann["dbsnp_id"], "rs1568807330")
        self.assertIn("Amyotrophic lateral sclerosis 1 (ALS1)", ann["diseases"])

    def test_extracts_ttr_benign_lb_b_without_misclassifying_pathogenic(self):
        ann = fetch_context.extract_uniprot_variant_annotation(_ttr_uniprot_entry(), "G26S")
        self.assertIsNotNone(ann)
        self.assertEqual(ann["feature_id"], "VAR_007550")
        self.assertEqual(ann["classification"], "LB/B")
        self.assertEqual(ann["diseases"], [])
        self.assertEqual(ann["pmids"], ["10211412"])

    def test_pipeline_combines_uniprot_and_dbsnp_pmids(self):
        ctx = {
            "uniprot_variant": {
                "variant_match": True,
                "pmids": ["7980516", "14595660"],
            },
            "dbsnp": {
                "dbsnp_data": {"citations": [7980516, 12345678]},
            },
        }
        self.assertEqual(
            pipeline.extract_context_citation_pmids(ctx),
            ["7980516", "14595660", "12345678"],
        )

    def test_assemble_payload_and_reasoning_treat_uniprot_lp_p_as_exact_variant(self):
        uniprot_var = fetch_context.extract_uniprot_variant_annotation(
            _sod1_uniprot_entry(), "V8E"
        )
        ctx = {
            "clinvar": {
                "scope": "gene_level",
                "variant_match": False,
                "clinical_significance": "Gene has pathogenic variants in ClinVar",
            },
            "uniprot_variant": uniprot_var,
        }
        matrix = assemble_payload.build_confidence_matrix(
            {"deltas": {"delta_volume": 15.0}}, "SUCCESS", ctx
        )
        self.assertEqual(matrix["clinical_context"], "HIGH")
        self.assertEqual(matrix["clinical_context_scope"], "EXACT_VARIANT")

        prompt = reasoning_engine.construct_reasoning_prompt(
            "SOD1", "V8E", None, ctx, [{"pmid": "7980516", "title": "V7E ALS", "text": "V7E causes ALS."}]
        )
        self.assertIn("VAR_007132", prompt)
        self.assertIn("LP/P", prompt)
        self.assertIn("Amyotrophic lateral sclerosis 1 (ALS1)", prompt)

        fallback = reasoning_engine._fallback_reasoning(
            "SOD1",
            "V8E",
            None,
            ctx,
            [{"pmid": "7980516", "title": "V7E ALS", "text": "V7E causes ALS."}],
            status="SUCCESS",
            source_note="test",
        )
        self.assertEqual(fallback["structured_data"]["verdict_badge"], "UNIPROT_PATHOGENIC")
        self.assertIn("VAR_007132", fallback["unstructured_verdict"])
        self.assertIn("7980516", fallback["structured_data"]["cited_pmids"])


if __name__ == "__main__":
    unittest.main()

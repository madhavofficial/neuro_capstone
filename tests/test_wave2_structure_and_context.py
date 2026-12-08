"""Unit tests for Wave 2 fixes in analyze_structure.py, thermompnn_s669.py, and fetch_context.py."""

import os
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure

PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if PROJECT_ROOT not in sys.path:
    sys.path.insert(0, PROJECT_ROOT)

import analyze_structure
import fetch_context
from benchmark.thermompnn_s669 import resolve_sequence_index


def _make_atom(name: str, coord: tuple[float, float, float], bfactor: float = 90.0) -> Atom:
    return Atom(
        name=name,
        coord=np.array(coord, dtype=np.float32),
        bfactor=bfactor,
        occupancy=1.0,
        altloc=" ",
        fullname=f" {name:<3}",
        serial_number=1,
        element=name[0],
    )


def _make_residue(resname: str, resseq: int, atoms: dict[str, tuple[float, float, float]], icode: str = " ") -> Residue:
    res = Residue((" ", resseq, icode), resname, "")
    for name, coord in atoms.items():
        res.add(_make_atom(name, coord))
    return res


def _build_structure(residues: list[Residue], chain_id: str = "A") -> Structure:
    structure = Structure("test")
    model = Model(0)
    chain = Chain(chain_id)
    for res in residues:
        chain.add(res)
    model.add(chain)
    structure.add(model)
    return structure


class TestAnalyzeStructureWave2(unittest.TestCase):
    def test_hbond_geometry_accepts_linear_and_tetrahedral_rejects_backward(self):
        cb = _make_atom("CB", (0.0, 0.0, 0.0))
        og = _make_atom("OG", (1.4, 0.0, 0.0))
        # Linear acceptor ahead of OG (angle CB-OG...A = 180 deg)
        acc_linear = _make_atom("O", (4.2, 0.0, 0.0))
        # Tetrahedral acceptor (~109.5 deg from CB-OG)
        acc_tetra = _make_atom("O", (2.3, 2.6, 0.0))
        # Backward acceptor behind OG toward CB (< 90 deg)
        acc_backward = _make_atom("O", (0.4, 1.0, 0.0))

        self.assertTrue(analyze_structure._check_hbond_geometry(og, acc_linear, cb))
        self.assertTrue(analyze_structure._check_hbond_geometry(og, acc_tetra, cb))
        self.assertFalse(analyze_structure._check_hbond_geometry(og, acc_backward, cb))
        # Degenerate fallback (no heavy atom) returns True
        self.assertTrue(analyze_structure._check_hbond_geometry(og, acc_backward, og))

    def test_proline_backbone_n_is_not_hbond_donor(self):
        pro = _make_residue("PRO", 10, {"N": (0, 0, 0), "CA": (1.4, 0, 0), "C": (2.5, 1.0, 0), "O": (2.5, 2.2, 0)})
        ala = _make_residue("ALA", 11, {"N": (0, 0, 0), "CA": (1.4, 0, 0), "C": (2.5, 1.0, 0), "O": (2.5, 2.2, 0)})

        pro_donors, pro_acceptors = analyze_structure._get_hbond_donors_acceptors(pro)
        ala_donors, _ = analyze_structure._get_hbond_donors_acceptors(ala)

        self.assertEqual([a.get_name() for a, _ in pro_donors], [])
        self.assertEqual([a.get_name() for a, _ in pro_acceptors], ["O"])
        self.assertEqual([a.get_name() for a, _ in ala_donors], ["N"])

    def test_backbone_hbonds_not_counted_as_lost_for_polar_to_nonpolar(self):
        # SER 10 has a backbone N-H hydrogen bond to ALA 11's backbone O,
        # and NO side-chain H-bond (OG is far away).
        ser = _make_residue(
            "SER",
            10,
            {
                "CA": (0.0, 0.0, 0.0),
                "N": (1.4, 0.0, 0.0),
                "C": (-1.0, 1.0, 0.0),
                "O": (-1.0, 2.2, 0.0),
                "CB": (0.0, -1.5, 0.0),
                "OG": (0.0, -2.9, 0.0),
            },
        )
        # Place neighbor O linearly ahead of SER N (2.8 Å)
        ala = _make_residue(
            "ALA",
            11,
            {
                "CA": (6.0, 0.0, 0.0),
                "C": (5.4, 0.0, 0.0),
                "O": (4.2, 0.0, 0.0),
            },
        )
        structure = _build_structure([ser, ala])

        # SER -> ALA keeps backbone N-H intact => 0 H-bonds lost
        res_ala = analyze_structure.get_interactions(structure, 0, "A", 10, "SER", "ALA")
        self.assertEqual(res_ala["h_bonds_lost_est"], 0)

        # SER -> PRO loses backbone N-H => 1 H-bond lost
        res_pro = analyze_structure.get_interactions(structure, 0, "A", 10, "SER", "PRO")
        self.assertEqual(res_pro["h_bonds_lost_est"], 1)

    def test_salt_bridge_gain_only_on_neutral_or_charge_flip(self):
        # Target at (0,0,0), GLU neighbor at (5,0,0) (< 8 Å CA-CA)
        target = _make_residue("ARG", 10, {"CA": (0.0, 0.0, 0.0), "NH1": (2.0, 0.0, 0.0)})
        glu = _make_residue("GLU", 11, {"CA": (5.0, 0.0, 0.0), "OE1": (4.5, 0.0, 0.0)})
        structure = _build_structure([target, glu])

        # Same-sign ARG -> LYS must NOT report gained salt bridges
        same_sign = analyze_structure.get_interactions(structure, 0, "A", 10, "ARG", "LYS")
        self.assertEqual(same_sign["salt_bridges_gained"], [])
        self.assertEqual(same_sign["salt_bridges_gained_potential"], [])

        # Charge-flipping ASP -> ARG records CA-proximity candidate under
        # salt_bridges_gained_potential (not observed salt_bridges_gained)
        flip = analyze_structure.get_interactions(structure, 0, "A", 10, "ASP", "ARG")
        self.assertEqual(flip["salt_bridges_gained"], [])
        self.assertIn("GLU11", flip["salt_bridges_gained_potential"])

        # HIP is in CHARGED_ATOMS; generic HIS and neutral HSD/HSE are excluded from _POSITIVE_RESIDUES
        self.assertIn("HIP", analyze_structure.CHARGED_ATOMS)
        self.assertIn("HIP", analyze_structure._POSITIVE_RESIDUES)
        self.assertNotIn("HIS", analyze_structure._POSITIVE_RESIDUES)
        self.assertNotIn("HSD", analyze_structure._POSITIVE_RESIDUES)
        self.assertNotIn("HSE", analyze_structure._POSITIVE_RESIDUES)

    def test_wt_residue_verification_rejects_mismatch(self):
        # Minimal valid PDB with GLY at residue 53
        pdb_text = (
            "ATOM      1  N   GLY A  53       0.000   0.000   0.000  1.00 90.00           N\n"
            "ATOM      2  CA  GLY A  53       1.458   0.000   0.000  1.00 90.00           C\n"
            "ATOM      3  C   GLY A  53       2.009   1.420   0.000  1.00 90.00           C\n"
            "ATOM      4  O   GLY A  53       1.251   2.390   0.000  1.00 90.00           O\n"
            "END\n"
        )
        with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as tmp:
            tmp.write(pdb_text)
            pdb_path = tmp.name

        try:
            # Requesting A53T on a GLY53 PDB must fail verification and return None
            self.assertIsNone(analyze_structure.analyze_protein(pdb_path, "A53T", verbose=False))

            # Requesting G53P on a GLY53 PDB succeeds, flags Glycine Flexibility Lost,
            # and includes salt_bridges_gained_potential in stability_audit
            result = analyze_structure.analyze_protein(pdb_path, "G53P", verbose=False)
            self.assertIsNotNone(result)
            self.assertEqual(result["stability_audit"]["backbone_strain"], "Glycine Flexibility Lost")
            self.assertIn("salt_bridges_gained_potential", result["stability_audit"])
        finally:
            os.remove(pdb_path)

    def test_analyze_variant_pair_verifies_mutant_residue(self):
        wt_pdb = (
            "ATOM      1  N   ALA A  53       0.000   0.000   0.000  1.00 90.00           N\n"
            "ATOM      2  CA  ALA A  53       1.458   0.000   0.000  1.00 90.00           C\n"
            "ATOM      3  C   ALA A  53       2.009   1.420   0.000  1.00 90.00           C\n"
            "ATOM      4  O   ALA A  53       1.251   2.390   0.000  1.00 90.00           O\n"
            "END\n"
        )
        with tempfile.NamedTemporaryFile("w", suffix=".pdb", delete=False) as f_wt:
            f_wt.write(wt_pdb)
            wt_path = f_wt.name
        try:
            # Passing unchanged WT PDB as mutant PDB for A53T must raise ValueError
            with self.assertRaises(ValueError) as ctx:
                analyze_structure.analyze_variant_pair(wt_path, wt_path, "A53T")
            self.assertIn("Mutant residue mismatch", str(ctx.exception))
        finally:
            os.remove(wt_path)

    def test_find_residue_prefers_blank_insertion_code(self):
        res_ins = _make_residue("ALA", 53, {"CA": (0, 0, 0)}, icode="A")
        res_canon = _make_residue("GLY", 53, {"CA": (1, 0, 0)}, icode=" ")
        structure = _build_structure([res_ins, res_canon])
        found = analyze_structure.find_residue_by_resseq(structure[0]["A"], 53)
        self.assertIs(found, res_canon)


class TestThermoMPNNIndexResolution(unittest.TestCase):
    def test_ungapped_mismatch_returns_none_never_shifts_to_adjacent(self):
        # Position 2 is 'B', adjacent position 3 is 'A'. Asking for A2C must return None!
        seq = "ABAC"
        resn_list = ["1", "2", "3", "4"]
        self.assertIsNone(resolve_sequence_index(seq, resn_list, 2, "A"))
        self.assertEqual(resolve_sequence_index(seq, resn_list, 2, "B"), 1)

    def test_gapped_sequence_counts_only_preceding_gaps(self):
        # Gaps at index 1 and 4; resn_list lists only present residues
        seq = "A-BC-D"
        resn_list = ["1", "3", "4", "6"]
        self.assertEqual(resolve_sequence_index(seq, resn_list, 1, "A"), 0)
        self.assertEqual(resolve_sequence_index(seq, resn_list, 3, "B"), 2)
        self.assertEqual(resolve_sequence_index(seq, resn_list, 4, "C"), 3)
        self.assertEqual(resolve_sequence_index(seq, resn_list, 6, "D"), 5)
        # Wrong WT at gapped position still returns None
        self.assertIsNone(resolve_sequence_index(seq, resn_list, 3, "C"))


class TestFetchContextWave2(unittest.TestCase):
    def test_normalize_variant_strips_p_prefix_and_parens(self):
        self.assertEqual(fetch_context.normalize_variant("A53T"), ("A", "53", "T"))
        self.assertEqual(fetch_context.normalize_variant("p.A53T"), ("A", "53", "T"))
        self.assertEqual(fetch_context.normalize_variant("p.(A53T)"), ("A", "53", "T"))
        self.assertEqual(fetch_context.normalize_variant("Ala53Thr"), ("A", "53", "T"))
        self.assertEqual(fetch_context.normalize_variant("p.Ala53Thr"), ("A", "53", "T"))
        self.assertEqual(fetch_context.normalize_variant("p.(Ala53Thr)"), ("A", "53", "T"))

    def test_get_genomic_coordinates_tries_offset_zero_across_ensp_before_nonzero_offset(self):
        called_hgvs = []

        def fake_vep(hgvs: str):
            called_hgvs.append(hgvs)
            if hgvs == "ENSP0001:p.Ala53Thr":
                # Simulate minus-strand gene (SNCA): VEP returns G/A with strand=-1
                return {"seq_region_name": "4", "start": 89828149, "strand": -1, "allele_string": "G/A"}
            return None

        with (
            mock.patch.object(fetch_context, "_get_ensembl_protein_ids_from_gene", return_value=["ENSP0001"]),
            mock.patch.object(fetch_context, "_query_vep_hgvs", side_effect=fake_vep),
        ):
            mapping = fetch_context.get_genomic_coordinates("SNCA", "A", "53", "T")

        self.assertIsNotNone(mapping)
        self.assertEqual(mapping["hgvs"], "ENSP0001:p.Ala53Thr")
        # Minus-strand G/A must be complemented to forward GRCh38 C>T
        self.assertEqual(mapping["ref"], "C")
        self.assertEqual(mapping["alt"], "T")
        # Must try SNCA at off=0 then ENSP0001 at off=0, NEVER SNCA at off=+1 first
        self.assertEqual(called_hgvs, ["SNCA:p.Ala53Thr", "ENSP0001:p.Ala53Thr"])

    def test_alphamissense_three_tier_verdicts_and_requires_ref_alt(self):
        # Missing ref/alt must skip instead of doing allele-agnostic position query
        self.assertIsNone(
            fetch_context.get_alphamissense_sniper("SNCA", "A53T", genomic_mapping={"chrom": "4", "pos": 100})
        )

        mapping = {"chrom": "4", "pos": 100, "ref": "C", "alt": "T"}
        for score, expected_verdict in [(0.80, "Pathogenic"), (0.45, "Ambiguous"), (0.15, "Benign")]:
            fake_resp = mock.MagicMock(status_code=200)
            fake_resp.json.return_value = {"_id": "chr4:g.100C>T", "alphamissense": {"score": score}}
            with mock.patch.object(fetch_context.requests, "get", return_value=fake_resp) as mock_get:
                res = fetch_context.get_alphamissense_sniper("SNCA", "A53T", genomic_mapping=mapping)
            self.assertEqual(res, {"score": score, "verdict": expected_verdict})
            # Verify exact allele /v1/variant/{hgvs_id} endpoint was called
            self.assertEqual(mock_get.call_count, 1)
            self.assertTrue(mock_get.call_args.args[0].endswith("/v1/variant/chr4:g.100C>T"))

    def test_clinvar_direct_word_boundary_and_myvariant_fallback_wiring(self):
        # ClinVar direct gene-level fallback must NOT block MyVariant exact lookup
        gene_level = {
            "accession": "ClinVar_Gene_Coverage",
            "clinical_significance": "Gene has pathogenic variants in ClinVar",
            "variant_match": False,
            "scope": "gene_level",
        }
        exact_mv = {
            "accession": "RCV00001",
            "clinical_significance": "Pathogenic",
            "variant_match": True,
            "scope": "exact_variant",
        }

        with (
            mock.patch.object(fetch_context, "get_protein_metadata", return_value=("P37840", "MDV", "SNCA", [])),
            mock.patch.object(fetch_context, "get_genomic_coordinates", return_value={"chrom": "4", "pos": 100, "ref": "C", "alt": "T"}),
            mock.patch.object(fetch_context, "get_alphamissense_sniper", return_value=None),
            mock.patch.object(fetch_context, "get_clinvar_direct", return_value=gene_level),
            mock.patch.object(fetch_context, "get_clinvar_myvariant", return_value=exact_mv) as mock_mv,
            mock.patch.object(fetch_context, "get_lovd_variants", return_value=None),
            mock.patch.object(fetch_context, "get_clingenreg_allele", return_value=None),
            mock.patch.object(fetch_context, "get_dbsnp_rsid", return_value=None),
            mock.patch.object(fetch_context, "get_variant_specific_context", return_value={}),
            mock.patch.object(fetch_context, "get_ensembl_phenotypes", return_value={}),
            mock.patch.object(fetch_context, "get_opentargets_validation", return_value={}),
            mock.patch("builtins.open", mock.mock_open()),
        ):
            ctx = fetch_context.fetch_all_context("SNCA", "A53T")

        mock_mv.assert_called_once()
        self.assertEqual(ctx["clinvar"]["accession"], "RCV00001")
        self.assertTrue(ctx["evidence_summary"]["variant_in_clinvar"])
        self.assertEqual(ctx["evidence_summary"]["total_clinical_databases"], 1)

        # When MyVariant returns None, gene-level fallback is kept but NOT counted in total_clinical_databases
        with (
            mock.patch.object(fetch_context, "get_protein_metadata", return_value=("P37840", "MDV", "SNCA", [])),
            mock.patch.object(fetch_context, "get_genomic_coordinates", return_value={"chrom": "4", "pos": 100, "ref": "C", "alt": "T"}),
            mock.patch.object(fetch_context, "get_alphamissense_sniper", return_value=None),
            mock.patch.object(fetch_context, "get_clinvar_direct", return_value=gene_level),
            mock.patch.object(fetch_context, "get_clinvar_myvariant", return_value=None),
            mock.patch.object(fetch_context, "get_lovd_variants", return_value=None),
            mock.patch.object(fetch_context, "get_clingenreg_allele", return_value=None),
            mock.patch.object(fetch_context, "get_dbsnp_rsid", return_value=None),
            mock.patch.object(fetch_context, "get_variant_specific_context", return_value={}),
            mock.patch.object(fetch_context, "get_ensembl_phenotypes", return_value={}),
            mock.patch.object(fetch_context, "get_opentargets_validation", return_value={}),
            mock.patch("builtins.open", mock.mock_open()),
        ):
            ctx2 = fetch_context.fetch_all_context("SNCA", "A53T")

        self.assertFalse(ctx2["evidence_summary"]["variant_in_clinvar"])
        self.assertTrue(ctx2["evidence_summary"]["gene_has_clinvar_pathogenic"])
        self.assertEqual(ctx2["evidence_summary"]["total_clinical_databases"], 0)

    def test_variant_specific_context_rejects_litvar_and_uniprot_false_positives(self):
        litvar_resp = mock.MagicMock(status_code=200)
        # Wrong variant at same position (A53E) and different position containing "53" (G153R)
        litvar_resp.json.return_value = [
            {"name": "SNCA A53E", "pmids_count": 42},
            {"name": "SNCA G153R", "pmids_count": 15},
        ]

        uniprot_resp = mock.MagicMock(status_code=200)
        # Same WT 'A' at position 53, but different alt 'E' (must NOT match A53T!)
        uniprot_resp.json.return_value = {
            "features": [
                {
                    "type": "Natural variant",
                    "location": {"start": {"value": 53}, "end": {"value": 53}},
                    "alternativeSequence": {"originalSequence": "A", "alternativeSequences": ["E"]},
                }
            ]
        }

        def fake_get(url, **kwargs):
            if "litvar2" in url:
                return litvar_resp
            if "uniprotkb" in url:
                return uniprot_resp
            return mock.MagicMock(status_code=404)

        with mock.patch.object(fetch_context.requests, "get", side_effect=fake_get):
            res = fetch_context.get_variant_specific_context("SNCA", "A53T", "P37840", genomic_mapping=None)

        self.assertEqual(res["litvar_publications"], 0)
        self.assertEqual(res["uniprot_variant_annotations"], 0)
        self.assertEqual(res["sources_with_hits"], [])

        # Real LitVar2 shape: gene is a list ['SNCA'] and name is 'p.A53T'
        litvar_real = mock.MagicMock(status_code=200)
        litvar_real.json.return_value = [
            {"gene": ["SNCA"], "name": "p.A53T", "hgvs": "p.A53T", "pmids_count": 4944},
        ]

        def fake_get_real_lv(url, **kwargs):
            if "litvar2" in url:
                return litvar_real
            return mock.MagicMock(status_code=404)

        with mock.patch.object(fetch_context.requests, "get", side_effect=fake_get_real_lv):
            res_lv = fetch_context.get_variant_specific_context("SNCA", "A53T", "P37840", genomic_mapping=None)
        self.assertEqual(res_lv["litvar_publications"], 4944)
        self.assertIn("LitVar", res_lv["sources_with_hits"])

    def test_dbsnp_variation_api_rejects_prose_rs_and_extracts_real_rsid(self):
        myvariant_empty = mock.MagicMock(status_code=404)
        myvariant_empty.json.return_value = {"notfound": True}

        # Contains "disorders" (contains substring "rs"!) but NO rsID
        var_api_prose = mock.MagicMock(status_code=200)
        var_api_prose.json.return_value = {
            "primary_snapshot_data": {
                "placements_with_allele": [
                    {"allele_annotation": [{"clinical": [{"disease_names": ["neurological disorders"]}]}]}
                ]
            }
        }

        def fake_get_prose(url, **kwargs):
            if "myvariant.info" in url:
                return myvariant_empty
            return var_api_prose

        with mock.patch.object(fetch_context.requests, "get", side_effect=fake_get_prose):
            res = fetch_context.get_dbsnp_rsid({"chrom": "4", "pos": 100, "ref": "C", "alt": "T"})
        self.assertIsNone(res)

        # Now return a real rsID
        var_api_real = mock.MagicMock(status_code=200)
        var_api_real.json.return_value = {
            "primary_snapshot_data": {
                "placements_with_allele": [
                    {"allele_annotation": [{"clinical": [{"citation": "rs104893877"}]}]}
                ]
            }
        }

        def fake_get_real(url, **kwargs):
            if "myvariant.info" in url:
                return myvariant_empty
            return var_api_real

        with mock.patch.object(fetch_context.requests, "get", side_effect=fake_get_real):
            res2 = fetch_context.get_dbsnp_rsid({"chrom": "4", "pos": 100, "ref": "C", "alt": "T"})
        self.assertIsNotNone(res2)
        self.assertEqual(res2["rsid"], "rs104893877")

    def test_coordinate_only_mapping_skips_dbsnp_and_ensembl_overlap(self):
        coord_only = {"chrom": "4", "pos": 100}

        with mock.patch.object(fetch_context.requests, "get") as mock_get:
            self.assertIsNone(fetch_context.get_dbsnp_rsid(coord_only))
            mock_get.assert_not_called()

        empty_resp = mock.MagicMock(status_code=200)
        empty_resp.json.return_value = []
        called_urls = []

        def fake_get(url, **kwargs):
            called_urls.append(url)
            if "uniprotkb" in url:
                r = mock.MagicMock(status_code=200)
                r.json.return_value = {"features": []}
                return r
            return empty_resp

        with mock.patch.object(fetch_context.requests, "get", side_effect=fake_get):
            res = fetch_context.get_variant_specific_context("SNCA", "A53T", "P37840", genomic_mapping=coord_only)

        self.assertEqual(res["ensembl_variant_phenotypes"], 0)
        self.assertFalse(any("overlap/region" in u for u in called_urls))


class TestRetrievalAndRankingFairness(unittest.TestCase):
    def test_literature_query_has_no_pathogenicity_bias(self):
        import pipeline

        q = pipeline._literature_query("SNCA", "A53T").lower()
        self.assertIn("snca", q)
        self.assertIn("a53t", q)
        for biased in ("pathogenic", "aggregation", "misfolding"):
            self.assertNotIn(biased, q)

    def test_rerank_keyword_boost_is_monotonic_across_zero(self):
        import vector_engine

        candidates = [
            {"chunk_id": "weak_neg", "chunk": "SNCA A53T variant mentioned briefly."},
            {"chunk_id": "strong_pos", "chunk": "SNCA A53T detailed functional assay."},
        ]
        fake_ce = mock.MagicMock()
        # weak_neg has raw score -0.1, strong_pos has raw score +1.0
        fake_ce.predict.return_value = [-0.1, 1.0]

        ranked = vector_engine.rerank(
            "SNCA A53T",
            candidates,
            fake_ce,
            keyword_boost_hints=["A53T"],
        )
        # Stronger raw positive score must still outrank weaker negative score
        self.assertEqual(ranked[0]["chunk_id"], "strong_pos")
        self.assertEqual(ranked[1]["chunk_id"], "weak_neg")
        self.assertGreater(ranked[0]["rerank_score"], ranked[1]["rerank_score"])

    def test_rerank_boosted_negative_never_outranks_nonmatching_positive(self):
        import vector_engine

        candidates = [
            {"chunk_id": "weak_neg_match", "chunk": "SNCA A53T mentioned in passing."},
            {"chunk_id": "weaker_neg_match", "chunk": "Another SNCA A53T passing note."},
            {"chunk_id": "strong_pos_nonmatch", "chunk": "Strong biophysical alpha-synuclein paper."},
        ]
        fake_ce = mock.MagicMock()
        fake_ce.predict.return_value = [-0.1, -0.5, 1.5]

        ranked = vector_engine.rerank(
            "SNCA A53T",
            candidates,
            fake_ce,
            keyword_boost_hints=["A53T"],
        )
        # Non-matching positive (+1.5) must still outrank boosted negative matches,
        # and relative ordering among negative matches must be preserved.
        self.assertEqual(
            [r["chunk_id"] for r in ranked],
            ["strong_pos_nonmatch", "weak_neg_match", "weaker_neg_match"],
        )
        self.assertGreater(ranked[0]["rerank_score"], ranked[1]["rerank_score"])
        self.assertGreater(ranked[1]["rerank_score"], ranked[2]["rerank_score"])

    def test_rerank_returns_one_best_passage_per_paper(self):
        import vector_engine

        candidates = [
            {"chunk_id": "paper_one_first", "pmid": "111", "title": "Paper one", "chunk": "First overlapping abstract passage."},
            {"chunk_id": "paper_one_second", "pmid": "111", "title": "Paper one", "chunk": "Second overlapping abstract passage."},
            {"chunk_id": "paper_two", "pmid": "222", "title": "Paper two", "chunk": "An independent finding."},
        ]
        fake_ce = mock.MagicMock()
        fake_ce.predict.return_value = [0.95, 0.90, 0.85]

        ranked = vector_engine.rerank("SNCA A53T", candidates, fake_ce)

        self.assertEqual([r["chunk_id"] for r in ranked], ["paper_one_first", "paper_two"])
        self.assertEqual([r["pmid"] for r in ranked], ["111", "222"])

    def test_rerank_removes_identical_text_across_incomplete_metadata(self):
        import vector_engine

        candidates = [
            {"chunk_id": "first", "chunk": "The exact same abstract passage."},
            {"chunk_id": "duplicate", "chunk": "  the EXACT same abstract passage.  "},
            {"chunk_id": "distinct", "chunk": "A different independent abstract passage."},
        ]
        fake_ce = mock.MagicMock()
        fake_ce.predict.return_value = [0.95, 0.90, 0.85]

        ranked = vector_engine.rerank("SNCA A53T", candidates, fake_ce)

        self.assertEqual([r["chunk_id"] for r in ranked], ["first", "distinct"])
        # limit <= 0 must return an empty list without appending one item
        self.assertEqual(vector_engine.select_distinct_evidence(candidates, limit=0), [])
        self.assertEqual(vector_engine.select_distinct_evidence(candidates, limit=-1), [])


if __name__ == "__main__":
    unittest.main()

import unittest

from benchmark.export_structure_features import build_feature_record


class ExportStructureFeatureTests(unittest.TestCase):
    def test_label_stays_outside_structure_vector(self):
        physics = {
            "deltas": {"delta_volume": 1, "delta_hydrophobicity": 2, "delta_charge": 0},
            "structural_context_wt": {"sasa": 3, "plddt_confidence": 90, "exposure": "Buried", "secondary_structure": "Loop"},
            "stability_audit": {"salt_bridges_lost": [], "salt_bridges_gained": [], "disulfides_lost": [], "disulfides_gained": [], "h_bonds_lost_est": 0, "h_bonds_gained_est": 0, "backbone_strain": "None"},
        }
        record = build_feature_record(
            {"variant_id": "x", "gene": "SNCA", "variant": "A53T", "label": "pathogenic"},
            alphamissense={"alphamissense_score": 0.3}, physics=physics,
        )
        self.assertEqual(record["clinical_label"], "pathogenic")
        self.assertNotIn("clinical_label", record["structure_features"])
        self.assertEqual(record["feature_status"], "complete")


if __name__ == "__main__":
    unittest.main()

# SPDX-License-Identifier: CC0-1.0
"""Protect panel selection, stable joins, log units, and ambiguous gene filtering."""

import io
import tempfile
import unittest
from pathlib import Path

import prepare


class SelectionTests(unittest.TestCase):
    def test_rare_outlier_is_filtered_before_variance_ranking(self) -> None:
        values = prepare.np.array(
            [
                [1, 1, 50],
                [2, 1, 0],
                [3, 2, 0],
                [4, 2, 0],
                [5, 3, 0],
                [6, 3, 0],
            ],
            dtype=float,
        )
        genes = [{"entrezId": i, "uniqueEntrezId": True} for i in [1, 2, 3]]
        selected, _, _, count = prepare.select_genes(
            values,
            genes,
            {
                "minimumTpm": 1,
                "minimumExpressedCellLines": 2,
                "geneCount": 2,
            },
        )
        self.assertEqual(selected, [0, 1])
        self.assertEqual(count, 2)

    def test_variance_ties_use_entrez_ids(self) -> None:
        values = prepare.np.array([[1, 1], [2, 2], [3, 3]], dtype=float)
        selected, _, _, _ = prepare.select_genes(
            values,
            [
                {"entrezId": 9, "uniqueEntrezId": True},
                {"entrezId": 3, "uniqueEntrezId": True},
            ],
            {"minimumTpm": 1, "minimumExpressedCellLines": 2, "geneCount": 1},
        )
        self.assertEqual(selected, [1])


class TreeTests(unittest.TestCase):
    def test_known_ward_clusters_keep_ids_and_contiguous_leaf_positions(self) -> None:
        values = prepare.np.array([[0, 0], [0, 1], [10, 0], [10, 1]], dtype=float)
        ids = ["A", "B", "C", "D"]
        nodes, positions, groups, cuts = prepare.hierarchy(values, ids, "R", 2)
        self.assertEqual([n["id"] for n in nodes[:4]], ids)
        self.assertEqual(sorted(positions), list(range(4)))
        self.assertEqual(groups[0], groups[1])
        self.assertEqual(groups[2], groups[3])
        self.assertNotEqual(groups[0], groups[2])
        self.assertEqual(cuts, [2])
        self.assertAlmostEqual(nodes[-1]["height"], 200**0.5)
        self.assertEqual(
            [n["id"] for n in nodes if n["parent"] is None], [nodes[-1]["id"]]
        )
        by_id = {n["id"]: n for n in nodes}
        for node in nodes[:-1]:
            self.assertGreaterEqual(by_id[node["parent"]]["height"], node["height"])
        for pair in [(0, 1), (2, 3)]:
            self.assertEqual(abs(positions[pair[0]] - positions[pair[1]]), 1)


class ExpressionTests(unittest.TestCase):
    def test_ambiguous_entrez_ids_are_excluded_before_variance_ranking(self) -> None:
        genes = prepare.expression_header(["", "A (1)", "ALIAS (1)", "B (2)"])
        self.assertEqual([g["uniqueEntrezId"] for g in genes], [False, False, True])
        selected, _, _, _ = prepare.select_genes(
            prepare.np.array([[0, 0, 1], [9, 9, 2], [18, 18, 3]], dtype=float),
            genes,
            {"minimumTpm": 1, "minimumExpressedCellLines": 2, "geneCount": 1},
        )
        self.assertEqual(selected, [2])

    def test_log_expression_is_preserved_and_reordered_by_model_id(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "expression.csv"
            path.write_text(",A (1)\nACH-000002,4\nACH-000001,2\n")
            ids, genes = prepare.expression_index(path)
            values = prepare.read_expression(path, sorted(ids))
        self.assertEqual(genes[0]["entrezId"], 1)
        self.assertEqual(values.tolist(), [[2], [4]])

    def test_invalid_values_and_duplicate_rows_are_rejected(self) -> None:
        for value in ["NaN", "inf", "-1", ""]:
            with self.subTest(value=value), tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "expression.csv"
                path.write_text(f",A (1)\nACH-000001,{value}\n")
                with self.assertRaises(ValueError):
                    prepare.read_expression(path, ["ACH-000001"])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "expression.csv"
            path.write_text(",A (1)\nACH-000001,2\nACH-000001,3\n")
            with self.assertRaisesRegex(ValueError, "duplicate ModelID"):
                prepare.expression_index(path)

    def test_changed_bytes_are_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "identity differs"):
            prepare.require_identity(
                prepare.identity(b"new"), prepare.identity(b"old"), "test"
            )


class PanelTests(unittest.TestCase):
    def models(self) -> dict[str, dict[str, str]]:
        models = {}
        for i in range(1, 6):
            models[f"ACH-{i:06}"] = {
                "ModelID": f"ACH-{i:06}",
                "PatientID": f"PT-{i}",
                "CellLineName": f"Test {i}",
                "ModelType": "Cell Line",
                "EngineeredModel": "",
                "OncotreeLineage": "Breast",
                "OncotreePrimaryDisease": "Invasive Breast Carcinoma",
                "OncotreeSubtype": "Test carcinoma",
                "OncotreeCode": "BRCA",
                "GrowthPattern": "Adherent",
                "PrimaryOrMetastasis": "",
            }
        return models

    def parameters(self) -> dict[str, object]:
        return {
            "lineages": ["Breast"],
            "cellLinesPerLineage": 2,
            "sampleCount": 2,
            "excludedDiseases": ["Non-Cancerous"],
        }

    def test_selection_is_stable_and_skips_repeated_source_samples(self) -> None:
        models = self.models()
        models["ACH-000002"]["PatientID"] = models["ACH-000001"]["PatientID"]
        selected = prepare.select_models(
            models, list(reversed(models)), self.parameters()
        )
        self.assertEqual(selected, ["ACH-000001", "ACH-000003"])

    def test_engineered_and_noncancer_models_are_excluded(self) -> None:
        models = self.models()
        models["ACH-000001"]["EngineeredModel"] = "genetic knockout"
        models["ACH-000002"]["OncotreePrimaryDisease"] = "Non-Cancerous"
        selected = prepare.select_models(models, list(models), self.parameters())
        self.assertEqual(selected, ["ACH-000003", "ACH-000004"])

    def test_missing_metadata_and_insufficient_panels_fail(self) -> None:
        models = self.models()
        with self.assertRaisesRegex(ValueError, "missing from Model.csv"):
            prepare.select_models(models, ["ACH-999999"], self.parameters())
        with self.assertRaisesRegex(ValueError, "Too few"):
            prepare.select_models(models, ["ACH-000001"], self.parameters())

    def test_duplicate_model_metadata_is_rejected(self) -> None:
        models = self.models()
        fields = list(models["ACH-000001"])
        data = prepare.csv_bytes(fields, [list(models["ACH-000001"].values())] * 2)
        with self.assertRaisesRegex(ValueError, "duplicate ModelID"):
            prepare.parse_models(io.StringIO(data.decode()))

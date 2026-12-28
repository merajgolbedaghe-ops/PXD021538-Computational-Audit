import shutil
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import generate_figures as gf


class FigureInputTests(unittest.TestCase):
    def _copy_data(self, temp_dir: str) -> Path:
        source = ROOT / "data" / "derived"
        destination = Path(temp_dir) / "derived"
        shutil.copytree(source, destination)
        return destination

    def test_curated_figure_inputs_have_expected_scope(self):
        targets, table1, table_s4, mass_rt, manifest = gf.load_inputs(ROOT / "data" / "derived")
        self.assertEqual(len(targets), 56)
        self.assertEqual(targets["evidence_grade"].value_counts().to_dict(), {"A": 29, "B": 25, "C": 1, "D": 1})
        self.assertEqual(len(table1), 24)
        self.assertEqual(len(table_s4), 52)
        self.assertEqual(len(mass_rt), 7)
        self.assertEqual(len(manifest), 43)

    def test_table1_ratios_reproduce_from_published_means(self):
        _, table1, _, _, _ = gf.load_inputs(ROOT / "data" / "derived")
        expected = table1["AD_mean_XIC_x1e5"] / table1["HC_mean_XIC_x1e5"]
        self.assertTrue((abs(expected - table1["AD_over_HC_mean_ratio"]) < 1e-10).all())

    def test_inconsistent_table1_ratio_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_dir = self._copy_data(temp_dir)
            path = data_dir / "figure_data_table1_published_contrasts.csv"
            frame = pd.read_csv(path)
            frame.loc[0, "AD_over_HC_mean_ratio"] *= 1.1
            frame.to_csv(path, index=False)
            with self.assertRaisesRegex(ValueError, "ratios do not match"):
                gf.load_inputs(data_dir)

    def test_duplicate_table_s4_analyte_group_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_dir = self._copy_data(temp_dir)
            path = data_dir / "figure_data_tableS4_treatment.csv"
            frame = pd.read_csv(path)
            frame = pd.concat([frame, frame.iloc[[0]]], ignore_index=True)
            frame.to_csv(path, index=False)
            with self.assertRaisesRegex(ValueError, "duplicate analyte/group"):
                gf.load_inputs(data_dir)

    def test_mass_rt_difference_must_match_source_values(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            data_dir = self._copy_data(temp_dir)
            path = data_dir / "figure_data_mass_rt_crosswalk.csv"
            frame = pd.read_csv(path)
            frame.loc[0, "delta_RT_min"] += 0.5
            frame.to_csv(path, index=False)
            with self.assertRaisesRegex(ValueError, "RT deltas do not match"):
                gf.load_inputs(data_dir)

    def test_nd_and_ambiguous_table_s4_entries_remain_non_numeric(self):
        _, _, table_s4, _, _ = gf.load_inputs(ROOT / "data" / "derived")
        non_numeric = table_s4[table_s4["source_status"].isin(["ND", "ambiguous"])]
        self.assertEqual(len(non_numeric), 3)
        self.assertTrue(non_numeric["published_mean_XIC_x1e5"].isna().all())


if __name__ == "__main__":
    unittest.main(verbosity=2)

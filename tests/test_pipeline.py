import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import reanalysis_pipeline as rp


class PipelineTests(unittest.TestCase):
    def test_internal_standard_and_tpc_normalization(self):
        frame = pd.DataFrame([
            {"sample_id": "A1", "group": "AD", "analyte": "X", "detection_status": "detected",
             "xic_area": 100.0, "leu_measured_area": 50.0, "leu_expected_area_25uM": 60.0, "tpc_ug_ml": 2.0},
            {"sample_id": "H1", "group": "HC", "analyte": "X", "detection_status": "detected",
             "xic_area": 80.0, "leu_measured_area": 40.0, "leu_expected_area_25uM": 60.0, "tpc_ug_ml": 4.0},
        ])
        path = ROOT / "tests" / "_temporary_input.csv"
        try:
            frame.to_csv(path, index=False)
            result = rp.load_and_validate(path)
            ad = result[result.sample_id == "A1"].iloc[0]
            self.assertAlmostEqual(ad.corrected_xic_area, 120.0)
            self.assertAlmostEqual(ad.normalized_xic, 60.0)
            self.assertAlmostEqual(ad.normalized_xic_x1e5, 6_000_000.0)
        finally:
            path.unlink(missing_ok=True)

    def test_nondetect_and_missing_not_zero_imputed(self):
        frame = pd.DataFrame([
            {"sample_id": "A1", "group": "AD", "analyte": "X", "detection_status": "detected",
             "xic_area": 100, "leu_measured_area": 50, "leu_expected_area_25uM": 60, "tpc_ug_ml": 2},
            {"sample_id": "A2", "group": "AD", "analyte": "X", "detection_status": "not_detected",
             "xic_area": np.nan, "leu_measured_area": np.nan, "leu_expected_area_25uM": np.nan, "tpc_ug_ml": 2},
            {"sample_id": "A3", "group": "AD", "analyte": "X", "detection_status": "missing",
             "xic_area": np.nan, "leu_measured_area": np.nan, "leu_expected_area_25uM": np.nan, "tpc_ug_ml": np.nan},
            {"sample_id": "H1", "group": "HC", "analyte": "X", "detection_status": "detected",
             "xic_area": 80, "leu_measured_area": 40, "leu_expected_area_25uM": 60, "tpc_ug_ml": 4},
        ])
        path = ROOT / "tests" / "_temporary_input.csv"
        try:
            frame.to_csv(path, index=False)
            result = rp.load_and_validate(path)
            summary, _ = rp.summarize(result)
            ad = summary[summary.group == "AD"].iloc[0]
            self.assertEqual(ad.n_assessable, 2)
            self.assertEqual(ad.n_missing, 1)
            self.assertAlmostEqual(ad.detection_rate, 0.5)
            self.assertTrue(np.isnan(result.loc[result.sample_id == "A2", "normalized_xic"].iloc[0]))
        finally:
            path.unlink(missing_ok=True)

    def test_duplicate_subject_analyte_is_rejected(self):
        frame = pd.DataFrame([
            {"sample_id": "A1", "group": "AD", "analyte": "X", "detection_status": "detected",
             "xic_area": 100, "leu_measured_area": 50, "leu_expected_area_25uM": 60, "tpc_ug_ml": 2},
            {"sample_id": "A1", "group": "AD", "analyte": "X", "detection_status": "detected",
             "xic_area": 101, "leu_measured_area": 50, "leu_expected_area_25uM": 60, "tpc_ug_ml": 2},
        ])
        path = ROOT / "tests" / "_temporary_input.csv"
        try:
            frame.to_csv(path, index=False)
            with self.assertRaises(ValueError):
                rp.load_and_validate(path)
        finally:
            path.unlink(missing_ok=True)

    def test_synthetic_demo_inputs_are_flagged(self):
        frame = pd.DataFrame([
            {"sample_id": "SYN_AD_01", "run_id": "run_demo_01"},
            {"sample_id": "SYN_HC_01", "run_id": "run_demo_02"},
        ])
        label, reasons = rp.classify_input_data(frame)
        self.assertTrue(label.startswith("DEMONSTRATION"))
        self.assertGreaterEqual(len(reasons), 1)

    def test_low_detected_n_is_flagged_as_exploratory(self):
        rows = []
        for group, prefix, vals in [("AD", "A", [100, 110]), ("HC", "H", [60, 65])]:
            for i, value in enumerate(vals, start=1):
                rows.append({
                    "sample_id": f"{prefix}{i}", "group": group, "analyte": "X",
                    "detection_status": "detected", "xic_area": value,
                    "leu_measured_area": 50, "leu_expected_area_25uM": 60, "tpc_ug_ml": 2,
                })
        path = ROOT / "tests" / "_temporary_input.csv"
        try:
            pd.DataFrame(rows).to_csv(path, index=False)
            data = rp.load_and_validate(path)
            _, stats_table = rp.summarize(data)
            row = stats_table.iloc[0]
            self.assertEqual(row["min_detected_n_per_group"], 2)
            self.assertIn("VERY SMALL DETECTED SAMPLE", row["abundance_test_interpretation"])
            self.assertTrue(np.isnan(row["levene_median_p"]))
            self.assertIn("not run", row["levene_test_note"])
        finally:
            path.unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main(verbosity=2)

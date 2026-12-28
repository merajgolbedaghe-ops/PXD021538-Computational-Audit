#!/usr/bin/env python3
"""Reproducible sample-level XIC reanalysis pipeline for PXD021538.

This script intentionally does NOT infer patient mappings or replace missing /
non-detected values with zero. It expects one row per independent participant
and analyte after any technical-replicate handling has been documented.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

REQUIRED = {
    "sample_id", "group", "analyte", "detection_status", "xic_area",
    "leu_measured_area", "leu_expected_area_25uM", "tpc_ug_ml",
}
VALID_STATUS = {"detected", "not_detected", "missing"}


def bh_adjust(pvalues: Iterable[float]) -> list[float]:
    """Benjamini-Hochberg FDR adjustment; NaNs remain NaN."""
    p = np.asarray(list(pvalues), dtype=float)
    q = np.full(p.shape, np.nan, dtype=float)
    valid = np.isfinite(p)
    pv = p[valid]
    if pv.size == 0:
        return q.tolist()
    order = np.argsort(pv)
    ranked = pv[order]
    m = len(ranked)
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    q[valid] = restored
    return q.tolist()


def normality_test(values: np.ndarray) -> tuple[float, str]:
    """Return p-value and test label; normality is descriptive, not a gate."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) < 3 or np.allclose(values, values[0]):
        return np.nan, "not_testable"
    if len(values) >= 8:
        try:
            return float(stats.normaltest(values).pvalue), "dagostino_pearson"
        except Exception:
            pass
    try:
        return float(stats.shapiro(values).pvalue), "shapiro_wilk"
    except Exception:
        return np.nan, "not_testable"


def cliffs_delta(a: np.ndarray, b: np.ndarray) -> float:
    """Cliff's delta (AD compared with HC), with ties counted as zero."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) == 0 or len(b) == 0:
        return np.nan
    comparisons = a[:, None] - b[None, :]
    return float((np.sum(comparisons > 0) - np.sum(comparisons < 0)) / comparisons.size)


def safe_float(value) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def classify_input_data(df: pd.DataFrame) -> tuple[str, list[str]]:
    """Flag obvious demonstration data without claiming to authenticate real data."""
    reasons: list[str] = []
    sample_ids = df["sample_id"].astype(str).str.upper()
    if sample_ids.str.startswith(("SYN_", "DEMO_", "TEST_")).any():
        reasons.append("sample IDs contain SYN_/DEMO_/TEST_ prefixes")
    if "run_id" in df.columns:
        run_ids = df["run_id"].fillna("").astype(str).str.lower()
        if run_ids.str.contains("demo|synthetic|test", regex=True).any():
            reasons.append("run_id contains demo/synthetic/test labels")
    if reasons:
        return "DEMONSTRATION / SYNTHETIC DATA DETECTED — NOT STUDY DATA", reasons
    return (
        "UNVERIFIED INPUT — no obvious demo labels detected; provenance must still be checked",
        ["the pipeline cannot authenticate source data or verify sample-to-study mappings"],
    )


def load_and_validate(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, encoding="utf-8-sig")
    missing_cols = sorted(REQUIRED - set(df.columns))
    if missing_cols:
        raise ValueError("Missing required CSV columns: " + ", ".join(missing_cols))
    if df.empty:
        raise ValueError("Input CSV has no data rows.")

    for col in ["sample_id", "group", "analyte", "detection_status"]:
        df[col] = df[col].fillna("").astype(str).str.strip()
    df["group"] = df["group"].str.upper().replace({"HEALTHY": "HC", "CONTROL": "HC", "CTRL": "HC", "ALZHEIMER": "AD"})
    df["detection_status"] = df["detection_status"].str.lower().str.replace("-", "_", regex=False).str.replace(" ", "_", regex=False)

    if (df["sample_id"] == "").any() or (df["analyte"] == "").any():
        raise ValueError("sample_id and analyte must not be blank.")
    bad_groups = sorted(set(df["group"]) - {"AD", "HC"})
    if bad_groups:
        raise ValueError("group must be AD or HC; unexpected values: " + ", ".join(bad_groups))
    bad_status = sorted(set(df["detection_status"]) - VALID_STATUS)
    if bad_status:
        raise ValueError("detection_status must be detected, not_detected, or missing; unexpected values: " + ", ".join(bad_status))

    # One row must represent one independent participant x analyte. Technical
    # replicates must be summarized according to a documented rule beforehand.
    dup = df.duplicated(["sample_id", "analyte"], keep=False)
    if dup.any():
        examples = df.loc[dup, ["sample_id", "analyte"]].drop_duplicates().head(8)
        detail = "; ".join(f"{r.sample_id}/{r.analyte}" for r in examples.itertuples(index=False))
        raise ValueError(
            "Duplicate sample_id + analyte rows detected. Do not silently treat technical "
            "replicates as independent subjects. Resolve/aggregate them using a documented "
            f"rule first. Examples: {detail}"
        )

    numeric = ["xic_area", "leu_measured_area", "leu_expected_area_25uM", "tpc_ug_ml"]
    for col in numeric:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    detected = df["detection_status"].eq("detected")
    if df.loc[detected, numeric].isna().any().any():
        bad = df.loc[detected & df[numeric].isna().any(axis=1), ["sample_id", "analyte"]]
        raise ValueError("Detected rows require numeric XIC, measured/expected Leu-enkephalin and TPC. Problem rows: " + str(bad.head(8).to_dict("records")))
    for col in numeric:
        if (df.loc[detected, col] <= 0).any():
            raise ValueError(f"Detected rows require positive values in {col}.")

    # Group assignment must be consistent for every participant.
    group_counts = df.groupby("sample_id")["group"].nunique()
    if (group_counts > 1).any():
        bad_ids = group_counts[group_counts > 1].index.tolist()[:8]
        raise ValueError("Some sample IDs have conflicting group assignments: " + ", ".join(bad_ids))

    # TPC and expected internal-standard response should be participant-level
    # metadata and should not vary across analytes for the same participant.
    for col in ["tpc_ug_ml", "leu_expected_area_25uM"]:
        per_sample_n = df.groupby("sample_id")[col].nunique(dropna=True)
        if (per_sample_n > 1).any():
            bad_ids = per_sample_n[per_sample_n > 1].index.tolist()[:8]
            raise ValueError(f"{col} varies across analytes for the same sample; check source data. Samples: " + ", ".join(bad_ids))

    # Explicitly calculate values only for detected observations. Nondetects
    # and missing records remain NaN; no zero imputation is performed.
    df["leu_correction_factor"] = np.nan
    df["corrected_xic_area"] = np.nan
    df["normalized_xic"] = np.nan
    df["normalized_xic_x1e5"] = np.nan
    df.loc[detected, "leu_correction_factor"] = (
        df.loc[detected, "leu_expected_area_25uM"] / df.loc[detected, "leu_measured_area"]
    )
    df.loc[detected, "corrected_xic_area"] = (
        df.loc[detected, "xic_area"] * df.loc[detected, "leu_correction_factor"]
    )
    df.loc[detected, "normalized_xic"] = (
        df.loc[detected, "corrected_xic_area"] / df.loc[detected, "tpc_ug_ml"]
    )
    # The paper presents Table 1 values as normalized XIC x 10^5.
    df.loc[detected, "normalized_xic_x1e5"] = df.loc[detected, "normalized_xic"] * 1e5
    return df


def summarize(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    group_rows = []
    stat_rows = []
    for analyte, sub in df.groupby("analyte", sort=True):
        group_arrays = {}
        for group in ["AD", "HC"]:
            g = sub[sub["group"] == group]
            total = len(g)
            n_detected = int(g["detection_status"].eq("detected").sum())
            n_not_detected = int(g["detection_status"].eq("not_detected").sum())
            n_missing = int(g["detection_status"].eq("missing").sum())
            n_assessable = n_detected + n_not_detected
            values = g.loc[g["detection_status"].eq("detected"), "normalized_xic_x1e5"].dropna().to_numpy(dtype=float)
            # Exploratory sensitivity summary only: nondetects are set to zero,
            # while unknown/missing observations remain excluded. This is not
            # assumed to reproduce the paper's undocumented handling rule.
            zero_sensitivity = np.concatenate([values, np.zeros(n_not_detected, dtype=float)])
            group_arrays[group] = values
            group_rows.append({
                "analyte": analyte,
                "group": group,
                "n_total_records": total,
                "n_assessable": n_assessable,
                "n_detected": n_detected,
                "n_not_detected": n_not_detected,
                "n_missing": n_missing,
                "detection_rate": n_detected / n_assessable if n_assessable else np.nan,
                "mean_detected_only": float(np.mean(values)) if len(values) else np.nan,
                "sd_detected_only": float(np.std(values, ddof=1)) if len(values) > 1 else np.nan,
                "median_detected_only": float(np.median(values)) if len(values) else np.nan,
                "q1_detected_only": float(np.quantile(values, 0.25)) if len(values) else np.nan,
                "q3_detected_only": float(np.quantile(values, 0.75)) if len(values) else np.nan,
                "mean_nondetect_zero_sensitivity": float(np.mean(zero_sensitivity)) if len(zero_sensitivity) else np.nan,
                "sd_nondetect_zero_sensitivity": float(np.std(zero_sensitivity, ddof=1)) if len(zero_sensitivity) > 1 else np.nan,
            })

        ad, hc = group_arrays["AD"], group_arrays["HC"]
        ad_norm_p, ad_norm_test = normality_test(ad)
        hc_norm_p, hc_norm_test = normality_test(hc)
        # Detection-rate comparison is separate from abundance comparison.
        ad_assessable = sub[sub["group"] == "AD"]["detection_status"].isin(["detected", "not_detected"])
        hc_assessable = sub[sub["group"] == "HC"]["detection_status"].isin(["detected", "not_detected"])
        ad_det = int((sub[sub["group"] == "AD"]["detection_status"] == "detected").sum())
        ad_nondet = int((sub[sub["group"] == "AD"]["detection_status"] == "not_detected").sum())
        hc_det = int((sub[sub["group"] == "HC"]["detection_status"] == "detected").sum())
        hc_nondet = int((sub[sub["group"] == "HC"]["detection_status"] == "not_detected").sum())
        try:
            fisher_p = float(stats.fisher_exact([[ad_det, ad_nondet], [hc_det, hc_nondet]], alternative="two-sided").pvalue) if (ad_det + ad_nondet > 0 and hc_det + hc_nondet > 0) else np.nan
        except Exception:
            fisher_p = np.nan

        if len(ad) >= 2 and len(hc) >= 2:
            try:
                mw = stats.mannwhitneyu(ad, hc, alternative="two-sided", method="auto")
                mw_stat, mw_p = float(mw.statistic), float(mw.pvalue)
            except Exception:
                mw_stat, mw_p = np.nan, np.nan
            try:
                welch = stats.ttest_ind(ad, hc, equal_var=False, nan_policy="omit")
                welch_stat, welch_p = float(welch.statistic), float(welch.pvalue)
            except Exception:
                welch_stat, welch_p = np.nan, np.nan
            try:
                # Levene's test is suppressed at very small detected sample sizes.
                levene_p = float(stats.levene(ad, hc, center="median").pvalue) if len(ad) >= 5 and len(hc) >= 5 else np.nan
            except Exception:
                levene_p = np.nan
        else:
            mw_stat = mw_p = welch_stat = welch_p = levene_p = np.nan

        pooled_df = len(ad) + len(hc) - 2
        if len(ad) > 1 and len(hc) > 1 and pooled_df > 0:
            pooled_var = (((len(ad)-1) * np.var(ad, ddof=1)) + ((len(hc)-1) * np.var(hc, ddof=1))) / pooled_df
            pooled_sd = math.sqrt(pooled_var) if pooled_var >= 0 else np.nan
            cohen_d = (float(np.mean(ad)) - float(np.mean(hc))) / pooled_sd if pooled_sd > 0 else np.nan
            correction = 1 - (3 / (4 * pooled_df - 1)) if pooled_df > 1 else np.nan
            hedges_g = cohen_d * correction if np.isfinite(cohen_d) and np.isfinite(correction) else np.nan
        else:
            hedges_g = np.nan

        min_detected_n = min(len(ad), len(hc))
        if min_detected_n < 5:
            abundance_note = (
                "VERY SMALL DETECTED SAMPLE: fewer than 5 observations in at least one group. "
                "Reported p-values are computational/exploratory only and must not support "
                "confirmatory or biological conclusions."
            )
        else:
            abundance_note = (
                "Sample size is not flagged as extremely small by the pipeline's n<5 warning; "
                "this does not establish test assumptions or confirmatory validity."
            )

        stat_rows.append({
            "analyte": analyte,
            "n_AD_detected": len(ad),
            "n_HC_detected": len(hc),
            "min_detected_n_per_group": min_detected_n,
            "abundance_test_interpretation": abundance_note,
            "AD_n_detected_for_fisher": ad_det,
            "AD_n_not_detected_for_fisher": ad_nondet,
            "HC_n_detected_for_fisher": hc_det,
            "HC_n_not_detected_for_fisher": hc_nondet,
            "fisher_detection_p": fisher_p,
            "AD_normality_test": ad_norm_test,
            "AD_normality_p": ad_norm_p,
            "HC_normality_test": hc_norm_test,
            "HC_normality_p": hc_norm_p,
            "levene_median_p": levene_p,
            "levene_test_note": ("not run: fewer than 5 detected observations in at least one group" if min_detected_n < 5 else "run; interpret alongside design and distribution"),
            "mann_whitney_U": mw_stat,
            "mann_whitney_p": mw_p,
            "welch_t": welch_stat,
            "welch_p": welch_p,
            "hedges_g_AD_minus_HC": hedges_g,
            "cliffs_delta_AD_minus_HC": cliffs_delta(ad, hc),
            "analysis_note": "Tests compare detected observations only; do not interpret as full-cohort abundance if detection is incomplete. Both tests are reported; no automatic test selection.",
        })

    group_summary = pd.DataFrame(group_rows)
    statistics = pd.DataFrame(stat_rows)
    if not statistics.empty:
        statistics["fisher_detection_q_BH"] = bh_adjust(statistics["fisher_detection_p"].to_numpy())
        statistics["mann_whitney_q_BH"] = bh_adjust(statistics["mann_whitney_p"].to_numpy())
        statistics["welch_q_BH"] = bh_adjust(statistics["welch_p"].to_numpy())
    return group_summary, statistics


def make_plots(df: pd.DataFrame, out_dir: Path) -> list[str]:
    plot_dir = out_dir / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    created = []
    for analyte, sub in df.groupby("analyte", sort=True):
        safe_name = "".join(c if c.isalnum() or c in "-_" else "_" for c in str(analyte))
        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

        rates = []
        for group in ["AD", "HC"]:
            g = sub[sub["group"] == group]
            assessable = g["detection_status"].isin(["detected", "not_detected"])
            rates.append(g.loc[assessable, "detection_status"].eq("detected").mean() if assessable.any() else np.nan)
        axes[0].bar(["AD", "HC"], rates)
        axes[0].set_ylim(0, 1)
        axes[0].set_ylabel("Detection proportion")
        axes[0].set_title("Detection frequency")

        data = [sub.loc[(sub["group"] == group) & (sub["detection_status"] == "detected"), "normalized_xic_x1e5"].dropna().to_numpy() for group in ["AD", "HC"]]
        nonempty = [(i, values) for i, values in enumerate(data, start=1) if len(values)]
        if nonempty:
            tick_labels = []
            for i, values in nonempty:
                group_name = "AD" if i == 1 else "HC"
                tick_labels.append(f"{group_name} (n={len(values)})")
            axes[1].boxplot([v for _, v in nonempty], positions=[i for i, _ in nonempty], tick_labels=tick_labels, showfliers=True)
        axes[1].set_ylabel("Normalized XIC (×10⁵; detected only)")
        axes[1].set_title("Abundance among detected samples")
        fig.suptitle(str(analyte))
        fig.tight_layout()
        path = plot_dir / f"{safe_name}_summary.png"
        fig.savefig(path, dpi=180, bbox_inches="tight")
        plt.close(fig)
        created.append(str(path.relative_to(out_dir)))
    return created


def write_qc_report(
    df: pd.DataFrame, out_dir: Path, plots: list[str],
    data_classification: str, classification_reasons: list[str],
) -> None:
    n_samples = df["sample_id"].nunique()
    n_analytes = df["analyte"].nunique()
    n_rows = len(df)
    counts = df["detection_status"].value_counts().to_dict()
    lines = [
        "PXD021538 sample-level XIC reanalysis — QC report",
        "=" * 58,
        f"Input records: {n_rows}",
        f"Unique sample IDs: {n_samples}",
        f"Analytes: {n_analytes}",
        f"Detection status counts: {counts}",
        "",
        "INPUT DATA CLASSIFICATION:",
        f"  {data_classification}",
        *[f"  Reason: {reason}" for reason in classification_reasons],
        "  This is a label-based warning only; non-demo labels do not prove authenticity.",
        "",
        "Normalization applied to detected observations only:",
        "  corrected_xic_area = xic_area × (leu_expected_area_25uM / leu_measured_area)",
        "  normalized_xic = corrected_xic_area / tpc_ug_ml",
        "  normalized_xic_x1e5 = normalized_xic × 100000",
        "",
        "Important interpretation limits:",
        "- not_detected and missing observations are kept distinct.",
        "- Primary group abundance summaries and tests use detected observations only.",
        "- A clearly labelled sensitivity summary also sets not_detected to zero; this does not assume the paper used that rule.",
        "- Detection frequency uses detected + not_detected as the assessable denominator; missing records are excluded.",
        "- Fisher exact tests compare detection status separately from abundance tests.",
        "- Both Mann–Whitney and Welch tests are reported; no automatic primary-test selection is made.",
        "- When fewer than 5 detected observations occur in either group, abundance-test p-values are explicitly flagged as exploratory only; the n<5 threshold is a caution flag, not a universal statistical rule.",
        "- Benjamini–Hochberg q-values are calculated separately for Fisher detection, Mann–Whitney abundance and Welch abundance test families across analytes.",
        "- Rows must represent independent participants; technical replicates are not treated as independent.",
        "- This pipeline does not establish sample-to-RAW/MSF/SDRF mappings.",
        "- Confirm that expected Leu-enkephalin response is calibrated exactly as in the study before interpreting normalized values.",
        "- Verify the source units for XIC and TPC and any dilution/aliquot corrections before final analysis.",
        "",
        "Created plots:",
        *[f"- {p}" for p in plots],
    ]
    (out_dir / "QC_report.txt").write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Run the PXD021538 sample-level XIC audit and exploratory AD-vs-HC statistics.")
    parser.add_argument("--input", default="input/sample_level_xic_template.csv", help="Input long-format CSV.")
    parser.add_argument("--output-dir", default="results", help="Directory for output tables, QC report and plots.")
    args = parser.parse_args()

    input_path = Path(args.input)
    out_dir = Path(args.output_dir)
    if not input_path.exists():
        print(f"ERROR: input file not found: {input_path}", file=sys.stderr)
        return 2
    out_dir.mkdir(parents=True, exist_ok=True)

    try:
        data = load_and_validate(input_path)
        data_classification, classification_reasons = classify_input_data(data)
        group_summary, statistics_table = summarize(data)
        plot_paths = make_plots(data, out_dir)
        data.to_csv(out_dir / "normalized_sample_level.csv", index=False, encoding="utf-8-sig")
        group_summary.to_csv(out_dir / "group_summary.csv", index=False, encoding="utf-8-sig")
        statistics_table.to_csv(out_dir / "ad_vs_hc_statistics.csv", index=False, encoding="utf-8-sig")
        write_qc_report(data, out_dir, plot_paths, data_classification, classification_reasons)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print("Analysis completed.")
    print(f"Input classification: {data_classification}")
    if data_classification.startswith("DEMONSTRATION"):
        print("WARNING: Results are synthetic demonstration output, not study findings.")
    print(f"Output directory: {out_dir.resolve()}")
    print("Files: normalized_sample_level.csv, group_summary.csv, ad_vs_hc_statistics.csv, QC_report.txt, plots/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

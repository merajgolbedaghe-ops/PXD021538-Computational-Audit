#!/usr/bin/env python3
"""Generate manuscript figures from curated, non-participant-level CSV inputs.

The quantitative source tables are transcribed from the published article and
its supplement. No individual-level patient data are included or inferred.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_DIR = PROJECT_ROOT / "data" / "derived"
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / "figures" / "generated"

PALETTE = {
    "navy": "#16324F",
    "blue": "#2878A5",
    "teal": "#238A8D",
    "green": "#32865A",
    "amber": "#D69A2D",
    "orange": "#CB6D3E",
    "red": "#B54747",
    "grey": "#667085",
    "light": "#F2F4F7",
    "ink": "#243447",
    "grid": "#D0D5DD",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_inputs(data_dir: Path):
    targets_path = data_dir / "figure_data_56_targets.csv"
    table1_path = data_dir / "figure_data_table1_published_contrasts.csv"
    table_s4_path = data_dir / "figure_data_tableS4_treatment.csv"
    mass_rt_path = data_dir / "figure_data_mass_rt_crosswalk.csv"
    manifest_path = PROJECT_ROOT / "data" / "source_manifests" / "PXD021538_file_manifest.csv"

    targets = pd.read_csv(targets_path, encoding="utf-8-sig")
    table1 = pd.read_csv(table1_path, encoding="utf-8-sig")
    table_s4 = pd.read_csv(table_s4_path, encoding="utf-8-sig")
    mass_rt = pd.read_csv(mass_rt_path, encoding="utf-8-sig")
    manifest = pd.read_csv(manifest_path, encoding="utf-8-sig")

    required = {
        "targets": {"S2_no", "target", "protein_family", "evidence_grade"},
        "table1": {"analyte", "AD_mean_XIC_x1e5", "HC_mean_XIC_x1e5", "published_significance", "AD_over_HC_mean_ratio"},
        "table_s4": {"analyte", "group", "group_n", "published_mean_XIC_x1e5", "detected_n", "source_status"},
        "mass_rt": {"S2_target", "delta_mass_Da", "delta_mass_ppm", "S2_RT_min", "workbook_RT_min", "delta_RT_min"},
        "manifest": {"file_name", "file_category", "size_bytes", "publication_date"},
    }
    frames = {"targets": targets, "table1": table1, "table_s4": table_s4, "mass_rt": mass_rt, "manifest": manifest}
    for key, columns in required.items():
        missing = columns - set(frames[key].columns)
        if missing:
            raise ValueError(f"{key} input is missing columns: {', '.join(sorted(missing))}")

    # Figure 1: retain the exact public PRIDE manifest snapshot used for the workflow count.
    if len(manifest) != 43 or manifest["file_name"].duplicated().any():
        raise ValueError("The PRIDE manifest snapshot must contain 43 unique file records.")

    # Figure 2 and Figure 3: one unique row for each of the 56 S2 targets.
    if len(targets) != 56 or targets["S2_no"].duplicated().any():
        raise ValueError("The target audit input must contain exactly 56 unique S2_no entries.")
    if targets[["target", "protein_family", "evidence_grade"]].isna().any().any():
        raise ValueError("Target names, protein families and evidence grades cannot be missing.")
    grade_counts = targets["evidence_grade"].value_counts().to_dict()
    expected_grades = {"A": 29, "B": 25, "C": 1, "D": 1}
    if grade_counts != expected_grades:
        raise ValueError(f"Unexpected evidence-grade data: {grade_counts}; expected {expected_grades}")
    if not set(targets["evidence_grade"].astype(str)).issubset({"A", "B", "C", "D"}):
        raise ValueError("Evidence grades must be A, B, C or D.")

    # Figure 4: ensure the stored ratios reproduce the ratio of published means.
    if len(table1) != 24 or table1["analyte"].duplicated().any():
        raise ValueError("Table 1 input must contain 24 unique analyte contrasts with numeric means.")
    table1_numeric = ["AD_mean_XIC_x1e5", "HC_mean_XIC_x1e5", "AD_over_HC_mean_ratio"]
    for column in table1_numeric:
        table1[column] = pd.to_numeric(table1[column], errors="coerce")
    if not np.isfinite(table1[table1_numeric].to_numpy(dtype=float)).all():
        raise ValueError("Table 1 means and ratios must be finite numeric values.")
    if (table1[["AD_mean_XIC_x1e5", "HC_mean_XIC_x1e5"]] <= 0).any().any():
        raise ValueError("Table 1 group means must be positive; non-detection must not be encoded as zero.")
    if not set(table1["published_significance"].astype(str)).issubset({"Significant", "NS"}):
        raise ValueError("Unexpected Table 1 significance label; expected 'Significant' or 'NS'.")
    calculated_ratios = table1["AD_mean_XIC_x1e5"] / table1["HC_mean_XIC_x1e5"]
    if not np.allclose(calculated_ratios, table1["AD_over_HC_mean_ratio"], rtol=1e-6, atol=1e-8):
        raise ValueError("Stored Table 1 ratios do not match AD_mean_XIC_x1e5 / HC_mean_XIC_x1e5.")
    # Plot from the calculated values, not from an unchecked derived column.
    table1["AD_over_HC_mean_ratio"] = calculated_ratios

    # Figure S1: 13 analytes x 4 groups, preserving ND and ambiguous source values.
    expected_groups = {"G1", "G2", "G3", "HC"}
    expected_group_sizes = {"G1": 19, "G2": 8, "G3": 8, "HC": 34}
    if table_s4.duplicated(["analyte", "group"]).any():
        raise ValueError("Table S4 contains duplicate analyte/group rows.")
    if len(table_s4) != 52 or table_s4["analyte"].nunique() != 13:
        raise ValueError("Table S4 input must contain 13 analytes x 4 groups (52 rows).")
    if set(table_s4["group"].astype(str)) != expected_groups:
        raise ValueError(f"Table S4 groups must be exactly {sorted(expected_groups)}.")
    for group, expected_n in expected_group_sizes.items():
        group_rows = table_s4.loc[table_s4["group"].eq(group)]
        observed_sizes = pd.to_numeric(group_rows["group_n"], errors="coerce").dropna().unique()
        if len(observed_sizes) != 1 or int(observed_sizes[0]) != expected_n:
            raise ValueError(f"Table S4 group size for {group} must consistently equal {expected_n}.")
    table_s4["published_mean_XIC_x1e5"] = pd.to_numeric(table_s4["published_mean_XIC_x1e5"], errors="coerce")
    table_s4["detected_n"] = pd.to_numeric(table_s4["detected_n"], errors="coerce")
    allowed_status = {"numeric", "ND", "ambiguous"}
    if not set(table_s4["source_status"].astype(str)).issubset(allowed_status):
        raise ValueError("Table S4 source_status must be numeric, ND or ambiguous.")
    numeric_rows = table_s4["source_status"].eq("numeric")
    if table_s4.loc[numeric_rows, "published_mean_XIC_x1e5"].isna().any():
        raise ValueError("Numeric Table S4 rows must have a parsed published mean.")
    if table_s4.loc[numeric_rows, "detected_n"].isna().any():
        raise ValueError("Numeric Table S4 rows must have a detection count.")
    if (table_s4.loc[numeric_rows, "published_mean_XIC_x1e5"] <= 0).any():
        raise ValueError("Numeric Table S4 means must be positive.")
    if (table_s4.loc[numeric_rows, "detected_n"] > table_s4.loc[numeric_rows, "group_n"]).any():
        raise ValueError("Table S4 detected counts cannot exceed their group sample sizes.")
    if table_s4.loc[~numeric_rows, "published_mean_XIC_x1e5"].notna().any():
        raise ValueError("ND/ambiguous Table S4 values must remain missing, not numeric guesses.")

    # Figure S2: seven explicitly crosswalked records and reproducible RT deltas.
    if len(mass_rt) != 7 or mass_rt["S2_target"].duplicated().any():
        raise ValueError("Mass/RT crosswalk must contain seven unique S2 target records.")
    numeric_mass_rt = ["delta_mass_Da", "delta_mass_ppm", "S2_RT_min", "workbook_RT_min", "delta_RT_min"]
    for column in numeric_mass_rt:
        mass_rt[column] = pd.to_numeric(mass_rt[column], errors="coerce")
    if not np.isfinite(mass_rt[numeric_mass_rt].to_numpy(dtype=float)).all():
        raise ValueError("Mass/RT crosswalk values must be finite numeric values.")
    calculated_delta_rt = mass_rt["workbook_RT_min"] - mass_rt["S2_RT_min"]
    if not np.allclose(calculated_delta_rt, mass_rt["delta_RT_min"], rtol=1e-6, atol=1e-8):
        raise ValueError("Stored RT deltas do not match workbook_RT_min - S2_RT_min.")

    return targets, table1, table_s4, mass_rt, manifest


def save(fig, output_dir: Path, stem: str):
    png = output_dir / f"{stem}.png"
    svg = output_dir / f"{stem}.svg"
    print(f"    Saving PNG: {png.name}", flush=True)
    fig.savefig(png, dpi=300, bbox_inches="tight")
    print(f"    PNG saved:  {png.name}", flush=True)
    print(f"    Saving SVG: {svg.name}", flush=True)
    fig.savefig(svg, bbox_inches="tight")
    print(f"    SVG saved:  {svg.name}", flush=True)
    plt.close(fig)
    return [png, svg]


def figure_1_workflow(output_dir: Path, manifest_count: int):
    fig, ax = plt.subplots(figsize=(12, 7.0))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 8)
    ax.axis("off")
    ax.text(6, 7.55, "Computational audit workflow for PRIDE PXD021538", ha="center", va="center",
            fontsize=15, fontweight="bold", color=PALETTE["navy"])
    boxes = [
        (0.45, 5.55, 2.45, 1.15, "1  PUBLIC DATA", f"PRIDE project manifest\n{manifest_count} file records", PALETTE["navy"]),
        (3.45, 5.55, 2.45, 1.15, "2  FILE QC", "Checksums and\nannotation inventory", PALETTE["blue"]),
        (6.45, 5.55, 2.45, 1.15, "3  SPECTRAL AUDIT", "HTML / MGF / ProtXML\nmanual workbooks", PALETTE["teal"]),
        (9.45, 5.55, 2.1, 1.15, "4  CROSSWALK", "56 S2 targets\nvs. public evidence", PALETTE["green"]),
    ]
    for x, y, w, h, title, body, color in boxes:
        patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.12",
                               linewidth=1.5, edgecolor=color, facecolor="#FFFFFF")
        ax.add_patch(patch)
        ax.text(x + 0.13, y + h - 0.27, title, ha="left", va="center", fontsize=9.0,
                fontweight="bold", color=color)
        ax.text(x + w / 2, y + 0.39, body, ha="center", va="center", fontsize=8.2,
                color=PALETTE["ink"], linespacing=1.35)
    for x1, x2 in [(2.92, 3.40), (5.92, 6.40), (8.92, 9.40)]:
        ax.add_patch(FancyArrowPatch((x1, 6.12), (x2, 6.12), arrowstyle="-|>", mutation_scale=13,
                                     linewidth=1.4, color=PALETTE["grey"]))

    # Evidence grading box
    grade_box = FancyBboxPatch((2.1, 3.45), 7.8, 1.05, boxstyle="round,pad=0.10,rounding_size=0.12",
                               linewidth=1.6, edgecolor=PALETTE["amber"], facecolor="#FFFCF5")
    ax.add_patch(grade_box)
    ax.text(6, 4.18, "5  PROJECT-DEFINED EVIDENCE GRADING", ha="center", va="center",
            fontsize=9.6, fontweight="bold", color="#875A10")
    ax.text(6, 3.79, "A: 29   |   B: 25   |   C: 1   |   D: 1   (identity evidence only)",
            ha="center", va="center", fontsize=10.4, color=PALETTE["ink"])
    ax.add_patch(FancyArrowPatch((10.5, 5.48), (8.3, 4.56), arrowstyle="-|>", mutation_scale=13,
                                 linewidth=1.4, color=PALETTE["grey"], connectionstyle="arc3,rad=-0.08"))

    # Computational prototype and reproducibility boundary
    code_box = FancyBboxPatch((0.55, 1.15), 4.85, 1.35, boxstyle="round,pad=0.10,rounding_size=0.12",
                              linewidth=1.4, edgecolor=PALETTE["blue"], facecolor="#F5FAFF")
    ax.add_patch(code_box)
    ax.text(2.98, 2.14, "6  PYTHON XIC PIPELINE", ha="center", va="center", fontsize=9.4,
            fontweight="bold", color=PALETTE["blue"])
    ax.text(2.98, 1.68, "Validation, Leu-enkephalin correction, TPC normalization,\nmissingness-aware summaries and exploratory statistics",
            ha="center", va="center", fontsize=8.1, color=PALETTE["ink"], linespacing=1.4)
    lim_box = FancyBboxPatch((6.0, 1.15), 5.45, 1.35, boxstyle="round,pad=0.10,rounding_size=0.12",
                             linewidth=1.4, edgecolor=PALETTE["red"], facecolor="#FFF8F6")
    ax.add_patch(lim_box)
    ax.text(8.72, 2.14, "REPRODUCIBILITY BOUNDARY", ha="center", va="center", fontsize=9.4,
            fontweight="bold", color=PALETTE["red"])
    ax.text(8.72, 1.68, "No validated spectrum-to-donor crosswalk; no individual XIC/TPC table;\nPipeline demonstration tested on synthetic data only",
            ha="center", va="center", fontsize=8.1, color=PALETTE["ink"], linespacing=1.4)
    ax.add_patch(FancyArrowPatch((6, 3.37), (4.8, 2.57), arrowstyle="-|>", mutation_scale=13,
                                 linewidth=1.2, color=PALETTE["grey"], connectionstyle="arc3,rad=0.08"))
    ax.add_patch(FancyArrowPatch((6.6, 3.37), (7.2, 2.57), arrowstyle="-|>", mutation_scale=13,
                                 linewidth=1.2, color=PALETTE["grey"], connectionstyle="arc3,rad=-0.08"))
    ax.text(6, 0.55, "Manual annotations and published aggregate tables support an audit—not a patient-level quantitative reanalysis.",
            ha="center", va="center", fontsize=8.0, color=PALETTE["grey"])
    fig.tight_layout()
    return save(fig, output_dir, "Figure_1_Audit_Workflow")


def figure_2_grades(targets: pd.DataFrame, output_dir: Path):
    order = ["A", "B", "C", "D"]
    counts = targets["evidence_grade"].value_counts().reindex(order, fill_value=0)
    colors = [PALETTE["green"], PALETTE["amber"], PALETTE["orange"], PALETTE["grey"]]
    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    y = np.arange(len(order))
    bars = ax.barh(y, counts.values, color=colors, height=0.62, edgecolor="white", linewidth=0.8)
    ax.set_yticks(y, labels=[f"Grade {g}" for g in order])
    ax.invert_yaxis()
    ax.set_xlim(0, 35)
    ax.set_xlabel("Number of Supplementary Table S2 targets")
    ax.set_title("Target-level evidence grades across the 56 S2 entries", loc="left", fontweight="bold", pad=12)
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    for bar, g, n in zip(bars, order, counts.values):
        ax.text(n + 0.5, bar.get_y() + bar.get_height() / 2, f"{n}  ({n / 56 * 100:.1f}%)",
                va="center", fontsize=9, fontweight="bold", color=PALETTE["ink"])
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.text(0.13, 0.025, "Project-defined identity-evidence categories; not FDR, donor-assignment or clinical-validity scores.",
             fontsize=7.6, color=PALETTE["grey"])
    fig.tight_layout(rect=[0, 0.07, 1, 1])
    return save(fig, output_dir, "Figure_2_Evidence_Grade_Distribution")


def figure_3_family_matrix(targets: pd.DataFrame, output_dir: Path):
    order = ["A", "B", "C", "D"]
    pivot = pd.crosstab(targets["protein_family"], targets["evidence_grade"]).reindex(columns=order, fill_value=0)
    pivot = pivot.loc[pivot.sum(axis=1).sort_values(ascending=False).index]
    data = pivot.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(9.0, 6.0))
    im = ax.imshow(data, aspect="auto", cmap="Blues", vmin=0, vmax=max(data.max(), 1))
    ax.set_xticks(np.arange(len(order)), labels=order)
    ax.set_yticks(np.arange(len(pivot.index)), labels=pivot.index)
    ax.set_xlabel("Evidence grade")
    ax.set_title("Distribution of evidence grades by protein / peptide family", loc="left", fontweight="bold", pad=12)
    ax.set_xticks(np.arange(-0.5, len(order), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(pivot.index), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            value = int(data[i, j])
            color = "white" if value >= max(2, data.max() * 0.55) else PALETTE["ink"]
            ax.text(j, i, str(value) if value else "–", ha="center", va="center", fontsize=8.5,
                    fontweight="bold", color=color)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03)
    cbar.set_label("Number of S2 targets")
    fig.text(0.12, 0.025, "Cells count S2 targets; they do not count spectra, annotation panels or participants.",
             fontsize=7.5, color=PALETTE["grey"])
    fig.tight_layout(rect=[0, 0.06, 1, 1])
    return save(fig, output_dir, "Figure_3_Family_Grade_Matrix")


def figure_4_table1(table1: pd.DataFrame, output_dir: Path):
    data = table1.copy().sort_values("AD_over_HC_mean_ratio", ascending=True)
    fig, ax = plt.subplots(figsize=(9.0, 8.0))
    y = np.arange(len(data))
    colors = [PALETTE["blue"] if str(x).lower() == "significant" else PALETTE["amber"]
              for x in data["published_significance"]]
    for yi, (_, row), color in zip(y, data.iterrows(), colors):
        ratio = float(row["AD_over_HC_mean_ratio"])
        ax.plot([1, ratio], [yi, yi], color="#C9D2DC", linewidth=1.2, zorder=1)
        ax.scatter(ratio, yi, s=48, color=color, edgecolor="white", linewidth=0.6, zorder=3)
    ax.axvline(1, color=PALETTE["ink"], linestyle="--", linewidth=1.0)
    ax.set_xscale("log", base=2)
    ax.set_xlim(0.75, 40)
    ax.set_xticks([1, 2, 4, 8, 16, 32], labels=["1", "2", "4", "8", "16", "32"])
    ax.set_yticks(y, labels=data["analyte"])
    ax.set_xlabel("Ratio of published group means (AD / HC; log₂-scaled axis)")
    ax.set_title("Descriptive AD-to-control ratios for published Table 1 outcomes", loc="left", fontweight="bold", pad=12)
    ax.grid(axis="x", which="major", alpha=0.22)
    ax.set_axisbelow(True)
    legend = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["blue"], markeredgecolor="white", markersize=7, label="Published p < 0.05"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=PALETTE["amber"], markeredgecolor="white", markersize=7, label="Published nonsignificant"),
    ]
    ax.legend(handles=legend, loc="lower right", frameon=False)
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.text(0.13, 0.018,
             "Ratios use rounded published means; no individual-level data, confidence intervals or new tests were generated. S100A8-SNO is excluded because HC was reported as not detected.",
             fontsize=7.0, color=PALETTE["grey"], wrap=True)
    fig.tight_layout(rect=[0, 0.075, 1, 1])
    return save(fig, output_dir, "Figure_4_Table1_AD_HC_Mean_Ratios")


def figure_s1_treatment(table_s4: pd.DataFrame, output_dir: Path):
    groups = ["G1", "G2", "G3", "HC"]
    sizes = {group: int(table_s4.loc[table_s4["group"].eq(group), "group_n"].iloc[0]) for group in groups}
    analytes = list(dict.fromkeys(table_s4["analyte"].astype(str)))
    vals = np.full((len(analytes), len(groups)), np.nan)
    text_labels = [["" for _ in groups] for _ in analytes]
    ambiguous = []
    for i, analyte in enumerate(analytes):
        for j, group in enumerate(groups):
            row = table_s4[(table_s4["analyte"].astype(str) == analyte) & (table_s4["group"] == group)]
            if row.empty:
                text_labels[i][j] = "missing"
                ambiguous.append((i, j))
                continue
            r = row.iloc[0]
            status = str(r["source_status"])
            if status == "numeric" and pd.notna(r["published_mean_XIC_x1e5"]):
                vals[i, j] = float(r["published_mean_XIC_x1e5"])
                detected = "" if pd.isna(r["detected_n"]) else str(int(r["detected_n"]))
                text_labels[i][j] = f"{vals[i, j]:g}\n({detected})"
            elif status.upper() == "ND":
                text_labels[i][j] = "ND"
            else:
                text_labels[i][j] = "ambig."
                ambiguous.append((i, j))
    finite = vals[np.isfinite(vals)]
    if finite.size == 0 or np.any(finite <= 0):
        raise ValueError("Table S4 contains no positive numeric means for log-scaled heatmap.")
    fig, ax = plt.subplots(figsize=(9.1, 7.0))
    masked = np.ma.masked_invalid(vals)
    im = ax.imshow(masked, aspect="auto", cmap="YlGnBu", norm=LogNorm(vmin=float(finite.min()), vmax=float(finite.max())))
    ax.set_xticks(np.arange(4), labels=[f"{g}\n(n={sizes[g]})" for g in groups])
    ax.set_yticks(np.arange(len(analytes)), labels=analytes)
    ax.set_title("Published treatment-subgroup XIC means (Table S4)", loc="left", fontweight="bold", pad=12)
    ax.set_xlabel("Treatment subgroup")
    ax.set_xticks(np.arange(-0.5, 4, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(analytes), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", bottom=False, left=False)
    norm = im.norm
    for i in range(len(analytes)):
        for j in range(4):
            label = text_labels[i][j]
            if np.isfinite(vals[i, j]):
                color = "white" if norm(vals[i, j]) > 0.58 else PALETTE["ink"]
            else:
                color = PALETTE["red"] if label == "ambig." else PALETTE["grey"]
                ax.add_patch(plt.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False,
                                           hatch="///", edgecolor="#98A2B3", linewidth=0.5))
            ax.text(j, i, label, ha="center", va="center", fontsize=7.5, fontweight="bold", color=color)
    cbar = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03)
    cbar.set_label("Published mean XIC × 10⁵ (log colour scale)")
    fig.text(0.11, 0.015,
             "Cells show mean XIC × 10⁵ and detection count. ND = reported not detected; ambig. = source value could not be parsed reliably. Cystatin B total HC is reproduced as printed in S4 despite conflict with Table 1.",
             fontsize=6.9, color=PALETTE["grey"], wrap=True)
    fig.tight_layout(rect=[0, 0.075, 1, 1])
    return save(fig, output_dir, "Figure_S1_Treatment_Subgroup_Heatmap")


def figure_s2_mass_rt(mass_rt: pd.DataFrame, output_dir: Path):
    fig, ax = plt.subplots(figsize=(8.5, 5.3))
    # Group exact overlapping coordinates rather than drawing indistinguishable labels.
    grouped = mass_rt.groupby(["delta_RT_min", "delta_mass_ppm"], dropna=False, sort=False)
    for (delta_rt, delta_mass), rows in grouped:
        count = len(rows)
        ax.scatter(delta_rt, delta_mass, s=62 + 18 * (count - 1), color=PALETTE["blue"],
                   edgecolor="white", linewidth=0.7, zorder=3)
        if count > 1 and all("α-defensin" in str(x) for x in rows["S2_target"]):
            label = f"α-defensins 1–3 ({count} overlapping entries)"
        else:
            label = str(rows.iloc[0]["S2_target"])
            if count > 1:
                label += f" ({count} overlapping entries)"
        if label.startswith("α-defensins 1–3"):
            offset = (10, -28)
        elif "α-defensin 4" in label:
            offset = (10, 16)
        elif "Fr. des1-12" in label:
            offset = (10, 13)
        elif "Fr. des1-13" in label:
            offset = (10, 10)
        elif "Fr. des1-4" in label:
            offset = (10, -2)
        else:
            offset = (6, 6)
        ax.annotate(label, (delta_rt, delta_mass), xytext=offset, textcoords="offset points",
                    fontsize=7.2, color=PALETTE["ink"],
                    arrowprops={"arrowstyle": "-", "color": PALETTE["grey"], "lw": 0.55})
    ax.axhline(0, color=PALETTE["grey"], linewidth=1, linestyle="--")
    ax.set_xlabel("Retention-time difference (workbook − S2; min)")
    ax.set_ylabel("Precursor-mass difference (ppm; workbook − S2)")
    ax.set_title("Precursor-mass and retention-time differences in seven crosswalked forms",
                 loc="left", fontweight="bold", pad=12)
    ax.grid(alpha=0.2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.text(0.12, 0.02,
             "Workbook-to-S2 matches from the final three annotation workbooks. Close precursor mass does not independently confirm sequence, PTM localization, acquisition equivalence or donor identity.",
             fontsize=7.2, color=PALETTE["grey"], wrap=True)
    fig.tight_layout(rect=[0, 0.08, 1, 1])
    return save(fig, output_dir, "Figure_S2_Mass_RT_Crosswalk")


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate PXD021538 manuscript figures from curated CSV inputs.")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR, help="Folder containing the four derived CSV inputs.")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR, help="Folder where PNG and SVG figures will be written.")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    targets, table1, table_s4, mass_rt, manifest = load_inputs(args.data_dir)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.titlesize": 12, "axes.labelsize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "legend.fontsize": 8, "figure.facecolor": "white",
        "axes.facecolor": "white", "savefig.facecolor": "white",
        "svg.fonttype": "none",
    })

    input_paths = {
        "targets": args.data_dir / "figure_data_56_targets.csv",
        "table1": args.data_dir / "figure_data_table1_published_contrasts.csv",
        "table_s4": args.data_dir / "figure_data_tableS4_treatment.csv",
        "mass_rt": args.data_dir / "figure_data_mass_rt_crosswalk.csv",
        "manifest": PROJECT_ROOT / "data" / "source_manifests" / "PXD021538_file_manifest.csv",
    }
    specs = [
        ("Figure 1", "Audit workflow", "figure_1_workflow", ["manifest"], lambda: figure_1_workflow(args.output_dir, len(manifest))),
        ("Figure 2", "Evidence-grade distribution", "figure_2_grades", ["targets"], lambda: figure_2_grades(targets, args.output_dir)),
        ("Figure 3", "Family-by-grade matrix", "figure_3_family_matrix", ["targets"], lambda: figure_3_family_matrix(targets, args.output_dir)),
        ("Figure 4", "Published Table 1 AD/HC mean ratios", "figure_4_table1", ["table1"], lambda: figure_4_table1(table1, args.output_dir)),
        ("Figure S1", "Published Table S4 treatment subgroup heatmap", "figure_s1_treatment", ["table_s4"], lambda: figure_s1_treatment(table_s4, args.output_dir)),
        ("Figure S2", "Mass/RT crosswalk", "figure_s2_mass_rt", ["mass_rt"], lambda: figure_s2_mass_rt(mass_rt, args.output_dir)),
    ]

    manifest_rows = []
    outputs = []
    for figure_id, title, function_name, input_keys, generate in specs:
        print(f"[{figure_id}] {title} — starting", flush=True)
        generated_paths = generate()
        print(f"[{figure_id}] complete", flush=True)
        source_names = [input_paths[key].name for key in input_keys]
        source_hashes = [f"{input_paths[key].name}:{_sha256(input_paths[key])}" for key in input_keys]
        for path in generated_paths:
            outputs.append(path)
            manifest_rows.append({
                "figure_id": figure_id,
                "figure_title": title,
                "generator_function": function_name,
                "source_inputs": ";".join(source_names) if source_names else "none (schematic)",
                "source_sha256": ";".join(source_hashes) if source_hashes else "none",
                "output_file": path.name,
                "format": path.suffix.lstrip("."),
                "output_sha256": _sha256(path),
            })

    pd.DataFrame(manifest_rows).to_csv(args.output_dir / "figure_manifest.csv", index=False)
    print(f"Figures generated: {len(outputs)} (six figures in PNG and SVG)")
    print(f"Input counts: targets={len(targets)}, grades={targets.evidence_grade.value_counts().to_dict()}, Table1 contrasts={len(table1)}, TableS4 rows={len(table_s4)}, mass/RT matches={len(mass_rt)}")
    print(f"Output directory: {args.output_dir.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

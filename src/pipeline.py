"""
Prenatal Imaging Data Pipeline
Origin Medical -- Data Operations Role Challenge

Run from the project root:
    python src/pipeline.py

Inputs:
    RC-Datasets/patient_studies.csv
    RC-Datasets/fetal_biometry.csv

Outputs are written to:
    outputs/analysis_ready.csv
    outputs/clinic_summary.csv
    outputs/data_quality_summary.csv
    outputs/clinic_summary.png
"""

import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STUDIES_PATH = ROOT / "RC-Datasets" / "patient_studies.csv"
BIOMETRY_PATH = ROOT / "RC-Datasets" / "fetal_biometry.csv"
OUTPUT_DIR = ROOT / "outputs"


def load_data(studies_path=STUDIES_PATH, biometry_path=BIOMETRY_PATH):
    studies = pd.read_csv(studies_path)
    biometry = pd.read_csv(biometry_path)
    required_studies = {"study_id", "clinic_id", "scan_date", "gestational_age_at_scan", "notes"}
    required_biometry = {"study_id", "bpd_mm", "hc_mm", "ac_mm", "fl_mm", "device_manufacturer"}
    missing_s = required_studies - set(studies.columns)
    missing_b = required_biometry - set(biometry.columns)
    if missing_s or missing_b:
        raise ValueError(f"Missing required columns: studies={sorted(missing_s)}, biometry={sorted(missing_b)}")
    return studies, biometry


def parse_notes(value):
    if pd.isna(value):
        return {}
    raw = str(value).strip()
    if not raw.startswith("{"):
        return {}
    try:
        parsed = json.loads(raw)
        return parsed if isinstance(parsed, dict) else {}
    except (json.JSONDecodeError, TypeError):
        return {}


def normalize_gestational_age(value):
    """Return decimal weeks; numeric values above 45 are treated as days."""
    if pd.isna(value):
        return np.nan
    raw = str(value).strip().lower()
    match = re.fullmatch(r"(\d+)\s*w(?:eeks?)?\s*(\d+)\s*d?", raw)
    if match:
        weeks, days = int(match.group(1)), int(match.group(2))
        if days > 6:
            return np.nan
        result = weeks + days / 7
    else:
        match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*weeks?", raw)
        if match:
            result = float(match.group(1))
        else:
            try:
                result = float(raw)
            except ValueError:
                return np.nan
            if result > 45:
                result = result / 7  # values such as 189 represent days
    # Broad validation; implausible values are not silently retained.
    return result if 0 <= result <= 45 else np.nan


def normalize_device_manufacturer(value):
    if pd.isna(value) or not str(value).strip():
        return "Unknown"
    name = re.sub(r"[^a-z0-9]+", "", str(value).lower())
    if name in {"ge", "gehealthcare"}:
        return "GE Healthcare"
    if name in {"philips", "philipshealthcare"}:
        return "Philips"
    if name in {"samsung", "samsungmedison"}:
        return "Samsung"
    if name in {"canon", "canonmedical"}:
        return "Canon Medical"
    return str(value).strip().title()


def clean_studies(studies):
    df = studies.copy()
    # Exact repeated rows are safe to remove; conflicting duplicate IDs are retained for audit.
    df = df.drop_duplicates()
    df["study_id"] = df["study_id"].astype("string").str.strip()
    df["clinic_id"] = df["clinic_id"].astype("string").str.strip()
    df["gestational_age_weeks"] = df["gestational_age_at_scan"].apply(normalize_gestational_age)

    # Mixed date formats occur in the source. Default assumption for slash dates is month/day/year.
    df["scan_date_parsed"] = pd.to_datetime(
        df["scan_date"].astype("string").str.strip(),
        format="mixed", errors="coerce", dayfirst=False, utc=True
    )

    df["delivery_context"] = df["notes"].apply(parse_notes)
    df["maternal_age_clean"] = pd.to_numeric(df["maternal_age"], errors="coerce")
    df.loc[~df["maternal_age_clean"].between(12, 55), "maternal_age_clean"] = np.nan

    df["birth_weight_g_clean"] = pd.to_numeric(df["birth_weight_g"], errors="coerce")
    kg_mask = df["birth_weight_g_clean"].between(0.5, 10)
    df.loc[kg_mask, "birth_weight_g_clean"] *= 1000
    df.loc[~df["birth_weight_g_clean"].between(200, 6000), "birth_weight_g_clean"] = np.nan
    return df


def clean_biometry(biometry):
    df = biometry.copy().drop_duplicates()
    df["study_id"] = df["study_id"].astype("string").str.strip()
    df["device_manufacturer_clean"] = df["device_manufacturer"].apply(normalize_device_manufacturer)
    for col in ["bpd_mm", "hc_mm", "ac_mm", "fl_mm"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def merge_datasets(studies, biometry):
    # Preserve every study, including those without a matching biometry record.
    # Multiple biometry rows per study are retained because they may be separate image/measurement sets.
    return studies.merge(
        biometry, on="study_id", how="left", validate="one_to_many",
        indicator="biometry_merge"
    )


def flag_high_risk(merged, clinic_thresholds):
    # Vectorized lookup avoids nested Python loops and scales much better.
    threshold_map = clinic_thresholds.set_index("clinic_id")["min_ga_weeks"]
    out = merged.copy()
    thresholds = out["clinic_id"].map(threshold_map)
    out["early_review_flag"] = (
        out["gestational_age_weeks"].notna()
        & thresholds.notna()
        & (out["gestational_age_weeks"] < thresholds)
    )
    return out


def summarize_by_clinic(merged):
    # Reduce multiple biometry sets to one study-level value before clinic aggregation,
    # so repeat measurement sets do not give a study extra weight.
    study_level = (
        merged.groupby("study_id", as_index=False)
        .agg(
            clinic_id=("clinic_id", "first"),
            gestational_age_weeks=("gestational_age_weeks", "first"),
            bpd_mm=("bpd_mm", "mean"),
            early_review_flag=("early_review_flag", "first"),
            has_biometry=("bpd_mm", lambda values: values.notna().any()),
        )
    )
    return (
        study_level.groupby("clinic_id", dropna=False)
        .agg(
            n_studies=("study_id", "nunique"),
            avg_gestational_age=("gestational_age_weeks", "mean"),
            avg_bpd_mm=("bpd_mm", "mean"),
            pct_flagged=("early_review_flag", "mean"),
            studies_without_biometry=("has_biometry", lambda values: int((~values).sum())),
            pct_studies_without_biometry=("has_biometry", lambda values: 100 * (~values).mean()),
        )
        .reset_index()
    )


def make_quality_summary(merged, studies, biometry):
    rows = [
        ("study_rows_after_exact_deduplication", len(studies)),
        ("unique_study_ids", studies["study_id"].nunique()),
        ("biometry_rows_after_exact_deduplication", len(biometry)),
        ("unique_biometry_study_ids", biometry["study_id"].nunique()),
        ("studies_without_biometry", int((~studies["study_id"].isin(biometry["study_id"])).sum())),
        ("biometry_ids_without_study", int((~biometry["study_id"].isin(studies["study_id"])).sum())),
        ("studies_with_invalid_or_missing_gestational_age", int(studies["gestational_age_weeks"].isna().sum())),
        ("invalid_or_missing_scan_dates", int(studies["scan_date_parsed"].isna().sum())),
        ("invalid_or_missing_maternal_age", int(studies["maternal_age_clean"].isna().sum())),
        ("invalid_or_missing_birth_weight", int(studies["birth_weight_g_clean"].isna().sum())),
        ("merged_rows", len(merged)),
        ("merged_unique_studies", merged["study_id"].nunique()),
    ]
    for col in ["bpd_mm", "hc_mm", "ac_mm", "fl_mm"]:
        rows.append((f"missing_{col}", int(merged[col].isna().sum())))
    return pd.DataFrame(rows, columns=["quality_check", "value"])


def plot_clinic_summary(summary, out_path):
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(summary["clinic_id"].astype(str), summary["avg_gestational_age"])
    ax.set_ylabel("Average gestational age at scan (weeks)")
    ax.set_xlabel("Clinic")
    ax.set_title("Average Gestational Age at Scan by Clinic")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    studies_raw, biometry_raw = load_data()
    print(f"Loaded {len(studies_raw)} study rows and {len(biometry_raw)} biometry rows.")

    studies = clean_studies(studies_raw)
    biometry = clean_biometry(biometry_raw)
    print(f"After exact duplicate removal: {len(studies)} study rows, {len(biometry)} biometry rows.")
    print(f"Duplicate study IDs remaining: {studies['study_id'].duplicated().sum()}")
    print(f"Duplicate biometry study IDs (multiple measurement sets): {biometry['study_id'].duplicated().sum()}")

    merged = merge_datasets(studies, biometry)
    print(f"Merged rows: {len(merged)}; unique studies: {merged['study_id'].nunique()}")

    clinic_thresholds = pd.DataFrame({
        "clinic_id": ["CLN-01", "CLN-02", "CLN-03", "CLN-04", "CLN-05", "CLN-06", "CLN-07"],
        "min_ga_weeks": [18, 20, 18, 22, 20, 18, 20],
    })
    merged = flag_high_risk(merged, clinic_thresholds)
    summary = summarize_by_clinic(merged)
    quality = make_quality_summary(merged, studies, biometry)

    merged.to_csv(OUTPUT_DIR / "analysis_ready.csv", index=False)
    summary.to_csv(OUTPUT_DIR / "clinic_summary.csv", index=False)
    quality.to_csv(OUTPUT_DIR / "data_quality_summary.csv", index=False)
    plot_clinic_summary(summary, OUTPUT_DIR / "clinic_summary.png")

    print("\\nClinic summary:")
    print(summary.to_string(index=False))
    print("\\nData quality checks:")
    print(quality.to_string(index=False))
    print(f"\\nOutputs saved in: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()

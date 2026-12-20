"""
Prenatal Imaging Data Pipeline
Origin Medical -- Data Operations Role Challenge

Run from the project root:
    python src/pipeline.py

Inputs:
    RC-Datasets/patient_studies.csv
    RC-Datasets/fetal_biometry.csv

Outputs (written to outputs/):
    analysis_ready.csv         one row per study, cleaned + merged
    clinic_summary.csv         per-clinic summary (includes the extra data-completeness metric)
    data_quality_summary.csv   counts of what was found / cleaned
    clinic_summary.png         chart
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

CLINIC_THRESHOLDS = {  # minimum gestational age (weeks) per clinic for early anomaly review
    "CLN-01": 18, "CLN-02": 20, "CLN-03": 18, "CLN-04": 22,
    "CLN-05": 20, "CLN-06": 18, "CLN-07": 20,
}


# ---------------------------------------------------------------- loading
def load_data():
    # Read everything as text; each column is converted explicitly below.
    studies = pd.read_csv(STUDIES_PATH, dtype=str)
    biometry = pd.read_csv(BIOMETRY_PATH, dtype=str)
    return studies, biometry


# ---------------------------------------------------------------- small cleaning helpers
def normalize_study_id(value):
    """' stu-00016 ', 'STU00016', 'STU-00016' -> 'STU-00016'."""
    if pd.isna(value):
        return np.nan
    match = re.fullmatch(r"stu-?(\d+)", str(value).strip().lower())
    return f"STU-{int(match.group(1)):05d}" if match else np.nan


def parse_notes(value):
    """Return the JSON in `notes` as a dict. Repairs the common breakages
    (trailing comma, missing closing brace). Free-text notes -> {}."""
    if pd.isna(value):
        return {}
    text = str(value).strip()
    if not text.startswith("{"):
        return {}
    text = re.sub(r",\s*}", "}", text)   # trailing comma
    if not text.endswith("}"):           # missing closing brace
        text += "}"
    try:
        parsed = json.loads(text)
        return parsed if isinstance(parsed, dict) else {}
    except json.JSONDecodeError:
        return {}


def normalize_gestational_age(value):
    """Return decimal weeks. Formats: '24w3d', '24.4', '26 weeks', and bare
    integers above 45 which are DAYS (e.g. 167 -> 23.9 weeks). Impossible -> NaN."""
    if pd.isna(value):
        return np.nan
    text = str(value).strip().lower()

    match = re.fullmatch(r"(\d+)\s*w\s*(\d+)\s*d", text)
    if match:
        weeks, days = int(match.group(1)), int(match.group(2))
        result = weeks + days / 7          # (original bug: days // 7)
    else:
        match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*weeks?", text)
        if match:
            result = float(match.group(1))
        else:
            try:
                result = float(text)
            except ValueError:
                return np.nan
            if result > 45:
                result = result / 7        # value is in days
    return result if 4 <= result <= 45 else np.nan   # e.g. '-4' -> NaN


def normalize_device_manufacturer(value):
    if pd.isna(value) or not str(value).strip():
        return "Unknown"
    name = re.sub(r"[^a-z]", "", str(value).lower())   # 'G.E. Healthcare' -> 'gehealthcare'
    for start, label in [("ge", "GE Healthcare"), ("philips", "Philips"),
                         ("samsung", "Samsung"), ("canon", "Canon Medical")]:
        if name.startswith(start):
            return label
    return str(value).strip().title()


def normalize_outcome(value):
    if pd.isna(value):
        return np.nan
    key = re.sub(r"[^a-z]", "", str(value).lower())   # 'Live Birth ', 'live_birth' -> 'livebirth'
    return {"livebirth": "Live birth", "stillbirth": "Stillbirth"}.get(key, np.nan)


def normalize_risk_flag(value):
    if pd.isna(value):
        return pd.NA
    key = str(value).strip().lower()
    if key in {"y", "yes", "1", "high"}:
        return True
    if key in {"n", "no", "0", "low", "normal"}:
        return False
    return pd.NA


# ---------------------------------------------------------------- table cleaning
def clean_studies(studies):
    df = studies.copy()
    df["study_id"] = df["study_id"].apply(normalize_study_id)
    df = df.drop_duplicates()                      # 6 exact duplicate rows
    df = df.drop_duplicates(subset="study_id")     # safety net: one row per study

    df["gestational_age_weeks"] = df["gestational_age_at_scan"].apply(normalize_gestational_age)

    # Slash dates are month/day/year (checked: image_path year/month always matches).
    df["scan_date_parsed"] = pd.to_datetime(
        df["scan_date"].str.strip(), format="mixed", dayfirst=False, errors="coerce", utc=True
    )

    # Turn the notes JSON into real columns.
    notes = df["notes"].apply(parse_notes)
    df["twin"] = notes.apply(lambda d: d.get("twin", pd.NA)).astype("boolean")
    df["presentation"] = notes.apply(lambda d: d.get("presentation", pd.NA))

    df["risk_flag_clean"] = df["risk_flag"].apply(normalize_risk_flag).astype("boolean")
    df["outcome_clean"] = df["outcome"].apply(normalize_outcome)

    # Maternal age: 3 and 130 are typos -> missing (we don't guess).
    df["maternal_age_clean"] = pd.to_numeric(df["maternal_age"], errors="coerce")
    df.loc[~df["maternal_age_clean"].between(12, 55), "maternal_age_clean"] = np.nan

    # Birth weight: a few rows are in kg (e.g. 3.1) instead of grams.
    weight = pd.to_numeric(df["birth_weight_g"], errors="coerce")
    weight = weight.where(weight >= 20, weight * 1000)
    df["birth_weight_g_clean"] = weight.where(weight.between(200, 7000))
    return df


def clean_biometry(biometry):
    df = biometry.copy()
    df["study_id"] = df["study_id"].apply(normalize_study_id)
    df = df.dropna(subset=["study_id"]).drop_duplicates()
    df["device_manufacturer_clean"] = df["device_manufacturer"].apply(normalize_device_manufacturer)
    for col in ["bpd_mm", "hc_mm", "ac_mm", "fl_mm"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def merge_datasets(studies, biometry):
    """One row per study. A study can have several biometry sets, so average
    them first; otherwise the join would repeat the study and double-count it."""
    per_study = biometry.groupby("study_id").agg(
        bpd_mm=("bpd_mm", "mean"),
        hc_mm=("hc_mm", "mean"),
        ac_mm=("ac_mm", "mean"),
        fl_mm=("fl_mm", "mean"),
        device_manufacturer_clean=("device_manufacturer_clean", "first"),
        n_biometry_sets=("bpd_mm", "size"),
    ).reset_index()
    # left join: keep studies that have no biometry
    merged = studies.merge(per_study, on="study_id", how="left", validate="one_to_one")
    merged["has_biometry"] = merged["n_biometry_sets"].notna()
    return merged


# ---------------------------------------------------------------- sanity check + flag
def flag_ga_biometry_mismatch(merged):
    """BPD grows with gestational age. If a study's BPD is far off that curve, its
    gestational age is probably a typo (e.g. STU-00099: GA '62' but a 79 mm BPD).
    Set that GA to missing. Optional check - delete if you want it simpler."""
    df = merged.copy()
    ok = df["gestational_age_weeks"].notna() & df["bpd_mm"].notna()
    curve = np.polyfit(df.loc[ok, "gestational_age_weeks"], df.loc[ok, "bpd_mm"], 2)
    error = df["bpd_mm"] - np.polyval(curve, df["gestational_age_weeks"])
    df["ga_biometry_mismatch"] = ok & (error.abs() > 4 * error[ok].std())
    df.loc[df["ga_biometry_mismatch"], "gestational_age_weeks"] = np.nan
    return df


def flag_early_review(merged):
    """True if GA is below the clinic's threshold. Unknown GA stays <NA> (not False)
    so that 'we don't know' is not counted as 'not flagged'."""
    df = merged.copy()
    threshold = df["clinic_id"].map(CLINIC_THRESHOLDS)
    flag = (df["gestational_age_weeks"] < threshold).astype("boolean")
    flag[df["gestational_age_weeks"].isna() | threshold.isna()] = pd.NA
    df["early_review_flag"] = flag
    return df


# ---------------------------------------------------------------- reporting
def summarize_by_clinic(merged):
    return (
        merged.groupby("clinic_id")
        .agg(
            n_studies=("study_id", "count"),
            n_known_ga=("gestational_age_weeks", "count"),
            avg_gestational_age=("gestational_age_weeks", "mean"),
            avg_bpd_mm=("bpd_mm", "mean"),
            pct_flagged=("early_review_flag", "mean"),     # among studies with known GA
            studies_without_biometry=("has_biometry", lambda v: int((~v).sum())),
            pct_studies_without_biometry=("has_biometry", lambda v: round(100 * (~v).mean(), 1)),  # extra metric
        )
        .reset_index()
    )


def make_quality_summary(studies_raw, biometry_raw, merged):
    rows = [
        ("study_rows_in_file", len(studies_raw)),
        ("unique_studies", len(merged)),
        ("exact_duplicate_study_rows_removed", len(studies_raw) - len(merged)),
        ("biometry_rows_in_file", len(biometry_raw)),
        ("studies_with_more_than_one_biometry_set", int((merged["n_biometry_sets"] > 1).sum())),
        ("studies_without_biometry", int((~merged["has_biometry"]).sum())),
        ("missing_or_invalid_gestational_age", int(merged["gestational_age_weeks"].isna().sum())),
        ("ga_inconsistent_with_biometry", int(merged["ga_biometry_mismatch"].sum())),
        ("unparseable_scan_dates", int(merged["scan_date_parsed"].isna().sum())),
        ("invalid_maternal_age", int((merged["maternal_age"].notna() & merged["maternal_age_clean"].isna()).sum())),
        ("missing_birth_weight", int(merged["birth_weight_g_clean"].isna().sum())),
    ]
    return pd.DataFrame(rows, columns=["quality_check", "value"])


def plot_clinic_summary(summary, out_path):
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(summary["clinic_id"], summary["avg_gestational_age"])
    ax.set_ylabel("Average gestational age at scan (weeks)")
    ax.set_xlabel("Clinic")
    ax.set_title("Average Gestational Age at Scan by Clinic")
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------- main
def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    studies_raw, biometry_raw = load_data()
    print(f"Loaded {len(studies_raw)} study rows and {len(biometry_raw)} biometry rows.")

    studies = clean_studies(studies_raw)
    biometry = clean_biometry(biometry_raw)

    merged = merge_datasets(studies, biometry)
    merged = flag_ga_biometry_mismatch(merged)
    merged = flag_early_review(merged)
    print(f"Merged dataset: {len(merged)} rows (one per study).")

    summary = summarize_by_clinic(merged)
    quality = make_quality_summary(studies_raw, biometry_raw, merged)

    merged.drop(columns=["notes"]).to_csv(OUTPUT_DIR / "analysis_ready.csv", index=False)
    summary.to_csv(OUTPUT_DIR / "clinic_summary.csv", index=False)
    quality.to_csv(OUTPUT_DIR / "data_quality_summary.csv", index=False)
    plot_clinic_summary(summary, OUTPUT_DIR / "clinic_summary.png")

    print("\nClinic summary:")
    print(summary.round(3).to_string(index=False))
    print("\nData quality checks:")
    print(quality.to_string(index=False))
    print(f"\nOutputs saved in: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
# Clinical Data Engineering – Data Operations Challenge

## Overview

This project is part of the Data Operations and Engineering role challenge from Origin Medical.

The task was to work with two datasets containing prenatal ultrasound study information and fetal biometry measurements. The original Python pipeline had a few issues and the data itself was not entirely clean, so the main goal was to fix the pipeline, handle inconsistencies, and make sure the final output could be used for further analysis.

I have kept the implementation focused on the requirements of the challenge rather than adding unnecessary complexity.

## Project Structure

```text
Origin_Medical_Challenge/
│
├── RC-Datasets/
│   ├── patient_studies.csv
│   └── fetal_biometry.csv
│
├── src/
│   └── pipeline.py
│
├── outputs/
│   ├── analysis_ready.csv
│   ├── clinic_summary.csv
│   ├── data_quality_summary.csv
│   └── clinic_summary.png
│
├── README.md
└── requirements.txt
```

## Tools and Libraries Used

- **Python** – Main language used for the pipeline.
- **Pandas** – Used for reading, cleaning, merging and analysing the datasets.
- **NumPy** – Used for numerical operations and handling missing values.
- **Matplotlib** – Used to generate the clinic comparison chart.
- **JSON** – Used to extract structured information from clinical notes.

## What I Worked On

### 1. Fixing the existing pipeline

I started by going through the original script and identifying the parts that were causing problems or could produce unreliable results.

Some of the changes included:

- Correcting the gestational age calculation so that days are converted into decimal weeks properly.
- Handling incorrectly formatted JSON in the notes column without stopping the entire pipeline.
- Improving the manufacturer name standardisation logic.
- Adding checks for missing columns and invalid data.
- Making file paths relative to the project directory.

### 2. Data cleaning and standardisation

Both datasets contained inconsistencies that needed to be handled before merging.

The following steps were implemented:

- Removed completely identical duplicate rows.
- Standardised study and clinic identifiers.
- Converted dates into a consistent datetime format.
- Converted gestational age values into decimal weeks.
- Checked maternal age values and marked implausible entries as missing.
- Standardised birth weight values into grams where values appeared to be recorded in kilograms.
- Converted fetal biometry measurements into numeric values.
- Standardised ultrasound device manufacturer names.

I chose to mark questionable values as missing instead of automatically deleting entire records. This helps preserve the available information for further investigation.

### 3. Merging the datasets

The two datasets were joined using `study_id`.

I used a left join instead of an inner join so that studies without corresponding biometry measurements would not disappear from the final dataset.

I also included merge indicators to make it easier to identify unmatched records.

### 4. Clinic-level analysis

After cleaning and merging the data, I generated a summary for each clinic.

The summary includes:

- Number of unique studies.
- Average gestational age at the time of scan.
- Average BPD measurement.
- Percentage of studies flagged for early review.
- Number and percentage of studies without biometry measurements.

The early review flag is calculated using the clinic-specific gestational age thresholds provided in the original pipeline.

### 5. Additional data quality analysis

Apart from the original clinic summary, I added a separate data quality report.

It helps identify:

- Missing gestational age values.
- Invalid dates.
- Implausible maternal age values.
- Invalid birth weight values.
- Missing biometry measurements.
- Biometry records that do not match any study.

I thought this would be useful because having a working pipeline is only part of the task. It is also important to understand how reliable the processed data actually is.

## How to Run the Project

### Prerequisites

Make sure Python is installed on your system.

### Step 1: Clone or download the project

```bash
git clone https://github.com/DMAbdulRazzaq/Origin_Medical_Challenge
cd Origin_Medical_Challenge
```

### Step 2: Create a virtual environment

```bash
python -m venv .venv
```

### Step 3: Activate the environment

For Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
```

### Step 4: Install dependencies

```bash
pip install -r requirements.txt
```

### Step 5: Run the pipeline

```bash
python src/pipeline.py
```

The generated files will be saved inside the `outputs` directory.

## Output Files

| File | Description |
|---|---|
| `analysis_ready.csv` | Cleaned and merged study and biometry data. |
| `clinic_summary.csv` | Summary statistics grouped by clinic. |
| `data_quality_summary.csv` | Overview of data quality issues. |
| `clinic_summary.png` | Visual comparison of average gestational age across clinics. |

## Assumptions and Decisions

A few decisions were necessary while handling the inconsistent data:

- Completely identical rows were treated as duplicates.
- Records with missing measurements were retained wherever possible.
- Numeric gestational age values above 45 were interpreted as days and converted into weeks.
- Birth weight values in a plausible kilogram range were converted into grams.
- Implausible maternal age and birth weight values were marked as missing rather than silently accepted.
- Multiple biometry records belonging to one study were retained in the merged dataset and aggregated for study-level clinic statistics.

These assumptions were made for this exercise and would need to be confirmed with the clinical team before being applied to production data.

## Possible Improvements

If this pipeline were to be used with a much larger dataset, I would consider:

- Adding automated data quality tests.
- Introducing structured logging and better error reporting.
- Processing large datasets in batches.
- Storing processed data in a database instead of relying entirely on CSV files.
- Adding monitoring to detect unexpected changes in incoming data.
- Reviewing clinical validation rules with domain experts.

## Final Note

Working on this challenge helped me understand that data engineering is not just about writing code that runs. The quality of the input data, the assumptions made during cleaning, and the reliability of the final output are equally important.

The main focus throughout this implementation was to make the pipeline more reliable while keeping the processing steps understandable and easy to maintain.

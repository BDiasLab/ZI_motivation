import pandas as pd
import xlrd
import os
from datetime import datetime, timedelta

# Folder with the .xls files
folder = "/Users/laura/Desktop/GRADSCHOOL/DIAS/experiments_cohorts/vgat_cohort/fiber_training_beh"

all_rows = []

for fname in sorted(os.listdir(folder)):
    if not fname.endswith(".xls"):
        continue
    fpath = os.path.join(folder, fname)

    try:
        wb = xlrd.open_workbook(fpath)
    except Exception:
        # Patch for slightly corrupted OLE2 streams
        import olefile
        ole = olefile.OleFileIO(fpath)
        stream = ole.openstream('Workbook')
        data = stream.read()
        ole.close()
        import io
        wb = xlrd.open_workbook(file_contents=data)

    sh = wb.sheet_by_name("Summary")

    # Read header row
    headers = [sh.cell_value(0, c) for c in range(sh.ncols)]

    # Find IRT columns (always the last two) — handle spelling variations
    irt1_col = None
    irt2_col = None
    for i, h in enumerate(headers):
        h_clean = h.replace("\n", " ").lower()
        if "1_det" in h_clean:
            irt1_col = i
        if "2_det" in h_clean:
            irt2_col = i

    if irt1_col is None or irt2_col is None:
        print(f"WARNING: Could not find IRT columns in {fname}, skipping")
        continue

    # Read data rows
    for r in range(1, sh.nrows):
        subject = sh.cell_value(r, 0)
        date_val = sh.cell_value(r, 1)
        time_val = sh.cell_value(r, 2)
        irt1 = sh.cell_value(r, irt1_col)
        irt2 = sh.cell_value(r, irt2_col)

        # Convert Excel serial date to readable date
        if isinstance(date_val, float) and date_val > 0:
            date_tuple = xlrd.xldate_as_tuple(date_val, wb.datemode)
            date_str = f"{date_tuple[0]:04d}-{date_tuple[1]:02d}-{date_tuple[2]:02d}"
        else:
            date_str = str(date_val)

        # Convert Excel time fraction to readable time
        if isinstance(time_val, float):
            total_seconds = int(round(time_val * 86400))
            hours = total_seconds // 3600
            minutes = (total_seconds % 3600) // 60
            seconds = total_seconds % 60
            time_str = f"{hours:02d}:{minutes:02d}:{seconds:02d}"
        else:
            time_str = str(time_val)

        all_rows.append({
            "Subject": subject,
            "Date": date_str,
            "Time": time_str,
            "IRT_light1_det": irt1,
            "IRT_light2_det": irt2,
            "source_file": fname
        })

# Build dataframe
df = pd.DataFrame(all_rows)

# Create training day column: for each subject, rank dates chronologically
df["Date_parsed"] = pd.to_datetime(df["Date"])
df = df.sort_values(["Subject", "Date_parsed", "Time"]).reset_index(drop=True)

# Assign training day: unique dates per subject, numbered sequentially
df["Day"] = df.groupby("Subject")["Date_parsed"].transform(
    lambda x: x.rank(method="dense").astype(int)
)

# Drop helper column and reorder
df = df[["Subject", "Date", "Time", "Day", "IRT_light1_det", "IRT_light2_det", "source_file"]]

# Save
out_path = os.path.join(folder, "training_progress_dataset.csv")
df.to_csv(out_path, index=False)

print(f"Saved {len(df)} rows to {out_path}")
print(f"\nSubjects found: {sorted(df['Subject'].unique())}")
print(f"\nPreview:")
print(df.head(15).to_string(index=False))
print(f"\n\nTraining days per subject:")
print(df.groupby("Subject")["Day"].max().to_string())

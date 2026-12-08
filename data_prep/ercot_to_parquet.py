"""Convert the downloaded ERCOT load zips/xls in data/ERCOT_history/ to parquet.

One parquet per workbook, written to data/ERCOT_history/parquet/<source>/<stem>.parquet.
Sheets of a workbook are stacked, with a `sheet` column. Non-Excel files (the FERC 714 txt) are skipped.
"""
import tempfile
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "data" / "ERCOT_history"
EXCEL = {".xls", ".xlsx"}


def read_workbook(path):
    """All sheets of one workbook stacked into one frame, header in row 0, plus a `sheet` column."""
    sheets = pd.read_excel(path, sheet_name=None, engine="calamine")
    df = pd.concat([d.assign(sheet=name) for name, d in sheets.items()], ignore_index=True)
    df.columns = df.columns.astype(str)
    # mixed-type columns (text notes among numbers) would make pyarrow fail
    return df.astype({c: str for c in df.columns[df.dtypes == object]})


def convert(path, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".zip":
        with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
            z.extractall(tmp)
            files = [f for f in Path(tmp).rglob("*") if f.suffix.lower() in EXCEL]
            for f in files:
                stem = path.stem if len(files) == 1 else f"{path.stem}__{f.stem}"
                read_workbook(f).to_parquet(out_dir / f"{stem}.parquet")
            return len(files)
    read_workbook(path).to_parquet(out_dir / f"{path.stem}.parquet")
    return 1


if __name__ == "__main__":
    for src in ("load_hist", "alp"):
        folder = ROOT / src
        # workbooks already extracted next to their zip would be converted twice
        in_zips = {Path(n).name for z in folder.glob("*.zip") for n in zipfile.ZipFile(z).namelist()}
        for p in sorted(folder.iterdir()):
            if p.suffix.lower() in EXCEL | {".zip"} and p.name not in in_zips:
                n = convert(p, ROOT / "parquet" / src)
                print(f"{src}/{p.name}: {n} workbook(s)" + ("" if n else "  (skipped, no Excel)"))

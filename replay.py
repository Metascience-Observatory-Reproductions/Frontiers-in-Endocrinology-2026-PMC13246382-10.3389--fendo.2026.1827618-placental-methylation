"""Regenerate every numeric cell of Supplementary Tables 1 and 2 with NumPy and compare.

One program: np.random.seed(42), then eight blocks of 100 normal draws in order (draws 0-799),
then the two Relative_Expression columns computed from the unrounded DeltaCt draws.

Reads supplementary_table1.csv and supplementary_table2.csv (transcribed cell text), writes
compare.csv (published, generated, diff for every numeric cell) and exits non-zero if any
cell differs from the generated value rounded the way the table prints it.

Printed precision: every value in the tables is shown in 11 characters (Excel's "General"
display): 9 decimals below 10 (5.897371322, 0.384344612), 8 decimals from 10 to 99
(52.24457873), trailing zeros dropped (0.54656126 is 0.546561260).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
N = 100  # placentas per group; rows 1-100 are IUGR_1..IUGR_100, rows 101-200 AGA_1..AGA_100

# ---- the generating program -------------------------------------------------------------
np.random.seed(42)
gen = {}
gen["DeltaCt_ADIPOQ", "IUGR"] = np.random.normal(5.5, 0.8, N)     # draws   0-99
gen["DeltaCt_ADIPOQ", "AGA"] = np.random.normal(4.5, 0.8, N)      # draws 100-199
gen["DeltaCt_LEP", "IUGR"] = np.random.normal(6.0, 0.8, N)        # draws 200-299
gen["DeltaCt_LEP", "AGA"] = np.random.normal(5.0, 0.8, N)         # draws 300-399
gen["Methylation_ADIPOQ", "IUGR"] = np.random.normal(65, 8, N)    # draws 400-499
gen["Methylation_ADIPOQ", "AGA"] = np.random.normal(45, 8, N)     # draws 500-599
gen["Methylation_LEP", "IUGR"] = np.random.normal(70, 8, N)       # draws 600-699
gen["Methylation_LEP", "AGA"] = np.random.normal(50, 8, N)        # draws 700-799
for gene in ("ADIPOQ", "LEP"):
    # 2^-ddCt with the AGA group's mean dCt (unrounded) as calibrator
    ref = gen[f"DeltaCt_{gene}", "AGA"].mean()
    for group in ("IUGR", "AGA"):
        gen[f"Relative_Expression_{gene}", group] = 2.0 ** -(gen[f"DeltaCt_{gene}", group] - ref)
# -------------------------------------------------------------------------------------------

DRAWS = {
    "DeltaCt_ADIPOQ": "draws 0-199", "DeltaCt_LEP": "draws 200-399",
    "Methylation_ADIPOQ": "draws 400-599", "Methylation_LEP": "draws 600-799",
    "Relative_Expression_ADIPOQ": "derived", "Relative_Expression_LEP": "derived",
}
COLUMNS = ["DeltaCt_ADIPOQ", "DeltaCt_LEP", "Relative_Expression_ADIPOQ",
           "Relative_Expression_LEP", "Methylation_ADIPOQ", "Methylation_LEP"]


def printed(x):
    """The generated value rounded as the table prints it (11 characters)."""
    int_digits = len(str(int(abs(x))))
    return round(x, 11 - int_digits - 1)


def read(name):
    with open(HERE / name, newline="") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


out_rows = []
counts = {}  # (file, column) -> [reproduced, total]
for n in (1, 2):
    fname = f"supplementary_table{n}.csv"
    header, rows = read(fname)
    for i, r in enumerate(rows):
        group = "IUGR" if i < N else "AGA"
        assert r[1] == group and r[0] == f"{group}_{i % N + 1}", r[:2]
        rec = {"file": f"Table{n}.docx", "row": i + 1, "Patient_ID": r[0], "Group": group}
        for col in COLUMNS:
            if col not in header:
                rec.update({f"{col}_published": "", f"{col}_generated": "", f"{col}_diff": ""})
                continue
            text = r[header.index(col)]
            g = float(gen[col, group][i % N])
            d = float(text) - g
            rec[f"{col}_published"] = text
            rec[f"{col}_generated"] = repr(g)
            rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
            c = counts.setdefault((f"Table{n}.docx", col), [0, 0])
            c[1] += 1
            c[0] += float(text) == printed(g)
        out_rows.append(rec)

with open(HERE / "compare.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(out_rows)

ok = tot = 0
for (fname, col), (k, t) in counts.items():
    print(f"{fname:12s} {col:27s} {DRAWS[col]:14s} {k:3d} of {t} cells reproduced")
    ok += k
    tot += t
print(f"{ok} of {tot} numeric cells reproduced (seed 42, NumPy legacy normal, draws 0-799)")
sys.exit(0 if ok == tot else 1)

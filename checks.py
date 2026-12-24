"""Consistency checks that need no generator: the supplementary tables against each other,
against the paper's Tables 1 and 2 and its text, and against Figure 7 (figure_comparison.csv,
written by make_overlays.py)."""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent


def read(name):
    with open(HERE / name, newline="") as f:
        rows = list(csv.reader(f))
    return rows[0], rows[1:]


h1, t1 = read("supplementary_table1.csv")
h2, t2 = read("supplementary_table2.csv")
col = {h: np.array([float(r[i]) for r in t2]) for i, h in enumerate(h2) if i >= 2}
text = {h: [r[i] for r in t2] for i, h in enumerate(h2)}
IUGR, AGA = slice(0, 100), slice(100, 200)


def ms(x):
    return f"{x.mean():.2f} ± {x.std(ddof=1):.2f}"


print("1. Supplementary Table 1 is Supplementary Table 2's first six columns.")
same = sum(a == b[:6] for a, b in zip(t1, t2))
print(f"   {same} of {len(t1)} rows identical cell for cell (header identical: {h1 == h2[:6]}).")

print("2. Rows and groups.")
print(f"   {sum(text['Group'][i] == 'IUGR' for i in range(200))} IUGR rows (IUGR_1-IUGR_100) then "
      f"{sum(text['Group'][i] == 'AGA' for i in range(200))} AGA rows (AGA_1-AGA_100); "
      "the Methods: \"100 IUGR and 100 AGA full-term pregnancies\".")

print("3. Paper's Table 1 (relative expression, mean ± SD) against the file.")
paper1 = {("ADIPOQ", "IUGR"): "0.38 ± 0.12", ("ADIPOQ", "AGA"): "0.86 ± 0.21",
          ("LEP", "IUGR"): "0.31 ± 0.10", ("LEP", "AGA"): "0.74 ± 0.18"}
for (gene, grp), p in paper1.items():
    x = col[f"Relative_Expression_{gene}"][IUGR if grp == "IUGR" else AGA]
    print(f"   {gene:6s} {grp:4s}: Table 1 {p}; file {ms(x)}; file median {np.median(x):.2f}")

print("4. The AGA group is the calibrator of the file's 2^-ddCt values.")
for gene in ("ADIPOQ", "LEP"):
    x = col[f"Relative_Expression_{gene}"][AGA]
    gm = np.exp(np.log(x).mean())
    print(f"   {gene:6s}: geometric mean of AGA Relative_Expression = {gm:.9f}; arithmetic mean = "
          f"{x.mean():.3f}; AGA values below 1: {(x < 1).sum()} of 100")
print("   With the AGA mean dCt as calibrator the AGA geometric mean is 1 and the arithmetic mean")
print("   cannot be below 1; Table 1 prints AGA means of 0.86 (ADIPOQ) and 0.74 (LEP).")

print("5. Relative_Expression from the printed (rounded) DeltaCt values.")
for gene in ("ADIPOQ", "LEP"):
    d = col[f"DeltaCt_{gene}"]
    re_ = 2.0 ** -(d - d[AGA].mean())
    pub = col[f"Relative_Expression_{gene}"]
    exact = sum(float(t) == round(v, 9) for t, v in zip(text[f"Relative_Expression_{gene}"], re_))
    print(f"   {gene:6s}: {exact} of 200 printed cells equal 2^-(dCt - mean AGA dCt) from the printed dCt "
          f"rounded to 9 decimals; largest difference {np.abs(re_ - pub).max():.1e}")
print("   (replay.py uses the unrounded draws and reproduces all 400 cells.)")

print("6. Paper's Table 2 (methylation %, mean and SD) against the file and the recipe.")
paper2 = {("ADIPOQ", "IUGR"): (65.2, 7.8, 65), ("ADIPOQ", "AGA"): (45.1, 7.5, 45),
          ("LEP", "IUGR"): (70.3, 7.6, 70), ("LEP", "AGA"): (50.2, 7.9, 50)}
for (gene, grp), (m, s, rm) in paper2.items():
    x = col[f"Methylation_{gene}"][IUGR if grp == "IUGR" else AGA]
    print(f"   {gene:6s} {grp:4s}: Table 2 {m} ± {s}; file {ms(x)}; recipe normal({rm}, 8)")

print("7. Group comparisons recomputed from the file (Student's t-test, as in the Methods).")
for c in ("DeltaCt_ADIPOQ", "DeltaCt_LEP", "Relative_Expression_ADIPOQ", "Relative_Expression_LEP",
          "Methylation_ADIPOQ", "Methylation_LEP"):
    t, p = stats.ttest_ind(col[c][IUGR], col[c][AGA])
    print(f"   {c:27s} t = {t:6.2f}, p = {p:.1e}")
print("   Tables 1 and 2 print p < 0.001 for each gene.")

print("8. Figure 7A/7B as described in the Results text, against the file.")
desc = {("ADIPOQ", "IUGR"): "range ~50-80, median ~65, IQR ~58-72",
        ("ADIPOQ", "AGA"): "range ~30-65, median 48-50, IQR 40-55",
        ("LEP", "IUGR"): "range ~55-82/83, median ~72, IQR ~65-77/78",
        ("LEP", "AGA"): "range ~35-70, median 52-53, IQR ~45-60"}
for (gene, grp), dsc in desc.items():
    x = col[f"Methylation_{gene}"][IUGR if grp == "IUGR" else AGA]
    q1, q2, q3 = np.percentile(x, [25, 50, 75])
    print(f"   {gene:6s} {grp:4s}: text {dsc}; file range {x.min():.1f}-{x.max():.1f}, "
          f"median {q2:.1f}, IQR {q1:.1f}-{q3:.1f}")

print("9. Methylation against expression (Figure 7C/7D; the text: \"DNA methylation levels were")
print("   inversely correlated with gene expression for both ADIPOQ and LEP\").")
for gene in ("ADIPOQ", "LEP"):
    m, e = col[f"Methylation_{gene}"], col[f"Relative_Expression_{gene}"]
    r_all, p_all = stats.pearsonr(m, e)
    r_i, p_i = stats.pearsonr(m[IUGR], e[IUGR])
    r_a, p_a = stats.pearsonr(m[AGA], e[AGA])
    print(f"   {gene:6s}: all 200 r = {r_all:+.3f} (p = {p_all:.1e}); within IUGR r = {r_i:+.3f} "
          f"(p = {p_i:.2f}); within AGA r = {r_a:+.3f} (p = {p_a:.2f})")
print("   In the recipe each placenta's methylation and dCt are separate draws (draws 400-799 and")
print("   0-399); within each group the correlation is positive and not significant.")

print("10. Figure 7 against Supplementary Table 2 (figure_comparison.csv, from make_overlays.py).")
with open(HERE / "figure_comparison.csv", newline="") as f:
    fc = list(csv.DictReader(f))
for pan in ("7C", "7D"):
    on = sum(int(r["figure"]) for r in fc if r["panel"] == pan and r["item"] == "file points on a plotted marker")
    un = sum(int(r["figure"]) for r in fc if r["panel"] == pan and r["item"] == "file points under the regression line")
    no = sum(int(r["figure"]) for r in fc if r["panel"] == pan and r["item"] == "file points with no marker")
    orph = sum(int(r["figure"]) for r in fc if r["panel"] == pan and r["item"] == "plotted markers with no file point")
    line = [r for r in fc if r["panel"] == pan and r["item"].startswith("regression line")]
    print(f"   {pan}: of 200 file points {on} lie on a plotted marker (3 px), {un} under the drawn regression "
          f"line, {no} have no marker; {orph} plotted markers have no file point; least-squares line from "
          f"the file vs drawn line: " + ", ".join(f"{r['item'][19:]} {r['file']} vs {r['figure']}" for r in line))
for pan in ("7A", "7B"):
    rows = [r for r in fc if r["panel"] == pan]
    diffs = [abs(float(d)) for r in rows for d in r["diff"].split()]
    print(f"   {pan}: {sum(r['agrees'] == 'yes' for r in rows)} of {len(rows)} box-plot elements (quartiles, "
          f"whisker ends, outliers) agree within ±0.3 percentage points; largest difference {max(diffs):.2f} points")

print("11. Printed precision.")
lens = {len(v) for c in h2[2:] for v in text[c]}
print(f"   every numeric cell has at most {max(lens)} characters (lengths {sorted(lens)}): 9 decimals "
      "below 10, 8 decimals from 10 to 99, trailing zeros dropped.")

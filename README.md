# Reproducing data in "Adiponectin and leptin levels in mothers, fetuses, and neonates with intrauterine growth restriction compared to those with appropriate gestational age" with a random number generator

**Summary**

- All 2,000 numeric cells of the two supplementary Word tables (Supplementary Table 1: 800 cells; Supplementary Table 2: 1,200 cells; 200 placentas, IUGR_1-IUGR_100 and AGA_1-AGA_100; 1,200 distinct values, because Supplementary Table 1 repeats the first four numeric columns of Supplementary Table 2) are reproduced by NumPy with `np.random.seed(42)`.
- The DeltaCt and methylation columns are eight consecutive blocks of 100 `np.random.normal` draws (draws 0-799) with round parameters, for example `normal(5.5, 0.8)` for IUGR DeltaCt_ADIPOQ and `normal(65, 8)` for IUGR Methylation_ADIPOQ. The Relative_Expression columns are `2^-(ΔCt − mean AGA ΔCt)` computed from the unrounded draws.
- The paper presents these as placental qRT-PCR and pyrosequencing measurements of 100 IUGR and 100 AGA pregnancies. It does not say any values were simulated or generated.
- Figure 7 plots the file's methylation and relative-expression values: all 400 file points of panels C and D sit on a plotted marker or under the drawn regression line, and the box plots of panels A and B agree with the file within 0.16 percentage points of methylation (the two IUGR outliers in 7B share one plotted marker). The paper's Tables 1 and 2 print summary statistics that differ from the file (for example ADIPOQ relative expression 0.38 ± 0.12 in IUGR, against 0.61 ± 0.34 in the file).

## Paper

Nuzhat Parveen, Naveed Iqbal, Abdelrahim Awadelkarim Abdelrahman Mohamed, Syed Monowar Alam Shahid, Rania Abdeen Hussain Abdalla, Gamal Eldin Mohamed Osman Elhussein, Mohammad Asim Azhar, Mohd. Saleem, Mohd Shahid Khan. "Adiponectin and leptin levels in mothers, fetuses, and neonates with intrauterine growth restriction compared to those with appropriate gestational age". *Frontiers in Endocrinology* 17, 1827618 (2026), published 26 May 2026. DOI: [10.3389/fendo.2026.1827618](https://doi.org/10.3389/fendo.2026.1827618). Europe PMC: [PMC13246382](https://europepmc.org/article/PMC/PMC13246382).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** The article's Supplementary Material has two Word files, `Table1.docx` and `Table2.docx`, at [frontiersin.org/articles/10.3389/fendo.2026.1827618/full#supplementary-material](https://www.frontiersin.org/articles/10.3389/fendo.2026.1827618/full#supplementary-material); the same files are in the PMC Open Access bucket: [Table1.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13246382.1/Table1.docx) and [Table2.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13246382.1/Table2.docx). Each holds one table of 200 data rows (Patient_ID IUGR_1 to IUGR_100, then AGA_1 to AGA_100). The numeric columns are DeltaCt_ADIPOQ, DeltaCt_LEP, Relative_Expression_ADIPOQ and Relative_Expression_LEP (both files) and Methylation_ADIPOQ and Methylation_LEP (`Table2.docx` only). `supplementary_table1.csv` and `supplementary_table2.csv` in this repository are cell-for-cell transcriptions of these tables (`transcribe_supplement.py`), so you can check them against the originals.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Frontiers-in-Endocrinology-2026-PMC13246382-10.3389--fendo.2026.1827618-placental-methylation.git
   cd Frontiers-in-Endocrinology-2026-PMC13246382-10.3389--fendo.2026.1827618-placental-methylation
   ```
3. **Install.** Python 3, then
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState` (`np.random.seed`), whose stream has not changed between NumPy versions. `replay.py` needs only NumPy; the other packages are for `checks.py` and `make_overlays.py`.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table1.docx  DeltaCt_ADIPOQ              draws 0-199    200 of 200 cells reproduced
   Table1.docx  DeltaCt_LEP                 draws 200-399  200 of 200 cells reproduced
   Table1.docx  Relative_Expression_ADIPOQ  derived        200 of 200 cells reproduced
   Table1.docx  Relative_Expression_LEP     derived        200 of 200 cells reproduced
   Table2.docx  DeltaCt_ADIPOQ              draws 0-199    200 of 200 cells reproduced
   Table2.docx  DeltaCt_LEP                 draws 200-399  200 of 200 cells reproduced
   Table2.docx  Relative_Expression_ADIPOQ  derived        200 of 200 cells reproduced
   Table2.docx  Relative_Expression_LEP     derived        200 of 200 cells reproduced
   Table2.docx  Methylation_ADIPOQ          draws 400-599  200 of 200 cells reproduced
   Table2.docx  Methylation_LEP             draws 600-799  200 of 200 cells reproduced
   2000 of 2000 numeric cells reproduced (seed 42, NumPy legacy normal, draws 0-799)
   ```
   Success is the last line `2000 of 2000 numeric cells reproduced ...` and exit status 0. It writes `compare.csv` with the published value, the generated value and their difference for every cell.
5. **Check it by hand, without this repository's code.** Paste into a plain Python session:
   ```python
   import numpy as np
   np.random.seed(42)
   z = np.random.normal(0, 1, 800)
   print([float(round(5.5 + 0.8 * v, 9)) for v in z[0:3]])     # DeltaCt_ADIPOQ, IUGR_1-IUGR_3
   print([float(round(4.5 + 0.8 * v, 9)) for v in z[100:102]]) # DeltaCt_ADIPOQ, AGA_1-AGA_2
   print([float(round(65 + 8 * v, 8)) for v in z[400:402]])    # Methylation_ADIPOQ, IUGR_1-IUGR_2
   ```
   It prints:
   ```
   [5.897371322, 5.389388559, 6.01815083]
   [3.367703406, 4.163483742]
   [52.24457873, 60.20499982]
   ```
   These are, in the Word files: DeltaCt_ADIPOQ of IUGR_1 `5.897371322`, IUGR_2 `5.389388559`, IUGR_3 `6.01815083`; DeltaCt_ADIPOQ of AGA_1 `3.367703406` and AGA_2 `4.163483742`; Methylation_ADIPOQ of IUGR_1 `52.24457873` and IUGR_2 `60.20499982` (`Table2.docx`).

## Dataset

The two supplementary tables are titled (in a text box above each table):

- "Supplementary Table 1: qRT-PCR–Based Expression Profile of ADIPOQ and LEP Genes in IUGR Placental Samples (ΔCt and Relative Expression Values)"
- "Supplementary Table 2: Integrated qRT-PCR Expression (ΔCt and Relative Expression) and DNA Methylation Profiles of ADIPOQ and LEP Genes in IUGR Placental Samples"

What the article says about these values:

- Materials and methods: "This case–control study included 100 IUGR and 100 AGA full-term pregnancies." and "Placental tissue samples were analyzed for gene expression of ADIPOQ, LEP, and WFS1, along with DNA methylation profiling using established molecular techniques."
- Molecular analysis: "Quantitative real-time polymerase chain reaction (qRT-PCR) was performed using specific primers targeting ADIPOQ (adiponectin) and LEP (leptin), along with the reference genes GAPDH and β-actin for normalization. The expression levels were determined using the 2 -ΔΔCt method."
- Epigenetic analysis: "Bisulfite-converted DNA was amplified, and promoter methylation levels for ADIPOQ and LEP were quantified using pyrosequencing." and "Pyrosequencing reactions were performed on the PyroMark Q24 system (Qiagen)."
- Table 1 footnote: "Placental tissue collected at delivery was used for all gene expression analysis." Table 2 footnote: "Placental tissue collected at delivery was used for DNA methylation analyses."
- Statistical analysis: "Data were analyzed using SPSS version 22 and GraphPad Prism (Version 7.0)."
- Data availability statement: "The original contributions presented in the study are included in the article/Supplementary Material."

The only sentence with "random" concerns glucose sampling ("reflects random (non-fasting) glucose values"). The article does not mention simulation, synthetic data, a seed or Python.

## Finding

The complete program that produces every numeric cell of both tables:

```python
import numpy as np

N = 100                                   # placentas per group: IUGR_1-IUGR_100, then AGA_1-AGA_100

np.random.seed(42)                        # one seed, then eight blocks of 100 normal draws in order

# Supplementary Tables 1 and 2, qRT-PCR delta-Ct
dct_adipoq_iugr = np.random.normal(5.5, 0.8, N)   # DeltaCt_ADIPOQ, IUGR rows  (draws   0-99)
dct_adipoq_aga  = np.random.normal(4.5, 0.8, N)   # DeltaCt_ADIPOQ, AGA rows   (draws 100-199)
dct_lep_iugr    = np.random.normal(6.0, 0.8, N)   # DeltaCt_LEP, IUGR rows     (draws 200-299)
dct_lep_aga     = np.random.normal(5.0, 0.8, N)   # DeltaCt_LEP, AGA rows      (draws 300-399)

# Supplementary Table 2, promoter methylation (%)
meth_adipoq_iugr = np.random.normal(65, 8, N)     # Methylation_ADIPOQ, IUGR rows (draws 400-499)
meth_adipoq_aga  = np.random.normal(45, 8, N)     # Methylation_ADIPOQ, AGA rows  (draws 500-599)
meth_lep_iugr    = np.random.normal(70, 8, N)     # Methylation_LEP, IUGR rows    (draws 600-699)
meth_lep_aga     = np.random.normal(50, 8, N)     # Methylation_LEP, AGA rows     (draws 700-799)

# Relative expression = 2^-(dCt - mean dCt of the AGA rows), from the unrounded draws
ref_adipoq = dct_adipoq_aga.mean()
ref_lep = dct_lep_aga.mean()
re_adipoq_iugr = 2.0 ** -(dct_adipoq_iugr - ref_adipoq)   # Relative_Expression_ADIPOQ, IUGR rows
re_adipoq_aga  = 2.0 ** -(dct_adipoq_aga - ref_adipoq)    # Relative_Expression_ADIPOQ, AGA rows
re_lep_iugr    = 2.0 ** -(dct_lep_iugr - ref_lep)         # Relative_Expression_LEP, IUGR rows
re_lep_aga     = 2.0 ** -(dct_lep_aga - ref_lep)          # Relative_Expression_LEP, AGA rows

# Write the table: 200 rows, 11 characters per value as in the Word files (which drop trailing zeros)
def shown(x):
    return f"{x:.9f}" if x < 10 else f"{x:.8f}"

print("Patient_ID,Group,DeltaCt_ADIPOQ,DeltaCt_LEP,Relative_Expression_ADIPOQ,"
      "Relative_Expression_LEP,Methylation_ADIPOQ,Methylation_LEP")
for group, cols in (("IUGR", (dct_adipoq_iugr, dct_lep_iugr, re_adipoq_iugr, re_lep_iugr,
                               meth_adipoq_iugr, meth_lep_iugr)),
                    ("AGA", (dct_adipoq_aga, dct_lep_aga, re_adipoq_aga, re_lep_aga,
                              meth_adipoq_aga, meth_lep_aga))):
    for i in range(N):
        values = [shown(c[i]) for c in cols]
        print(f"{group}_{i + 1},{group}," + ",".join(values))
```

- **DeltaCt columns (800 cells; Supplementary Table 1 repeats the same 400 values).** Normal, SD 0.8, with means 5.5 (IUGR) and 4.5 (AGA) for ADIPOQ and 6.0 and 5.0 for LEP. Draws 0-399.
- **Methylation columns (400 cells).** Normal, SD 8, with means 65 (IUGR) and 45 (AGA) for ADIPOQ and 70 and 50 for LEP. Draws 400-799, directly after the DeltaCt blocks.
- **Relative_Expression columns (800 cells, derived).** `2^-(ΔCt − c)` where c is the mean of the 100 unrounded AGA ΔCt draws of the same gene. Computed from the rounded printed ΔCt values instead, only 166 (ADIPOQ) and 172 (LEP) of 200 cells match to the last digit (check 5).
- **One program.** The eight blocks follow each other in the stream with no gap, in the column order of the table and IUGR before AGA, so one seed and eight `normal` calls produce them all.
- The paper does not say that any of these values were simulated.

Run it and check it as described under "How to reproduce".

## Published vs generated values

Supplementary Table 2 (`Table2.docx`), first and last rows of each group; generated values rounded as printed. All 2,000 pairs, including Supplementary Table 1, are in `compare.csv`.

<table>
<tr><th rowspan="2">Patient_ID</th><th colspan="2">DeltaCt_ADIPOQ</th><th colspan="2">DeltaCt_LEP</th><th colspan="2">Relative_Expression_ADIPOQ</th><th colspan="2">Relative_Expression_LEP</th><th colspan="2">Methylation_ADIPOQ</th><th colspan="2">Methylation_LEP</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>IUGR_1</td><td>5.897371322</td><td>5.897371322</td><td>6.286229888</td><td>6.286229888</td><td>0.384344612</td><td>0.384344612</td><td>0.435046708</td><td>0.435046708</td><td>52.24457873</td><td>52.24457873</td><td>76.05590893</td><td>76.05590893</td></tr>
<tr><td>IUGR_2</td><td>5.389388559</td><td>5.389388559</td><td>6.448627621</td><td>6.448627621</td><td>0.54656126</td><td>0.54656126</td><td>0.38873111</td><td>0.38873111</td><td>60.20499982</td><td>60.20499982</td><td>62.62267741</td><td>62.62267741</td></tr>
<tr><td>IUGR_3</td><td>6.01815083</td><td>6.01815083</td><td>6.866440995</td><td>6.866440995</td><td>0.353478124</td><td>0.353478124</td><td>0.290987907</td><td>0.290987907</td><td>65.0419496</td><td>65.0419496</td><td>76.95684736</td><td>76.95684736</td></tr>
<tr><td colspan="13">IUGR_4 to IUGR_99: see compare.csv</td></tr>
<tr><td>IUGR_100</td><td>5.312330293</td><td>5.312330293</td><td>6.503703074</td><td>6.503703074</td><td>0.576548299</td><td>0.576548299</td><td>0.374170837</td><td>0.374170837</td><td>53.93760215</td><td>53.93760215</td><td>68.52078291</td><td>68.52078291</td></tr>
<tr><td>AGA_1</td><td>3.367703406</td><td>3.367703406</td><td>4.336803991</td><td>4.336803991</td><td>2.219354706</td><td>2.219354706</td><td>1.680240917</td><td>1.680240917</td><td>52.40942038</td><td>52.40942038</td><td>45.81821584</td><td>45.81821584</td></tr>
<tr><td>AGA_2</td><td>4.163483742</td><td>4.163483742</td><td>4.551855168</td><td>4.551855168</td><td>1.278418267</td><td>1.278418267</td><td>1.44755376</td><td>1.44755376</td><td>60.27533312</td><td>60.27533312</td><td>58.39207381</td><td>58.39207381</td></tr>
<tr><td colspan="13">AGA_3 to AGA_99: see compare.csv</td></tr>
<tr><td>AGA_100</td><td>3.585623762</td><td>3.585623762</td><td>5.99025305</td><td>5.99025305</td><td>1.908209945</td><td>1.908209945</td><td>0.534113793</td><td>0.534113793</td><td>48.01840394</td><td>48.01840394</td><td>50.23804912</td><td>50.23804912</td></tr>
</table>

## Figure 7 compared with Supplementary Table 2

Figure 7 is a raster image. Its four panels plot Supplementary Table 2's methylation and relative-expression columns: the x-axis labels of panels C and D are the file's column names (`Methylation_ADIPOQ`, `Methylation_LEP`). `make_overlays.py` calibrates each axis on two of the panel's own labelled ticks and compares the file with the image (`figure_comparison.csv`).

| panel | what is plotted | file values | agreement |
|---|---|---|---|
| 7A | box plot, Methylation_ADIPOQ by group | 200 | 12 of 12 box elements (quartiles, whisker ends, outliers) within ±0.3 percentage points; largest difference 0.14 points |
| 7B | box plot, Methylation_LEP by group | 200 | 12 of 12 within ±0.3 percentage points (the two IUGR outliers share one marker); largest difference 0.16 points |
| 7C | Relative_Expression_ADIPOQ vs Methylation_ADIPOQ | 200 | 197 on a plotted marker (±3 px ≈ ±0.17 percentage points and ±0.012), 3 under the drawn regression line, 0 without a marker; 0 plotted markers without a file point |
| 7D | Relative_Expression_LEP vs Methylation_LEP | 200 | 196 on a plotted marker (±3 px ≈ ±0.15 percentage points and ±0.014), 4 under the drawn regression line, 0 without a marker; 0 plotted markers without a file point |

- **7A, 7B.** The plotted quartiles, medians, whisker ends and outlier markers are those of the file's methylation columns (1.5 × IQR whiskers). In 7B the two IUGR outliers 48.42 and 48.79 are drawn as one overlapping marker.
- **7C, 7D.** Every file point has a marker and every marker has a file point. The drawn regression line equals the least-squares line of all 200 file points: 1.195 vs 1.195 at 30 % and 0.402 vs 0.403 at 90 % (7C); 1.126 vs 1.124 at 40 % and 0.479 vs 0.478 at 90 % (7D).

## Figure overlays

Red marks are drawn from the file in the figure's own coordinates: rings at each (methylation, relative expression) pair in C and D, dashed lines at the recomputed quartiles, medians and whisker ends and crosses at the outliers in A and B, and a dashed least-squares line in C and D. Every value drawn is a cell that `replay.py` reproduces.

![Fig. 7: published, and with the Supplementary Table 2 values drawn on top](overlays/figure_7_overlay.png)

Fig. 7 of Parveen et al. 2026 (CC BY 4.0), with the Supplementary Table 2 values drawn on top.

## Supporting observations (`python checks.py`)

1. **The two Word files agree.** All 200 rows of Supplementary Table 1 equal the first six columns of Supplementary Table 2, cell for cell.
2. **Group sizes.** 100 IUGR rows then 100 AGA rows, as in the Methods ("100 IUGR and 100 AGA full-term pregnancies").
3. **The paper's Table 1 does not follow from the file.** Relative expression, Table 1 vs file (mean ± SD): ADIPOQ IUGR 0.38 ± 0.12 vs 0.61 ± 0.34; ADIPOQ AGA 0.86 ± 0.21 vs 1.14 ± 0.57; LEP IUGR 0.31 ± 0.10 vs 0.61 ± 0.42; LEP AGA 0.74 ± 0.18 vs 1.12 ± 0.55.
4. **The AGA group is the file's calibrator.** The geometric mean of each gene's AGA Relative_Expression is 1.000000000, so their arithmetic mean cannot be below 1 (1.138 and 1.122 in the file). Table 1 prints AGA means of 0.86 and 0.74.
5. **Derived from unrounded draws.** Recomputing Relative_Expression from the printed (rounded) ΔCt values matches 166 and 172 of 200 cells; the unrounded draws in `replay.py` match all 400.
6. **The paper's Table 2 is close to, but not equal to, the file.** Methylation, Table 2 vs file vs recipe: ADIPOQ IUGR 65.2 ± 7.8 vs 64.55 ± 8.51 vs normal(65, 8); ADIPOQ AGA 45.1 ± 7.5 vs 44.08 ± 7.39 vs normal(45, 8); LEP IUGR 70.3 ± 7.6 vs 70.19 ± 8.54 vs normal(70, 8); LEP AGA 50.2 ± 7.9 vs 49.95 ± 7.80 vs normal(50, 8).
7. **Group comparisons.** Student's t-tests on the file give p from 3.4e-12 to 4.8e-44 for all six columns, consistent with the printed "<0.001".
8. **The Results text describes Figure 7A/7B with other numbers than the file's.** For example ADIPOQ AGA: text "median of 48–50% and an IQR of 40%-55%", file median 44.1 and IQR 39.8-49.1; LEP IUGR: text "median around 72%", file 69.7. The figure itself matches the file (table above).
9. **Correlation.** Over all 200 placentas methylation and relative expression correlate negatively (r = −0.320 for ADIPOQ, −0.307 for LEP). Within each group the correlation is positive and not significant (r = +0.138 and +0.139 for ADIPOQ, +0.129 and +0.083 for LEP; p 0.17-0.41). In the recipe the two quantities are separate draws. The Results say "DNA methylation levels were inversely correlated with gene expression for both ADIPOQ and LEP".
10. **Figure 7.** The numbers in the comparison table above.
11. **Printed precision.** Every numeric cell has at most 11 characters: 9 decimals below 10, 8 decimals from 10 to 99, trailing zeros dropped. `replay.py` compares at exactly that precision.

## Earlier versions

A Europe PMC search for the first author with adiponectin, leptin or IUGR found no preprint, thesis or earlier version of this study; the same group's other articles are on preeclampsia.

## Not explained

- **The paper's Tables 1 and 2** (means and SDs of relative expression and methylation) are not reproduced by the file's values, the generator's draws, or the recipe's parameters (checks 3, 4 and 6). Where they come from is not known.
- **The Results text's description of Figure 7A/7B** (ranges, medians, IQRs) differs from both the file and the plotted boxes (check 8).
- **Other measurements.** Maternal, cord and neonatal adiponectin and leptin, BMI, glucose and triglycerides (Figures 1-6) have no data file in the article, so they could not be checked.
- **WFS1.** The Methods mention gene expression of WFS1; the supplementary tables and Results give no WFS1 values.

## Open checks

- Whether the authors' own qRT-PCR Ct values and pyrosequencing output agree with these columns.
- The Patient_ID and Group columns are labels, not draws; no generator was tested on them.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-spreadsheet screen, 2026-12-21).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | Table1.docx [table 1], column 'DeltaCt_AD | `np.random.seed(42)`, then `np.random.normal(5.5, 0.8, 100)` | — | 0–99 | 100 of 100 |
| F1B2 | Table1.docx [table 1], column 'DeltaCt_AD | `np.random.seed(42)`, then `np.random.normal(4.5, 0.8, 200)` | — | 100–199 | 100 of 100 |
| F1B3 | Table1.docx [table 1], column 'DeltaCt_LE | `np.random.seed(42)`, then `np.random.normal(6, 0.8, 300)` | — | 200–299 | 100 of 100 |
| F1B4 | Table1.docx [table 1], column 'DeltaCt_LE | `np.random.seed(42)`, then `np.random.normal(5, 0.8, 400)` | — | 300–399 | 100 of 100 |
| F2B1 | Table2.docx [table 1], column 'DeltaCt_AD | `np.random.seed(42)`, then `np.random.normal(5.5, 0.8, 100)` | — | 0–99 | 100 of 100 |
| F2B2 | Table2.docx [table 1], column 'DeltaCt_AD | `np.random.seed(42)`, then `np.random.normal(4.5, 0.8, 200)` | — | 100–199 | 100 of 100 |
| F2B3 | Table2.docx [table 1], column 'DeltaCt_LE | `np.random.seed(42)`, then `np.random.normal(6, 0.8, 300)` | — | 200–299 | 100 of 100 |
| F2B4 | Table2.docx [table 1], column 'DeltaCt_LE | `np.random.seed(42)`, then `np.random.normal(5, 0.8, 400)` | — | 300–399 | 100 of 100 |
| F2B5 | Table2.docx [table 1], column 'Methylatio | `np.random.seed(42)`, then `np.random.normal(65, 8, 500)` | — | 400–499 | 100 of 100 |
| F2B6 | Table2.docx [table 1], column 'Methylatio | `np.random.seed(42)`, then `np.random.normal(45, 8, 600)` | — | 500–599 | 100 of 100 |
| F2B7 | Table2.docx [table 1], column 'Methylatio | `np.random.seed(42)`, then `np.random.normal(70, 8, 700)` | — | 600–699 | 100 of 100 |
| F2B8 | Table2.docx [table 1], column 'Methylatio | `np.random.seed(42)`, then `np.random.normal(50, 8, 800)` | — | 700–799 | 100 of 100 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `supplementary_table1.csv`, `supplementary_table2.csv` | the two supplementary Word tables, transcribed cell for cell |
| `transcribe_supplement.py` | writes the two CSVs from the Word files (needs them in `sources/`) |
| `replay.py` | regenerates every numeric cell with NumPy, compares, writes `compare.csv` |
| `compare.csv` | published, generated and diff for all 2,000 cells |
| `checks.py` | supporting observations 1-11 |
| `make_overlays.py` | reads Figure 7 from the article PDF, writes `figure_comparison.csv` and the overlay |
| `fetch_sources.py` | downloads the published PDF that the figure scripts read into `sources/` (public PMC Open Access copy, SHA-256 checked); the scripts call it themselves |
| `figure_comparison.csv` | Figure 7 against the file, element by element |
| `overlays/figure_7_overlay.png` | Figure 7 as published and with the file's values drawn on top |
| `requirements.txt` | Python packages |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py   # first downloads what it reads into sources/ (fetch_sources.py)
cd rngdetect_replay_kit && python replay.py
```

**Funding stated** (Funding). "The author(s) declared that financial support was received for this work and/or its publication. This research was funded by The Scientific Research Deanship at The University of Ha`il, Saudi Arabia through project number (RG 23-198)."

"""Draw the Supplementary Table 2 values on the published Figure 7 and count the agreement.

Figure 7 is a raster image (2765 x 1923 px, embedded in the article PDF on page 8). Panels:
  A  box plot of Methylation_ADIPOQ by group      B  box plot of Methylation_LEP by group
  C  Relative_Expression_ADIPOQ vs Methylation_ADIPOQ, scatter by group, regression line
  D  Relative_Expression_LEP vs Methylation_LEP, the same

Reads sources/10.3389--fendo.2026.1827618.pdf, supplementary_table2.csv and compare.csv.
Writes figure_comparison.csv and overlays/figure_7_overlay.png.

Axis calibration uses only the figure's own labelled ticks (their grid lines), measured in
the image's pixels and written below as constants; nothing is fitted to the table's values.
Run with --ticks to draw a mark at every labelled tick (calibration check; not in the
committed image).
"""

import csv
import sys
from pathlib import Path

import fitz  # PyMuPDF
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import fetch_sources

fetch_sources.fetch()   # downloads what this script reads into sources/, if it is not there

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.3389--fendo.2026.1827618.pdf"
PAGE, XREF = 7, 314  # 0-based page 8; the Figure 7 image object

# ---- calibration: (value, pixel) of two labelled ticks per axis, full-resolution image ----
# Each pixel is the centre of the tick's grid line (light grey dashed line across the panel).
A_Y = ((90, 207.0), (30, 871.0))       # panel A y axis: ticks "90" and "30" (Methylation %)
B_Y = ((90, 218.0), (40, 840.4))       # panel B y axis: ticks "90" and "40"
C_X = ((30, 239.9), (90, 1314.0))      # panel C x axis: ticks "30" and "90" (Methylation_ADIPOQ)
C_Y = ((3.0, 1078.4), (0.5, 1725.6))   # panel C y axis: ticks "3.0" and "0.5" (Relative Expression)
D_X = ((40, 1677.4), (90, 2685.0))     # panel D x axis: ticks "40" and "90" (Methylation_LEP)
D_Y = ((3.5, 1083.9), (0.0, 1820.7))   # panel D y axis: ticks "3.5" and "0.0"
TICKS = {"A": (None, [30, 40, 50, 60, 70, 80, 90]), "B": (None, [40, 50, 60, 70, 80, 90]),
         "C": ([30, 40, 50, 60, 70, 80, 90], [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]),
         "D": ([40, 50, 60, 70, 80, 90], [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5])}
# Box centres (x pixel of each group's whisker line) in panels A and B, read off the image.
BOX_X = {("A", "IUGR"): 414, ("A", "AGA"): 1048, ("B", "IUGR"): 1803, ("B", "AGA"): 2438}
BOX_HALF = 235          # box half-width in pixels; caps are about half as wide
SCATTER_TOL_PX = 3      # a file point agrees if a marker pixel of its group's colour is this close
BOX_TOL = 0.3           # methylation %, about 3 px in panels A and B


def to_px(v, cal):
    (v0, p0), (v1, p1) = cal
    return p0 + (np.asarray(v, float) - v0) * (p1 - p0) / (v1 - v0)


def to_val(p, cal):
    (v0, p0), (v1, p1) = cal
    return v0 + (np.asarray(p, float) - p0) * (v1 - v0) / (p1 - p0)


def load_image():
    doc = fitz.open(PDF)
    pix = fitz.Pixmap(doc, XREF)
    img = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[..., :3]
    assert img.shape[:2] == (1923, 2765), img.shape
    return img


def read_table():
    with open(HERE / "supplementary_table2.csv", newline="") as f:
        rows = list(csv.reader(f))
    head, rows = rows[0], rows[1:]
    return {h: np.array([float(r[i]) for r in rows]) for i, h in enumerate(head) if i >= 2}


def reproduced_rows():
    """Rows of Table2.docx whose methylation and expression cells replay.py reproduces."""
    out = set()
    with open(HERE / "compare.csv", newline="") as f:
        for r in csv.DictReader(f):
            if r["file"] != "Table2.docx":
                continue
            ok = all(float(r[f"{c}_published"]) == round(float(r[f"{c}_generated"]),
                                                            10 - len(str(int(float(r[f"{c}_generated"])))))
                     for c in ("Methylation_ADIPOQ", "Methylation_LEP",
                               "Relative_Expression_ADIPOQ", "Relative_Expression_LEP"))
            if ok:
                out.add(int(r["row"]) - 1)
    return out


def box_stats(x):
    q1, med, q3 = np.percentile(x, [25, 50, 75])
    iqr = q3 - q1
    lo = x[x >= q1 - 1.5 * iqr].min()
    hi = x[x <= q3 + 1.5 * iqr].max()
    out = np.sort(x[(x < lo) | (x > hi)])
    return {"Q1": q1, "median": med, "Q3": q3, "lower whisker": lo, "upper whisker": hi}, out


def read_box(img, cx):
    """Pixel rows of a box's lines: caps and box edges are grey lines (low saturation);
    the median is the darkest row inside the box."""
    g = img.mean(2)
    sat = img.max(2).astype(int) - img.min(2)
    grey = (sat < 30) & (g < 215)
    narrow = grey[150:950, cx - 110:cx + 110].mean(1)
    wide = grey[150:950, cx - BOX_HALF:cx + BOX_HALF].mean(1)
    lines = []
    i = 0
    while i < len(narrow):
        if narrow[i] > 0.8:
            j = i
            while j < len(narrow) and narrow[j] > 0.8:
                j += 1
            seg = narrow[i:j]
            c = i + (np.arange(len(seg)) * seg).sum() / seg.sum()
            kind = "box" if wide[int(round(c)) - 1:int(round(c)) + 2].max() > 0.8 else "cap"
            lines.append((c + 150, kind))
            i = j
        else:
            i += 1
    caps = [p for p, k in lines if k == "cap"]
    edges = [p for p, k in lines if k == "box"]
    assert len(caps) == 2 and len(edges) == 2, lines
    top, bottom = edges
    rows = np.arange(int(top) + 6, int(bottom) - 5)
    bright = g[rows][:, cx - 200:cx - 20].mean(1)
    k = int(np.argmin(bright))
    w = bright[max(k - 3, 0):k + 4].max() - bright[max(k - 3, 0):k + 4]
    med = (rows[max(k - 3, 0):k + 4] * w).sum() / w.sum()
    return {"upper whisker": caps[0], "Q3": top, "median": med, "Q1": bottom, "lower whisker": caps[1]}


def colour_masks(img):
    r, g, b = (img[..., i].astype(int) for i in range(3))
    green = (g > r + 45) & (g > 100) & (g > b - 25)      # IUGR circles, also where tinted by the CI band
    orange = (r > g + 40) & (r > 140)                    # AGA crosses
    line = (b > 165) & (r < 70) & (g < 80)               # the blue regression line
    return {"IUGR": green, "AGA": orange}, line


def dist_to(mask, px, py, r=12):
    out = []
    ys, xs = np.mgrid[-r:r + 1, -r:r + 1]
    for x, y in zip(px, py):
        xi, yi = int(round(x)), int(round(y))
        win = mask[yi - r:yi + r + 1, xi - r:xi + r + 1]
        d = np.hypot(xs[win] + xi - x, ys[win] + yi - y)
        out.append(d.min() if d.size else np.inf)
    return np.array(out)


def blobs(mask):
    """Connected components (4-neighbour) of a boolean mask: list of (cx, cy, size)."""
    lab = np.zeros(mask.shape, int)
    out = []
    for y0, x0 in zip(*np.nonzero(mask)):
        if lab[y0, x0]:
            continue
        stack = [(y0, x0)]
        lab[y0, x0] = len(out) + 1
        pts = []
        while stack:
            y, x = stack.pop()
            pts.append((y, x))
            for yy, xx in ((y + 1, x), (y - 1, x), (y, x + 1), (y, x - 1)):
                if 0 <= yy < mask.shape[0] and 0 <= xx < mask.shape[1] and mask[yy, xx] and not lab[yy, xx]:
                    lab[yy, xx] = len(out) + 1
                    stack.append((yy, xx))
        p = np.array(pts)
        out.append((p[:, 1].mean(), p[:, 0].mean(), len(p)))
    return out


def main(draw_ticks=False):
    img = load_image()
    t = read_table()
    repro = reproduced_rows()
    groups = {"IUGR": np.arange(0, 100), "AGA": np.arange(100, 200)}
    masks, line = colour_masks(img)
    comp = []          # rows of figure_comparison.csv
    marks = []         # (kind, x, y, extra) overlay markers, in image pixels
    labels = []        # (x, y, text)

    # ---- panels A and B: box plots of methylation ----
    box_max = 0.0
    for pan, gene, cal in (("A", "ADIPOQ", A_Y), ("B", "LEP", B_Y)):
        for grp, idx in groups.items():
            x = t[f"Methylation_{gene}"][idx]
            st, outl = box_stats(x)
            cx = BOX_X[pan, grp]
            seen = read_box(img, cx)
            for k, v in st.items():
                fig_v = float(to_val(seen[k], cal))
                d = v - fig_v
                box_max = max(box_max, abs(d))
                comp.append({"panel": f"7{pan}", "group": grp, "item": k, "file": f"{v:.2f}",
                             "figure": f"{fig_v:.2f}", "diff": f"{d:+.2f}", "tolerance": f"±{BOX_TOL}",
                             "agrees": "yes" if abs(d) <= BOX_TOL else "no"})
                red = all(i in repro for i in idx)
                half = BOX_HALF if k in ("Q1", "median", "Q3") else BOX_HALF // 2
                marks.append(("hline", cx, float(to_px(v, cal)), (half, red)))
            # outliers: grey diamonds at the box centre beyond the caps
            g = img.mean(2)
            col = g[150:950, cx - 6:cx + 7].mean(1)
            dark_rows = np.nonzero(col < 170)[0] + 150
            lo_cap, hi_cap = seen["lower whisker"], seen["upper whisker"]
            fig_out = []
            for r_ in dark_rows:
                if r_ < hi_cap - 6 or r_ > lo_cap + 6:
                    if fig_out and r_ - fig_out[-1][-1] <= 2:
                        fig_out[-1].append(r_)
                    else:
                        fig_out.append([r_])
            fig_out = [o for o in fig_out if len(o) >= 4]
            spans = [(float(to_val(o[-1] + 3, cal)), float(to_val(o[0] - 3, cal))) for o in fig_out]
            centres = [float(to_val(np.mean(o), cal)) for o in fig_out]
            # two file outliers closer than a marker's size share one plotted diamond
            each_in = all(any(lo <= v <= hi for lo, hi in spans) for v in outl)
            each_used = all(any(lo <= v <= hi for v in outl) for lo, hi in spans)
            fig_txt = " ".join(f"{c:.2f}" for c in sorted(centres))
            if len(centres) < len(outl):
                fig_txt += " (one marker; spans " + " ".join(f"{lo:.2f}-{hi:.2f}" for lo, hi in spans) + ")"
            comp.append({"panel": f"7{pan}", "group": grp, "item": "outliers",
                         "file": " ".join(f"{v:.2f}" for v in outl), "figure": fig_txt,
                         "diff": " ".join(f"{a - b:+.2f}" for a, b in zip(outl, sorted(centres)))
                         if len(outl) == len(centres) else "",
                         "tolerance": f"±{BOX_TOL}",
                         "agrees": "yes" if each_in and each_used else "no"})
            for v in outl:
                marks.append(("x", cx, float(to_px(v, cal)), True))
            lab = {("ADIPOQ", "IUGR"): "draws 400-499\n65 + 8 z", ("ADIPOQ", "AGA"): "draws 500-599\n45 + 8 z",
                   ("LEP", "IUGR"): "draws 600-699\n70 + 8 z", ("LEP", "AGA"): "draws 700-799\n50 + 8 z"}[gene, grp]
            labels.append((cx + BOX_HALF // 2 + 12, float(to_px(st["upper whisker"], cal)) + 52, lab))

    # ---- panels C and D: scatter of expression against methylation ----
    scatter_counts = {}
    for pan, gene, cx_, cy_ in (("C", "ADIPOQ", C_X, C_Y), ("D", "LEP", D_X, D_Y)):
        m = t[f"Methylation_{gene}"]
        e = t[f"Relative_Expression_{gene}"]
        px, py = to_px(m, cx_), to_px(e, cy_)
        x0, x1 = int(min(px.min(), cx_[0][1])) - 40, int(max(px.max(), cx_[1][1])) + 40
        for grp, idx in groups.items():
            d = dist_to(masks[grp], px[idx], py[idx])
            under = dist_to(line, px[idx], py[idx], r=6) <= SCATTER_TOL_PX + 2
            ok = d <= SCATTER_TOL_PX
            n_ok, n_line = int(ok.sum()), int((~ok & under).sum())
            n_miss = len(idx) - n_ok - n_line
            # plotted markers of this group with no file value near them (legend excluded)
            sub = np.zeros_like(masks[grp])
            sub[1060:1840, x0:x1] = masks[grp][1060:1840, x0:x1]
            orphan = [b for b in blobs(sub) if b[2] >= 15
                      and np.hypot(px[idx] - b[0], py[idx] - b[1]).min() > 12
                      and not (b[1] < 1140 and b[0] > (x1 - 200))]   # legend box, top right
            scatter_counts[pan, grp] = (n_ok, n_line, n_miss, len(orphan))
            comp.append({"panel": f"7{pan}", "group": grp, "item": "file points on a plotted marker",
                         "file": str(len(idx)), "figure": str(n_ok), "diff": "",
                         "tolerance": f"{SCATTER_TOL_PX} px", "agrees": "yes" if n_miss == 0 else "no"})
            comp.append({"panel": f"7{pan}", "group": grp, "item": "file points under the regression line",
                         "file": str(len(idx)), "figure": str(n_line), "diff": "", "tolerance": "", "agrees": ""})
            comp.append({"panel": f"7{pan}", "group": grp, "item": "file points with no marker",
                         "file": str(len(idx)), "figure": str(n_miss), "diff": "", "tolerance": "",
                         "agrees": "yes" if n_miss == 0 else "no"})
            comp.append({"panel": f"7{pan}", "group": grp, "item": "plotted markers with no file point",
                         "file": "", "figure": str(len(orphan)), "diff": "", "tolerance": "12 px",
                         "agrees": "yes" if not orphan else "no"})
            for i in idx:
                marks.append(("ring", px[i], py[i], i in repro))
        # regression line: ordinary least squares of expression on methylation, both groups pooled
        slope, icpt = np.polyfit(m, e, 1)
        ys, xs = np.nonzero(line[1060:1840, x0:x1])
        ps, pi = np.polyfit(xs + x0, ys + 1060, 1)
        for xv in (cx_[0][0], cx_[1][0]):
            xp = float(to_px(xv, cx_))
            fig_e = float(to_val(ps * xp + pi, cy_))
            comp.append({"panel": f"7{pan}", "group": "both", "item": f"regression line at {xv}%",
                         "file": f"{icpt + slope * xv:.3f}", "figure": f"{fig_e:.3f}",
                         "diff": f"{icpt + slope * xv - fig_e:+.3f}", "tolerance": "±0.02",
                         "agrees": "yes" if abs(icpt + slope * xv - fig_e) <= 0.02 else "no"})
        lx = np.array([m.min(), m.max()])
        marks.append(("rline", to_px(lx, cx_), to_px(icpt + slope * lx, cy_), True))
        labels.append(({"C": 830, "D": 2330}[pan], {"C": 1200, "D": 1290}[pan], "draws 0-799: dCt and methylation\n"
                       "expression = 2^-(dCt - mean AGA dCt)"))

    # ---- write figure_comparison.csv ----
    with open(HERE / "figure_comparison.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(comp[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(comp)

    # ---- draw ----
    n_pts = sum(v[0] + v[1] for v in scatter_counts.values())
    n_tot = 400
    n_box = sum(1 for c in comp if c["panel"] in ("7A", "7B") and c["agrees"] == "yes")
    n_boxall = sum(1 for c in comp if c["panel"] in ("7A", "7B"))
    h, wpx = img.shape[:2]
    fig, axs = plt.subplots(1, 2, figsize=(2 * wpx / 300, h / 300 + 0.9), dpi=150)
    for ax in axs:
        ax.imshow(img, extent=(0, wpx, h, 0), interpolation="lanczos")
        ax.set_xlim(0, wpx)
        ax.set_ylim(h, 0)
        ax.axis("off")
    axs[0].set_title("Fig. 7 as published", fontsize=9)
    ax = axs[1]
    RED, BLUE = "#d00000", "#1f4fff"
    for kind, x, y, extra in marks:
        if kind == "ring":
            ax.plot(x, y, "o", ms=3.2, mfc="none", mec=RED if extra else BLUE, mew=0.6)
        elif kind == "hline":
            half, red = extra
            ax.plot([x - half, x + half], [y, y], "-", color=RED if red else BLUE, lw=0.8, dashes=(3, 2))
        elif kind == "x":
            ax.plot(x, y, "x", ms=4, color=RED, mew=0.8)
        elif kind == "rline":
            ax.plot(x, y, "--", color=RED, lw=0.9)
    for x, y, s in labels:
        ax.text(x, y, s, fontsize=4.2, color=RED, va="bottom", ha="left",
                bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.6))
    if draw_ticks:
        for pan, (xt, yt) in TICKS.items():
            ycal = {"A": A_Y, "B": B_Y, "C": C_Y, "D": D_Y}[pan]
            xl = {"A": 100, "B": 1480, "C": 100, "D": 1480}[pan]
            for v in yt:
                ax.plot([xl, xl + 30], [to_px(v, ycal)] * 2, "-", color="magenta", lw=0.8)
            if xt:
                xcal = {"C": C_X, "D": D_X}[pan]
                for v in xt:
                    ax.plot([to_px(v, xcal)] * 2, [1840, 1870], "-", color="magenta", lw=0.8)
    handles = [
        Line2D([], [], ls="none", marker="o", mfc="none", mec=RED, ms=5,
               label="C, D: file value (methylation, relative expression); all reproduced by replay.py"),
        Line2D([], [], ls="--", color=RED, label="A, B: Q1, median, Q3 and whisker ends recomputed from the file; "
               "C, D: least-squares line from the file"),
        Line2D([], [], ls="none", marker="x", color=RED, ms=5, label="A, B: points beyond 1.5 IQR in the file"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.0), fontsize=5, frameon=False, ncol=1)
    ax.set_title(f"Fig. 7: {n_pts} of {n_tot} plotted points equal a Supplementary Table 2 value "
                 f"(±{SCATTER_TOL_PX} px, ±0.17 percentage points / ±0.014);\n{n_box} of {n_boxall} box-plot elements in A, B "
                 f"agree within ±{BOX_TOL} percentage points (largest {box_max:.2f})", fontsize=6.5)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.9, bottom=0.12, wspace=0.02)
    out = HERE / "overlays" / ("figure_7_ticks.png" if draw_ticks else "figure_7_overlay.png")
    out.parent.mkdir(exist_ok=True)
    fig.savefig(out, dpi=300)
    from PIL import Image  # keep the committed PNG under 1 MB: 256-colour palette
    Image.open(out).convert("RGB").quantize(256, dither=Image.Dither.NONE).save(out, optimize=True)
    print(f"wrote {out.relative_to(HERE)}")
    for (pan, grp), (a, b, c, o) in scatter_counts.items():
        print(f"7{pan} {grp}: {a} on a marker, {b} under the regression line, {c} without a marker; "
              f"{o} plotted markers with no file point")
    print(f"7A/7B: {n_box} of {n_boxall} box-plot elements agree within ±{BOX_TOL} percentage points")


if __name__ == "__main__":
    main(draw_ticks="--ticks" in sys.argv)

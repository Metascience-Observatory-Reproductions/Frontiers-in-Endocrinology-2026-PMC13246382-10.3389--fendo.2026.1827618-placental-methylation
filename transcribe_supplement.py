"""Transcribe the two supplementary Word tables into CSV, cell text unchanged.

Reads sources/Table1.docx and sources/Table2.docx (Supplementary Material of the article,
downloaded from the PMC Open Access bucket, https://pmc-oa-opendata.s3.amazonaws.com/PMC13246382.1/)
and writes supplementary_table1.csv and supplementary_table2.csv. Standard library only.
"""

import csv
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
MC = "{http://schemas.openxmlformats.org/markup-compatibility/2006}"


def strip_textboxes(elem):
    """Remove floating text boxes (the table title sits in one, anchored in the first cell)
    and return their text."""
    found = []
    for parent in elem.iter():
        for child in list(parent):
            if child.tag == MC + "AlternateContent":
                box = next(child.iter(W + "txbxContent"), None)
                if box is not None:
                    found.append("".join(t.text or "" for t in box.iter(W + "t")).strip())
                parent.remove(child)
    return found


def docx_table(path):
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("word/document.xml"))
    tables = root.iter(W + "tbl")
    table = next(tables)
    titles = strip_textboxes(table)
    assert next(tables, None) is None, "expected one table"
    rows = []
    for tr in table.iter(W + "tr"):
        cells = []
        for tc in tr.iter(W + "tc"):
            cells.append("".join(t.text or "" for t in tc.iter(W + "t")).strip())
        rows.append(cells)
    return titles, rows


for n in (1, 2):
    titles, rows = docx_table(HERE / "sources" / f"Table{n}.docx")
    print(f"Table{n}.docx title (text box): {' | '.join(titles)}")
    for r in rows[1:]:
        for cell in r[2:]:
            assert re.fullmatch(r"-?\d+\.\d+", cell), cell
    out = HERE / f"supplementary_table{n}.csv"
    with open(out, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    print(f"{out.name}: {len(rows) - 1} rows x {len(rows[0])} columns")

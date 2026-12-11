#!/usr/bin/env python3
"""
Supplementary Data S1 as an Excel workbook.

Reads   ic50/output-data-potency/supplementary_data_S1.csv          (08-supplementary-data.R)
        ic50/output-data-potency/supplementary_data_S1_readme.csv
Writes  ic50/output-tables/Supplementary_Data_S1_potency.xlsx
          sheet "README"                          title, notes and one row per column definition
          sheet "Supplementary_Data_S1_potency"   the data, bold header row frozen, autofilter

Cells: numbers as numbers (compound ids too, as in the earlier Excel file), TRUE/FALSE as
booleans, empty = no cell, everything else as text. Standard library only; the zip entries
carry a fixed timestamp, so the file is byte-reproducible. Self-check: the data sheet read
back equals the CSV.

    python3 -I 09-supplementary-data-xlsx.py      (after 08-supplementary-data.R)
"""

import csv
import os
import re
import zipfile
from xml.sax.saxutils import escape

DIR_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
DIR_DATA = os.path.join(DIR_ROOT, "ic50", "output-data-potency")
F_DATA = os.path.join(DIR_DATA, "supplementary_data_S1.csv")
F_README = os.path.join(DIR_DATA, "supplementary_data_S1_readme.csv")
F_OUT = os.path.join(DIR_ROOT, "ic50", "output-tables", "Supplementary_Data_S1_potency.xlsx")
SHEET_DATA = "Supplementary_Data_S1_potency"

NS = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" ' \
     'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"'
RE_NUM = re.compile(r"^-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")

# styles: 0 normal, 1 bold (header, headings), 2 title, 3 wrapped text (README descriptions)
STYLES = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet {NS}><fonts count="3"><font><sz val="12"/><name val="Calibri"/><family val="2"/></font><font><b/><sz val="12"/><name val="Calibri"/><family val="2"/></font><font><b/><sz val="14"/><name val="Calibri"/><family val="2"/></font></fonts><fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders><cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="4"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/><xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/><xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf></cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>"""


def col_name(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def cell(ref, value, style=0, typed=True):
    st = f' s="{style}"' if style else ""
    if value == "":
        return f'<c r="{ref}"{st}/>' if style else ""
    if typed and value in ("TRUE", "FALSE"):
        return f'<c r="{ref}"{st} t="b"><v>{1 if value == "TRUE" else 0}</v></c>'
    if typed and RE_NUM.match(value):
        return f'<c r="{ref}"{st}><v>{value}</v></c>'
    return f'<c r="{ref}"{st} t="inlineStr"><is><t xml:space="preserve">{escape(value)}</t></is></c>'


def sheet_xml(rows, widths, styles=None, header=False, typed=True):
    """rows: list of lists of str; styles: per-row style or per-cell list."""
    cols = "".join(f'<col min="{i + 1}" max="{i + 1}" width="{w:.1f}" customWidth="1"/>'
                   for i, w in enumerate(widths))
    view = ('<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
            'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>' if header else
            '<sheetViews><sheetView workbookViewId="0"/></sheetViews>')
    body = []
    for r, row in enumerate(rows, 1):
        st = styles[r - 1] if styles else 0
        cs = "".join(cell(f"{col_name(c)}{r}", v, st[c] if isinstance(st, list) else st,
                          typed and not (header and r == 1))
                     for c, v in enumerate(row))
        body.append(f'<row r="{r}">{cs}</row>')
    ref = f"A1:{col_name(max(len(r) for r in rows) - 1)}{len(rows)}"
    filt = f'<autoFilter ref="{ref}"/>' if header else ""
    return (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<worksheet {NS}>'
            f'<dimension ref="{ref}"/>{view}<sheetFormatPr defaultRowHeight="16"/><cols>{cols}</cols>'
            f'<sheetData>{"".join(body)}</sheetData>{filt}</worksheet>')


def read_csv(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.reader(f))


def main():
    data = read_csv(F_DATA)
    readme = read_csv(F_README)
    assert readme[0] == ["kind", "text", "desc"], readme[0]

    # README: column A = text / column name, B = description (wrapped)
    r_rows, r_styles = [], []
    for kind, text, desc in readme[1:]:
        if kind == "column":
            r_rows.append([text, desc]); r_styles.append([1, 3])
        else:
            r_rows.append([text]); r_styles.append({"title": 2, "heading": 1}.get(kind, 0))
    readme_xml = sheet_xml(r_rows, [42, 110], r_styles, typed=False)

    # data: width from the longest entry per column (header included), capped
    widths = [min(60, max(len(r[c]) for r in data) * 1.1 + 2) for c in range(len(data[0]))]
    data_xml = sheet_xml(data, widths, [1] + [0] * (len(data) - 1), header=True)

    workbook = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<workbook {NS}><sheets>'
                f'<sheet name="README" sheetId="1" r:id="rId1"/>'
                f'<sheet name="{SHEET_DATA}" sheetId="2" r:id="rId2"/></sheets>'
                f'<definedNames><definedName name="_xlnm._FilterDatabase" localSheetId="1" hidden="1">'
                f"'{SHEET_DATA}'!$A$1:${col_name(len(data[0]) - 1)}${len(data)}</definedName></definedNames>"
                f'</workbook>')
    rel = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
    wb_rels = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
               f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
               f'<Relationship Id="rId1" Type="{rel}/worksheet" Target="worksheets/sheet1.xml"/>'
               f'<Relationship Id="rId2" Type="{rel}/worksheet" Target="worksheets/sheet2.xml"/>'
               f'<Relationship Id="rId3" Type="{rel}/styles" Target="styles.xml"/></Relationships>')
    rels = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
            f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            f'<Relationship Id="rId1" Type="{rel}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
    ct = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
          '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
          '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
          '<Default Extension="xml" ContentType="application/xml"/>'
          '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
          '<Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
          '<Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
          '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
          '</Types>')
    parts = [("[Content_Types].xml", ct), ("_rels/.rels", rels), ("xl/workbook.xml", workbook),
             ("xl/_rels/workbook.xml.rels", wb_rels), ("xl/styles.xml", STYLES),
             ("xl/worksheets/sheet1.xml", readme_xml), ("xl/worksheets/sheet2.xml", data_xml)]

    tmp = F_OUT + ".tmp"
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for name, xml in parts:
            zi = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, xml.encode("utf-8"))
    os.replace(tmp, F_OUT)

    # self-check: the data sheet read back equals the CSV
    with zipfile.ZipFile(F_OUT) as z:
        x = z.read("xl/worksheets/sheet2.xml").decode("utf-8")
    back = []
    for row in re.findall(r"<row [^>]*>(.*?)</row>", x):
        vals = {}
        for ref, t, v, s in re.findall(r'<c r="([A-Z]+)\d+"(?: s="\d+")?(?: t="(\w+)")?>(?:<v>([^<]*)</v>|<is><t[^>]*>([^<]*)</t></is>)', row):
            vals[ref] = {"b": "TRUE" if v == "1" else "FALSE", "inlineStr": s}.get(t, v)
        back.append(vals)
    for r, (row, vals) in enumerate(zip(data, back)):
        got = [vals.get(col_name(c), "") for c in range(len(row))]
        got = [g.replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&") for g in got]
        assert got == row, f"data row {r + 1} does not read back: {got[:5]} vs {row[:5]}"
    assert len(back) == len(data)
    print(f"{os.path.relpath(F_OUT, DIR_ROOT)}: README ({len(r_rows)} rows) + {SHEET_DATA} "
          f"({len(data) - 1} rows x {len(data[0])} columns); read-back check passed")


if __name__ == "__main__":
    main()

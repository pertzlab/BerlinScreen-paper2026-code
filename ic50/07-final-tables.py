#!/usr/bin/env python3
"""
Final values of Table 1 and Supplementary Table S8.

Two authors reviewed the rule-based values of Table S8 (05-potency-table.R) against the
concentration-response curves and the well images (Supplementary Section S1.6). The reviewed
table is the input, inputs/table_S8_reviewed.csv: one row per compound x cell line x readout,
in the order of the printed table, with the value as printed and the cell-loss note of the
compound in that cell line. Entries set by hand are marked "**"; three further entries were
changed without "**" (406863 A2058 AKT, 407078 A375 ERK, 407129 A375 AKT).

Ranges of the model-free (*) values: the reviewed table carries the per-plate min-max of the
automated values, which can miss the value itself. For every single-* entry whose value the
review kept (i.e. it equals the automated value in output-data-potency/potency_table.csv), the
value and range are replaced by the automated display: 2 significant digits and the replicate
envelope, which always contains the value. Entries set in the review (**) and values the review
changed are kept exactly as reviewed. The script stops if a single-* value has no automated
counterpart, so a value the review changed is never silently replaced.

Table 1: the compounds with at least one submicromolar value after the review (Supplementary
Table S8 lists all 48 final hits).

Reads   ic50/inputs/table_S8_reviewed.csv
        ic50/output-data-potency/potency_table.csv               (05-potency-table.R)
Writes  ic50/output-data-potency/table_values_final.csv           every S8 cell as printed, and
                                                                  in_table_1; read by
                                                                  08-supplementary-data.R
        ic50/output-tables/Table_1.csv                           one row per compound
        ic50/output-tables/Supplementary_Table_S8.csv            one row per compound, with the
                                                                  cell-loss notes

Standard library only.

    python3 -I 07-final-tables.py
"""

import csv
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
S8_REVIEWED = os.path.join(HERE, "inputs", "table_S8_reviewed.csv")
POTENCY = os.path.join(HERE, "output-data-potency", "potency_table.csv")
OUT_VALUES = os.path.join(HERE, "output-data-potency", "table_values_final.csv")
DIR_TABLES = os.path.join(HERE, "output-tables")

# column order of Tables 1 and S8
COLS = [("MM121224", "erk"), ("MM121224", "akt"), ("M000921", "erk"), ("M000921", "akt"),
        ("A2058", "erk"), ("A2058", "akt"), ("A375", "erk"), ("A375", "akt")]
CELLS = ["MM121224", "M000921", "A2058", "A375"]

RE_STAR = re.compile(r"^([0-9.]+\*)\s*\((.+)\)$")     # '0.0584* (0.2–1.5)'; not '**'


def norm(s):
    """Whitespace and spacing as printed: '1.45 ± 0.12' -> '1.45±0.12', '> 40' -> '>40'."""
    s = re.sub(r"\s+", " ", (s or "").replace(" ", " ")).strip()
    s = re.sub(r"\s*([±–])\s*", r"\1", s)
    s = re.sub(r"\s+\*", "*", s)
    s = re.sub(r"^>\s+", ">", s)
    return s


def read_reviewed():
    """(values {(comp, cell, readout): value}, rows [(library, comp, name)] in table order,
    notes {(comp, cell): cell-loss note})."""
    values, rows, notes = {}, [], {}
    with open(S8_REVIEWED, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            key = (r["comp"], r["cell_line"], r["readout"])
            if key in values:
                sys.exit(f"duplicate entry {key} in {S8_REVIEWED}")
            values[key] = r["value"]
            if not rows or rows[-1][1] != r["comp"]:
                rows.append((r["library"], r["comp"], r["name"]))
            notes[(r["comp"], r["cell_line"])] = r["cell_loss_note"].replace("toxicat", "toxic at")
    if len(rows) != len({c for _, c, _ in rows}) or len(values) != 8 * len(rows):
        sys.exit(f"{S8_REVIEWED}: expected 8 entries per compound, each compound in one block")
    if any("[" in v for v in values.values()):
        sys.exit("reviewed S8 has a bracketed [a–b] entry; the envelope range has no such form")
    return values, rows, notes


def envelope_ranges(reviewed):
    """Reviewed values with the automated display (2-digit value, replicate-envelope range) for
    every kept single-* value.

    The reviewed S8 prints model-free values with 3 significant digits (e.g. 0.0584*). A reviewed
    value counts as kept when it equals the automated estimate rounded to 3 digits (within half a
    unit of the 3rd digit, the CSV holding 4). Returns (values, changed)."""
    auto = {}
    with open(POTENCY, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["estimate_type"] == "interp":
                auto[(r["comp"], r["cell_line"], r["readout"])] = (norm(r["display"]), float(r["estimate"]))
    out, changed = dict(reviewed), []
    for key, v in reviewed.items():
        m = RE_STAR.match(v)
        if not m:
            continue
        disp, est = auto.get(key, ("", float("nan")))
        rev = float(m.group(1).rstrip("*"))
        half_unit = 0.5 * 10 ** (math.floor(math.log10(rev)) - 2)
        if not RE_STAR.match(disp) or not abs(rev - est) <= half_unit * 1.01:
            sys.exit(f"reviewed {v!r} for {key} is not the automated model-free value "
                     f"({disp!r}, estimate {est}); decide its display by hand")
        out[key] = disp
        if disp != v:
            changed.append((key, v, disp))
    return out, changed


def is_submicromolar(v):
    """'0.586* (0.12–6.6)' and '<0.078' count; '<1.25**', '>40', 'no effect' do not."""
    if v.startswith(">"):
        return False
    m = re.match(r"^<?\s*([0-9.]+)", v)
    return bool(m) and (float(m.group(1)) < 1 if not v.startswith("<") else float(m.group(1)) <= 1)


def table1_selection(final):
    """Compounds of the final Table 1: at least one submicromolar value after the review."""
    return sorted({k[0] for k, v in final.items() if is_submicromolar(v)})


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    reviewed, rows, notes = read_reviewed()
    final, changed = envelope_ranges(reviewed)
    sel = table1_selection(final)
    os.makedirs(DIR_TABLES, exist_ok=True)

    # every S8 cell as printed, with in_table_1
    write_csv(OUT_VALUES, ["comp", "cell_line", "readout", "table_value", "in_table_1"],
              [[c, cl, ro, re.sub(r"\s+", " ", v).strip(), "TRUE" if c in sel else "FALSE"]
               for (c, cl, ro), v in sorted(final.items())])

    head = ["library", "compound_id", "compound_name"] + [f"{cl} {ro.upper()}" for cl, ro in COLS]

    # Table S8: every compound, in the order of the printed table
    write_csv(os.path.join(DIR_TABLES, "Supplementary_Table_S8.csv"),
              head + [f"{cl} cell loss" for cl in CELLS],
              [[lib, c, name] + [final[(c, cl, ro)] for cl, ro in COLS] + [notes[(c, cl)] for cl in CELLS]
               for lib, c, name in rows])

    # Table 1: libraries in the order of Table S8, compounds by id within a library
    lib_order = list(dict.fromkeys(lib for lib, _, _ in rows))
    info = {c: (lib, name) for lib, c, name in rows}
    t1 = sorted(sel, key=lambda c: (lib_order.index(info[c][0]), c))
    write_csv(os.path.join(DIR_TABLES, "Table_1.csv"), head,
              [[info[c][0], c, info[c][1]] + [final[(c, cl, ro)] for cl, ro in COLS] for c in t1])

    n_dstar = sum("**" in v for v in final.values())
    n_star = sum(bool(RE_STAR.match(v)) for v in final.values())
    print(f"Table S8: {len(rows)} compounds, {len(final)} cells ({n_dstar} with **, {n_star} model-free *); "
          f"{len(changed)} model-free values given the automated display and replicate envelope")
    for key, old, new in changed:
        print(f"    {' '.join(key):24s} {old:24s} -> {new}")
    print(f"Table 1: {len(t1)} compounds with at least one submicromolar value")
    # the legend does not explain bounds as a selection route; fail if one ever becomes the only one
    bound_only = [c for c in sel if not any(is_submicromolar(v) and not v.startswith("<")
                                            for k, v in final.items() if k[0] == c)]
    if bound_only:
        sys.exit(f"selected only through an upper bound, extend the Table 1 legend: {bound_only}")


if __name__ == "__main__":
    main()

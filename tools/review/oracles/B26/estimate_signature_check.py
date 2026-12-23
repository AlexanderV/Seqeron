#!/usr/bin/env python3
"""Compare the default ESTIMATE signature gene lists of ImmuneAnalyzer.cs with the published Supplementary Data 1
of Yoshihara et al. (2013) Nat Commun 4:2612 (the xlsx 'signatures' sheet: rows Stromal141_UP and Immune141_UP).

Usage (run with `python3 -I`, standard library only):
    python3 -I estimate_signature_check.py SUPPLEMENTARY_DATA_1.xlsx ImmuneAnalyzer.cs

The xlsx is downloaded data (untrusted): it is only parsed as XML, never executed.
Source of the file (2026-12-23): https://static-content.springer.com/esm/art%3A10.1038%2Fncomms3612/MediaObjects/41467_2013_BFncomms3612_MOESM488_ESM.xlsx
Prints the list sizes and whether the repository lists equal the published ones (same genes, same order).
"""
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_signature_rows(path):
    z = zipfile.ZipFile(path)
    shared = [
        "".join(t.text or "" for t in si.iter("{%s}t" % NS["m"]))
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS)
    ]
    # sheet "signatures" is the first worksheet of the workbook (xl/worksheets/sheet1.xml in the published file)
    sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    sets = {}
    for row in sheet.iter("{%s}row" % NS["m"]):
        values = []
        for c in row.findall("m:c", NS):
            v = c.find("m:v", NS)
            if v is None:
                continue
            values.append(shared[int(v.text)] if c.get("t") == "s" else v.text)
        if values and values[0] in ("Stromal141_UP", "Immune141_UP"):
            sets[values[0]] = values[2:]  # [set name, description, gene1, gene2, ...]
    return sets


def read_repo_list(cs_path, field):
    text = open(cs_path, encoding="utf-8").read()
    start = text.index(field + " = new")
    return re.findall(r'"([^"]+)"', text[start:text.index("};", start)])


def main():
    xlsx, cs = sys.argv[1], sys.argv[2]
    paper = read_signature_rows(xlsx)
    repo = {
        "Stromal141_UP": read_repo_list(cs, "DefaultStromalSignatureGenes"),
        "Immune141_UP": read_repo_list(cs, "DefaultImmuneSignatureGenes"),
    }
    for name in ("Stromal141_UP", "Immune141_UP"):
        p, r = paper[name], repo[name]
        print(f"{name}: paper {len(p)} genes ({len(set(p))} distinct), repository {len(r)} genes ({len(set(r))} distinct), "
              f"identical in content and order: {p == r}, same set: {set(p) == set(r)}")
        for i, (a, b) in enumerate(zip(r, p)):
            if a != b:
                print(f"  position {i + 1}: repository {a} / paper {b}")


if __name__ == "__main__":
    main()

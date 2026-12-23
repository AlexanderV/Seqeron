"""Dumps ImmuneAnalyzer.DefaultSignatureMatrix (the illustrative 22 x 5-marker toy matrix) from the C# source as a
genes x cell types TSV (0 where a gene is not a marker of the cell type), cell types in source order, genes in order of
first appearance.   usage: python3 dump_default_matrix.py ImmuneAnalyzer.cs OUT.tsv
"""
import re
import sys

src = open(sys.argv[1], encoding="utf-8").read()
i = src.index("DefaultSignatureMatrix =")
j = src.index("\n        };", i)
body = src[i:j]
cells = {}
for m in re.finditer(r'\["([^"]+)"\] = new Dictionary<string, double>\s*\{(.*?)\}', body, re.S):
    cells[m.group(1)] = {g: float(v) for g, v in re.findall(r'\["([^"]+)"\]\s*=\s*([0-9.]+)', m.group(2))}
genes = []
for c in cells.values():
    for g in c:
        if g not in genes:
            genes.append(g)
with open(sys.argv[2], "w") as o:
    o.write("Gene symbol\t" + "\t".join(cells) + "\n")
    for g in genes:
        o.write(g + "\t" + "\t".join(repr(cells[c].get(g, 0.0)) for c in cells) + "\n")
print(len(cells), "cell types", len(genes), "genes")

#!/usr/bin/env python3
"""AGP v2.1 oracle (R3-WP4b, A20-15c): an independent writer (own N-run splitting, own column assembly) and an independent validator of the
NCBI AGP v2.1 column rules (www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/ + the four example pages). Writes the oracle rows of
tests/.../TestData/Assembly/agp_oracle.jsonl: scaffolds (id, sequence), minGapLength, gapType, linkage, evidence and the expected AGP text.
Every expected text is validated before it is written; the spec's own example lines are checked in the C# test.
Usage: agp_oracle.py OUT.jsonl
"""
import json, random, re, sys

GAP_TYPES = {"scaffold", "contig", "centromere", "short_arm", "heterochromatin", "telomere", "repeat", "contamination"}
EVIDENCE = {"na", "paired-ends", "align_genus", "align_xgenus", "align_trnscpt", "within_clone", "clone_contig", "map", "pcr",
            "proximity_ligation", "strobe", "unspecified"}
COMPONENT_TYPES = set("ADFGOPW")
# (gap_type, linkage) -> valid per "Describing breaks and continuity"
VALID = {("scaffold", "yes"), ("repeat", "yes"), ("contamination", "yes"), ("contig", "no"), ("repeat", "no"),
         ("centromere", "no"), ("short_arm", "no"), ("heterochromatin", "no"), ("telomere", "no")}


def split_runs(seq, min_gap):
    """Maximal runs of non-ACGT (N-like) symbols of length >= min_gap are gaps; the rest are contigs (QUAST split_by_ns)."""
    parts, i, n = [], 0, len(seq)
    cur = 0
    for m in re.finditer(r"[^ACGTacgt]+", seq):
        if m.end() - m.start() >= min_gap:
            if m.start() > cur: parts.append(("W", cur, m.start()))
            parts.append(("gap", m.start(), m.end()))
            cur = m.end()
    if cur < n: parts.append(("W", cur, n))
    return parts


def write_agp(scaffolds, min_gap, gap_type, linkage, evidence, pragma=True):
    out = ["##agp-version\t2.1"] if pragma else []
    for sid, seq in scaffolds:
        n = 0
        ci = 0
        for kind, a, b in split_runs(seq, min_gap):
            n += 1
            if kind == "W":
                ci += 1
                out.append("\t".join(map(str, [sid, a + 1, b, n, "W", f"{sid}_contig{ci}", 1, b - a, "+"])))
            else:
                ln = b - a
                out.append("\t".join(map(str, [sid, a + 1, b, n, "U" if ln == 100 else "N", ln, gap_type, linkage, evidence])))
    return "".join(l + "\n" for l in out)


def validate(text):
    """NCBI AGP v2.1 'Validation' rules; returns a list of error strings."""
    errs, last = [], {}
    for ln, line in enumerate(text.split("\n")[:-1], 1):
        if line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) != 9: errs.append(f"{ln}: {len(c)} columns"); continue
        obj, beg, end, part, ctype = c[0], c[1], c[2], c[3], c[4]
        if not all(re.fullmatch(r"[1-9][0-9]*", x) for x in (beg, end, part)): errs.append(f"{ln}: numeric columns"); continue
        beg, end, part = int(beg), int(end), int(part)
        if beg > end: errs.append(f"{ln}: beg > end")
        prev = last.get(obj)
        if prev is None:
            if part != 1 or beg != 1: errs.append(f"{ln}: object must start at part 1 / beg 1")
        else:
            if part != prev[0] + 1: errs.append(f"{ln}: part number")
            if beg != prev[1] + 1: errs.append(f"{ln}: object ranges not sequential")
        last[obj] = (part, end)
        if ctype in ("N", "U"):
            if not re.fullmatch(r"[1-9][0-9]*", c[5]): errs.append(f"{ln}: gap length"); continue
            if int(c[5]) != end - beg + 1: errs.append(f"{ln}: gap length != object span")
            if ctype == "U" and int(c[5]) != 100: errs.append(f"{ln}: U gap must be 100")
            if c[6] not in GAP_TYPES: errs.append(f"{ln}: gap type")
            if c[7] not in ("yes", "no"): errs.append(f"{ln}: linkage")
            elif (c[6], c[7]) not in VALID: errs.append(f"{ln}: invalid gap type/linkage")
            toks = c[8].split(";")
            if any(t not in EVIDENCE for t in toks): errs.append(f"{ln}: evidence")
            if (c[7] == "no") != (c[8] == "na"): errs.append(f"{ln}: na iff linkage no")
        elif ctype in COMPONENT_TYPES:
            if not (re.fullmatch(r"[1-9][0-9]*", c[6]) and re.fullmatch(r"[1-9][0-9]*", c[7])): errs.append(f"{ln}: component span"); continue
            if int(c[6]) > int(c[7]): errs.append(f"{ln}: component_beg > component_end")
            if int(c[7]) - int(c[6]) != end - beg: errs.append(f"{ln}: component span != object span")
            if c[8] not in ("+", "-", "plus", "minus", "?", "0", "na"): errs.append(f"{ln}: orientation")
        else:
            errs.append(f"{ln}: component type {ctype}")
    # scaffolds (non-chromosome objects): no leading / trailing gap line
    by_obj = {}
    for line in text.split("\n")[:-1]:
        if line.startswith("#"): continue
        c = line.split("\t"); by_obj.setdefault(c[0], []).append(c[4])
    for o, types in by_obj.items():
        if types[0] in "NU" or types[-1] in "NU": errs.append(f"{o}: starts/ends with a gap")
    return errs


def rand_scaffold(rng, sid):
    parts = []
    for i in range(rng.randint(1, 5)):
        parts.append("".join(rng.choice("ACGT") for _ in range(rng.randint(15, 60))))
        if i < 4 and rng.random() < 0.8:
            parts.append("N" * rng.choice([1, 3, 9, 10, 12, 50, 100, 100, 213, 1000]))
    s = "".join(parts)
    while s and s[-1] == "N": s = s[:-1]
    return sid, s


if __name__ == "__main__":
    rng = random.Random(20261204)
    combos = [("scaffold", "yes", "paired-ends"), ("scaffold", "yes", "align_genus;paired-ends"), ("contig", "no", "na"),
              ("repeat", "yes", "within_clone"), ("repeat", "no", "na"), ("contamination", "yes", "unspecified"),
              ("scaffold", "yes", "proximity_ligation"), ("scaffold", "yes", "map")]
    rows = []
    for i in range(48):
        scs = [rand_scaffold(rng, f"scf{i}_{j}") for j in range(rng.randint(1, 3))]
        mg = rng.choice([1, 10, 10, 10, 20, 100])
        gt, lk, ev = combos[i % len(combos)]
        pragma = i % 5 != 0
        text = write_agp(scs, mg, gt, lk, ev, pragma)
        bad = validate(text)
        if bad:  # a scaffold whose short-N handling yields a leading gap etc. is skipped
            continue
        rows.append(dict(name=f"agp{i}", scaffolds=scs, minGapLength=mg, gapType=gt, linkage=lk == "yes", evidence=ev, pragma=pragma, agp=text))
    with open(sys.argv[1], "w") as f:
        for r in rows: f.write(json.dumps(r) + "\n")
    print(len(rows), "rows")

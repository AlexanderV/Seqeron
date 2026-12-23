#!/usr/bin/env python3
"""MRNA-IMMUNOSTIM-001 oracle (independent of the C# code).

Computes, from OPENED sources only (see docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md), the reference values for the
innate-immune-sensing profile of an IVT mRNA sequence:
  1. motif   - overlapping occurrences (0-based start) of the published TLR7/8 ssRNA motifs, found by a plain regex lookahead:
               UGUGU and UGU (Judge 2005), GUCCUUCAA (Hornung 2005), RNA40 GCCCGUCUGUUGUGUGACUC (Heil 2004), and the G+U fraction
               of RNA40 (the reference "GU-rich" 20-mer).
  2. uridine - U count / fraction, and unmodified-U count = U x (1 - f) for modified fraction f (Kariko 2005, 2008).
  3. fold    - ViennaRNA 2.8.0 `RNA.fold` (Turner 2004, default parameters, 37 C) MFE structure of the transcript, then
               the longest UNINTERRUPTED helix (maximal run of stacked pairs (i,j),(i+1,j-1),...), the 3'-terminal helix (stack
               containing the pair of the last nucleotide), the 5'-end pair partner and its 3' overhang (Schlee 2009 RIG-I).
  4. cpg     - CG dinucleotide count, CpG observed/expected, and the Krieg-1995 hexamer RRCGYY on the DNA-sense strand.
Transcripts: BNT162b2 expression-vector records OR134577.1 (fetched at run time from NCBI E-utilities; +1 .. end of the record),
phage T7 Tphi terminator window of RefSeq NC_001604.1 (50 nt ending at 24210), and hand-designed cases whose expected helix is
derived by hand in the Evidence file and confirmed here.
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz
Usage:  python3 -I tools/review/oracles/B32/mrna_immunostim_oracle.py   (needs network: eutils.ncbi.nlm.nih.gov, client name
        Seqeron-review/1.0; ViennaRNA 2.8.0 python bindings `RNA`, Biopython >= 1.80)
"""
import gzip, json, random, re, time, urllib.error, urllib.request
from pathlib import Path
import RNA

UA = {"User-Agent": "Seqeron-review/1.0"}
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz"
EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
PROMOTER = "TAATACGACTCACTATA"
RNA40 = "GCCCGUCUGUUGUGUGACUC"
MOTIFS = {"UGUGU": "Judge 2005", "UGU": "Judge 2005", "GUCCUUCAA": "Hornung 2005", RNA40: "Heil 2004 (RNA40)"}


def fasta(acc):
    for wait in (0, 4, 8, 16, 32):          # NCBI answers 429 under load: back off and retry
        time.sleep(wait)
        try:
            r = urllib.request.urlopen(urllib.request.Request(EUT + acc, headers=UA), timeout=60).read().decode()
            break
        except urllib.error.HTTPError as e:
            if e.code != 429:
                raise
    else:
        raise RuntimeError("NCBI rate limit: " + acc)
    return "".join(l.strip() for l in r.splitlines() if not l.startswith(">")).upper()


def hits(rna, motif):
    return [m.start() for m in re.finditer("(?=" + motif + ")", rna)]


def pairs_from_db(db):
    st, out = [], {}
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")":
            j = st.pop()
            out[j] = i
            out[i] = j
    return out


def helices(pt):
    """maximal runs of stacked pairs; returns list of (i, j, len) with i the 5'-most opening index."""
    res, seen = [], set()
    for i in sorted(k for k, v in pt.items() if v > k):
        if i in seen:
            continue
        # only start at the outermost pair of a run
        if (i - 1) in pt and pt[i - 1] == pt[i] + 1:
            continue
        n, a, b = 0, i, pt[i]
        while a in pt and pt[a] == b and a < b:
            seen.add(a)
            n += 1
            a, b = a + 1, b - 1
        res.append((i, pt[i], n))
    return res


def fold_row(rid, source, rna):
    rna = rna.upper().replace("T", "U")
    db, mfe = RNA.fold(rna)
    pt = pairs_from_db(db)
    hs = helices(pt)
    best = max(hs, key=lambda h: (h[2], -h[0]), default=(-1, -1, 0))
    last = len(rna) - 1
    term = 0
    if last in pt:
        a, b = pt[last], last           # pair (a, last); stack inwards on the 5' side: (a+1, last-1) ...
        # helix length of the stack that contains the pair (a,last): extend outward-in both ways
        k = 1
        x, y = a - 1, b + 1
        while x in pt and pt[x] == y:
            k += 1
            x, y = x - 1, y + 1
        x, y = a + 1, b - 1
        while x in pt and pt[x] == y and x < y:
            k += 1
            x, y = x + 1, y - 1
        term = k
    five_partner = pt.get(0, -1)
    return {"kind": "fold", "id": rid, "source": source, "rna": rna, "length": len(rna), "structure": db, "mfe": round(mfe, 2),
            "pairedFraction": round(len(pt) / len(rna), 6), "longestHelix": best[2], "longestHelixStart": best[0],
            "longestHelixPartner": best[1], "helixCount": len(hs), "threePrimeHelix": term,
            "fivePrimePartner": five_partner,
            "fivePrimeOverhang3": (last - five_partner) if five_partner >= 0 else -1,
            "viennaVersion": RNA.__version__}


def motif_row(rid, source, rna):
    rna = rna.upper().replace("T", "U")
    gu = sum(c in "GU" for c in RNA40) / len(RNA40)
    return {"kind": "motif", "id": rid, "source": source, "rna": rna,
            "hits": {m: hits(rna, m) for m in MOTIFS}, "rna40GuFraction": gu,
            "u": rna.count("U"), "uFraction": rna.count("U") / len(rna), "length": len(rna)}


def cpg_row(rid, source, rna):
    dna = rna.upper().replace("U", "T")
    n = len(dna)
    cg = len(hits(dna, "CG"))
    c, g = dna.count("C"), dna.count("G")
    oe = (cg * n / (c * g)) if c and g else None
    return {"kind": "cpg", "id": rid, "source": source, "dna": dna, "cg": cg, "oe": oe,
            "krieg": hits(dna, "[AG][AG]CG[CT][CT]")}


rows = []
cases = []  # (id, source, rna)

# ---- real transcripts -------------------------------------------------------------------------------------------------
s = fasta("OR134577.1")
i = s.find(PROMOTER)
assert i >= 0 and s.count(PROMOTER) == 1
plus1 = i + len(PROMOTER)
bnt = s[plus1:]                                  # +1 .. end of the record (ends with an A32 stretch; the circular wrap-around is not applied)
assert len(bnt) > 4000 and bnt.endswith("A" * 30)
cases.append(("bnt162b2-transcript", "NCBI OR134577.1 (BNT162b2 expression vector), +1 .. record end (5'UTR, S-protein CDS, 3'UTR, A32)", bnt))
t7 = fasta("NC_001604.1")
cases.append(("t7-tphi-50nt", "NCBI NC_001604.1 24161..24210 (T7 terminator Tphi, 50 nt ending at its last RNA nucleotide)", t7[24160:24210]))
assert t7[24160:24210] == "AACTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG"

# ---- designed cases (expected values derived by hand in the Evidence file) --------------------------------------------
rng = random.Random(32)
stem40 = "".join(rng.choice("GC") if k % 2 else rng.choice("AU") for k in range(40))
rc = {"A": "U", "U": "A", "G": "C", "C": "G"}
stem40_rc = "".join(rc[c] for c in reversed(stem40))
cases.append(("hairpin-stem40-loopGAAA", "designed: 40-bp perfect stem (seed 32) + GAAA loop", stem40 + "GAAA" + stem40_rc))
cases.append(("poly-A-100", "designed: A100 (no pairing possible, A-A)", "A" * 100))
cases.append(("poly-U-30", "designed: U30", "U" * 30))
cases.append(("three-prime-hairpin-GCCC-AAAA-GGGC", "designed: A16 + GCCC AAAA GGGC; stem GCCC/GGGC ends at the last nucleotide", "A" * 16 + "GCCCAAAAGGGC"))
cases.append(("panhandle-blunt", "designed: GGGCGC + A24 + GCGCCC (5' end pairs the 3' end, blunt)", "GGGCGC" + "A" * 24 + "GCGCCC"))
cases.append(("panhandle-3p-overhang2", "designed: GGGCGC + A24 + GCGCCC + AA (3' overhang 2 nt at the 5'-end pair)", "GGGCGC" + "A" * 24 + "GCGCCC" + "AA"))
cases.append(("rna40-ref", "Heil 2004 RNA40 (HIV-1 U5 nt 108-127)", RNA40))
cases.append(("hornung9-in-context", "designed: A10 + GUCCUUCAA + A10", "A" * 10 + "GUCCUUCAA" + "A" * 10))
cases.append(("ugugu-overlap", "designed: UGUGUGU (overlapping UGUGU at 0 and 2; UGU at 0,2,4)", "UGUGUGU"))
cases.append(("cpg-krieg", "designed: AACGUUGACGUCAACGCC (3 CG; RRCGYY hexamers AACGTT@0, GACGTC@6, AACGCC@12)", "AACGUUGACGUCAACGCC"))

for rid, src, rna in cases:
    rows.append(motif_row(rid, src, rna))
    rows.append(fold_row(rid, src, rna))
    rows.append(cpg_row(rid, src, rna))

# ---- assertions for the hand-derived expectations ---------------------------------------------------------------------
F = {r["id"]: r for r in rows if r["kind"] == "fold"}
M = {r["id"]: r for r in rows if r["kind"] == "motif"}
assert F["poly-A-100"]["longestHelix"] == 0
assert F["hairpin-stem40-loopGAAA"]["longestHelix"] >= 40 and F["hairpin-stem40-loopGAAA"]["structure"].startswith("(" * 40)
assert F["three-prime-hairpin-GCCC-AAAA-GGGC"]["threePrimeHelix"] == 4, F["three-prime-hairpin-GCCC-AAAA-GGGC"]
assert F["panhandle-blunt"]["fivePrimePartner"] == 35 and F["panhandle-blunt"]["fivePrimeOverhang3"] == 0
assert F["panhandle-3p-overhang2"]["fivePrimeOverhang3"] == 2
assert M["ugugu-overlap"]["hits"]["UGUGU"] == [0, 2] and M["ugugu-overlap"]["hits"]["UGU"] == [0, 2, 4]
assert M["hornung9-in-context"]["hits"]["GUCCUUCAA"] == [10]
assert M["rna40-ref"]["hits"][RNA40] == [0]
assert F["t7-tphi-50nt"]["longestHelix"] >= 15

OUT.parent.mkdir(parents=True, exist_ok=True)
with gzip.open(OUT, "wt", encoding="utf8") as f:
    for r in rows:
        f.write(json.dumps(r, sort_keys=True) + "\n")
print(len(rows), "rows ->", OUT, "ViennaRNA", RNA.__version__)
for r in rows:
    if r["kind"] == "fold":
        print(r["id"], r["length"], r["mfe"], "helix", r["longestHelix"], "3'", r["threePrimeHelix"], "5'", r["fivePrimePartner"], r["fivePrimeOverhang3"], "paired", r["pairedFraction"])

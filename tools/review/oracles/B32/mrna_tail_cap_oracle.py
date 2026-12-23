#!/usr/bin/env python3
"""MRNA-TAIL-CAP-001 oracle (independent of the C# code).

Computes, from OPENED sources only (see docs/Evidence/MRNA-TAIL-CAP-001-Evidence.md):
  1. Template geometry of the published BNT162b2 expression-vector records, fetched at run time from NCBI E-utilities
     (nuccore OR134577.1, PP544446.1): T7 class III promoter (TAATACGACTCACTATA, TriLink N-7113 insert / Sikorski 2020),
     the +1/+2 initiator, and the distance from +1 to the start codon. Cross-check: the BioNTech regulatory document
     (UK FOI 22-1116, 3.2.S.1.2) numbers the 5'-UTR "hAg-Kozak nucleotides 1 to 53", nucleotide 1 being the first
     nucleotide of the transcript (the document's total length 4269 includes the 'Cap-' token), so +1 .. ATG-1 must be 53 nt.
  2. The poly(A) tail of BNT162b2, A30 + linker GCAUAUGACU + A70, parsed at run time from the published reverse-engineering
     page (berthub.eu, quoting the WHO INN document) and checked against the linker in the BioNTech patent EP3167059B1
     text (data.epo.org), the 110-nt length (FOI document: nucleotides 4159..4268) and the Stanford/Fire-lab statement
     "A30(GCATATGACT)A70"; the template (bottom) strand is derived with Biopython (reverse_complement).
  3. The segmented-tail formats of Trepotec et al. 2019 (RNA 25:507): A120, 2x60 with the 6-nt NsiI-site spacer (site taken
     from Bio.Restriction, not typed), 3x40_6, and 2x60 with 1-nt spacers C/G/T.
  4. Rule tables of the Evidence file (start-compatibility, tail diagnostics) re-implemented in a few lines of Python as the
     reference for the expected issue-code sets of hand-written cases.
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz
Usage:  python3 -I tools/review/oracles/B32/mrna_tail_cap_oracle.py        (needs network: eutils.ncbi.nlm.nih.gov, berthub.eu,
        data.epo.org; client name Seqeron-review/1.0; Biopython >= 1.80)
"""
import gzip, json, re, sys, urllib.request
from pathlib import Path
from Bio import __version__ as BIOVER
from Bio.Restriction import NsiI
from Bio.Seq import Seq

UA = {"User-Agent": "Seqeron-review/1.0"}
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz"
PROMOTER = "TAATACGACTCACTATA"
EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
BERT = "https://berthub.eu/articles/posts/reverse-engineering-source-code-of-the-biontech-pfizer-vaccine/"
PATENT = "https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html"


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60).read().decode("utf8", "replace")


def fasta(acc):
    return "".join(l.strip() for l in get(EUT + acc).splitlines() if not l.startswith(">")).upper()


rows = []

# ---- 1. record geometry -------------------------------------------------------------------------------------------
for acc in ("OR134577.1", "PP544446.1"):
    s = fasta(acc)
    i = s.find(PROMOTER)
    assert i >= 0 and s.count(PROMOTER) == 1, acc
    plus1 = i + len(PROMOTER)                      # 0-based index of +1
    atg = s.find("ATG", plus1)
    utr = s[plus1:atg]
    assert len(utr) == 53, (acc, len(utr))         # FOI: hAg-Kozak nucleotides 1 to 53
    assert s[plus1:plus1 + 2] == "AG"
    excerpt = s[i:atg + 3]
    rows.append({"kind": "start", "id": f"record-{acc}", "source": f"NCBI nuccore {acc}; FOI 22-1116 3.2.S.1.2 (5'-UTR = nt 1..53)",
                 "template": excerpt, "analogue": "Bnt162b2Analogue", "promoterIndex": 0, "initiator": "AG",
                 "utrLength": len(utr), "compatible": True, "capType": "Cap1", "issues": []})

# ---- 2. BNT162b2 tail ---------------------------------------------------------------------------------------------
page = re.sub(r"\s+", "", re.sub(r"<[^>]+>", " ", get(BERT)))
m = re.search(r"UAGC(A{20,})GCAUAUGACU(A{20,})", page)
assert m, "tail not found on the reverse-engineering page"
a1, a2 = len(m.group(1)), len(m.group(2))
assert (a1, a2) == (30, 70), (a1, a2)
patent = get(PATENT)
assert "GCATATGACT" in patent and "2xG, 2xC, 3xT and 3xA" in re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", patent))
LINKER = "GCAUAUGACU"
assert LINKER == "GCATATGACT".replace("T", "U")


def tail_row(rid, source, segs, spacers):
    rna = ""
    for k, n in enumerate(segs):
        rna += "A" * n
        if k < len(spacers):
            rna += spacers[k]
    dna = rna.replace("U", "T")
    tmpl = str(Seq(dna).reverse_complement())
    assert tmpl == str(Seq(rna).back_transcribe().reverse_complement())
    return {"kind": "tail_build", "id": rid, "source": source, "segments": segs, "spacers": spacers,
            "rna": rna, "length": len(rna), "codingStrandDna": dna, "templateStrandDna": tmpl}


rows.append(tail_row("bnt162b2-A30L70", "BNT162b2: WHO INN via berthub.eu; patent EP3167059B1 [0166]; FOI 22-1116 nt 4159..4268 = 110", [30, 70], [LINKER]))
assert rows[-1]["length"] == 110 == 4268 - 4159 + 1
# ---- 3. Trepotec 2019 formats ------------------------------------------------------------------------------------
nsi = str(NsiI.site).replace("T", "U")            # Bio.Restriction: ATGCAT
assert len(nsi) == 6
rows.append(tail_row("trepotec-A120", "Trepotec 2019 poly(A)120", [120], []))
rows.append(tail_row("trepotec-2x60_6", "Trepotec 2019 poly(A)2x60_6 (NsiI spacer)", [60, 60], [nsi]))
rows.append(tail_row("trepotec-3x40_6", "Trepotec 2019 poly(A)3x40_6 (NsiI spacers)", [40, 40, 40], [nsi, nsi]))
for sp in "CGU":
    rows.append(tail_row(f"trepotec-2x60_1{sp}", "Trepotec 2019 poly(A)2x60 with 1-nt spacer", [60, 60], [sp]))

# ---- 4. rule re-implementation ------------------------------------------------------------------------------------
ANALOGUES = {  # key: (capType, requiredInitiator, firstNucleotide)
    "Arca": ("Cap0", "G", None),
    "CleanCapAG": ("Cap1", "AG", "A"),
    "CleanCapAG3OMe": ("Cap1", "AG", "A"),
    "Bnt162b2Analogue": ("Cap1", "AG", "A"),
    "TrinucleotideGG": ("Cap1", "GG", "G"),
    "TrinucleotideUG": ("Cap1", "TG", "T"),
    "TrinucleotideCG": ("Cap1", "CG", "C"),
}


def start_case(rid, template, analogue):
    t = template.upper()
    i = t.find(PROMOTER)
    exp = {"kind": "start", "id": rid, "source": "hand case (Evidence S-table)", "template": template, "analogue": analogue}
    if i < 0:
        exp.update(promoterIndex=-1, initiator="", compatible=False, capType=ANALOGUES[analogue][0] if analogue else "None", issues=["NO_T7_PROMOTER"])
        return exp
    after = t[i + len(PROMOTER):]
    issues = []
    init = after[:2]
    if len(init) < 2:
        issues.append("START_TOO_SHORT")
    else:
        if analogue:
            ctype, req, first = ANALOGUES[analogue]
            if init[:len(req)] != req:
                issues.append("INITIATOR_MISMATCH")
            if first in ("C", "T"):
                issues.append("LOW_CAPPING_PYRIMIDINE_FIRST")
        else:
            if init[0] in "CT":
                issues.append("START_NOT_PURINE")
            if init == "AG":
                issues.append("START_AG_WITHOUT_AG_CAP")
        if after[:3] == "GGG":
            issues.append("START_GGG_SLIPPAGE")
    errors = {"NO_T7_PROMOTER", "START_TOO_SHORT", "INITIATOR_MISMATCH"}
    exp.update(promoterIndex=i, initiator=init, compatible=not (set(issues) & errors),
               capType=ANALOGUES[analogue][0] if analogue else "None", issues=sorted(issues))
    return exp


P = PROMOTER
for rid, tpl, an in [
    ("s1-AG-cleancap", P + "AGGCCACC", "CleanCapAG"),
    ("s2-GG-cleancap", P + "GGGCCACC", "CleanCapAG"),
    ("s3-GGG-arca", P + "GGGCCACC", "Arca"),
    ("s4-AG-arca", P + "AGGCCACC", "Arca"),
    ("s5-GGG-uncapped", P + "GGGCCACC", None),
    ("s6-CGG-uncapped", P + "CGGCCACC", None),
    ("s7-AGG-uncapped", P + "AGGCCACC", None),
    ("s8-UG-trinucleotide", P + "TGGCCACC", "TrinucleotideUG"),
    ("s9-no-promoter", "GGGAGACCCAAGCTGGCTAGC", "CleanCapAG"),
    ("s10-too-short", P + "A", "CleanCapAG"),
    ("s11-lowercase", P.lower() + "aggccacc", "CleanCapAG3OMe"),
    ("s12-GGA-arca", P + "GGACCACC", "Arca"),
    ("s13-GG-trinucleotide", P + "GGACCACC", "TrinucleotideGG"),
    ("s14-promoter-not-first", "CCCC" + P + "AGGAAA", "CleanCapAG"),
]:
    rows.append(start_case(rid, tpl, an))


def tail_analyze(rid, tail):
    t = tail.upper().replace("T", "U")
    exp = {"kind": "tail_analyze", "id": rid, "source": "hand case (Evidence T-table)", "tail": tail}
    if not t:
        exp.update(length=0, issues=["EMPTY_TAIL"]); return exp
    if set(t) - set("ACGU"):
        exp.update(length=len(t), issues=["INVALID_CHARACTER"]); return exp
    # element = maximal stretch that starts and ends with a non-A and contains no run of >=4 A (patent EP3167059 [0026]: "not more than 3 consecutive A")
    runs = [(m.start(), len(m.group())) for m in re.finditer("A+", t)]
    elems = [(m.start() + 1, len(m.group()), m.group()) for m in re.finditer("[^A](?:A{0,3}[^A])*", t)]
    longest = max((n for _, n in runs), default=0)
    issues = set()
    if longest < 12: issues.add("LONGEST_A_RUN_BELOW_12")
    if longest > 70: issues.add("LONGEST_A_RUN_ABOVE_70")
    if t[-1] != "A": issues.add("MASKED_3_PRIME_END")
    if len(t) < 120: issues.add("LENGTH_BELOW_120")
    for start, n, _ in elems:
        end = start + n - 1
        if start < 21 or end > 80: issues.add("NON_A_ELEMENT_OUTSIDE_21_80")
        before = len(t[:start - 1]) - len(t[:start - 1].rstrip("A"))
        after = len(t[end:]) - len(t[end:].lstrip("A"))
        if before < 20: issues.add("NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A")
        if after < 20: issues.add("NON_A_ELEMENT_FOLLOWED_BY_FEWER_THAN_20_A")
    exp.update(length=len(t), longestARun=longest, aRuns=[n for _, n in runs],
               nonAElements=[{"start": s, "length": n, "sequence": q} for s, n, q in elems],
               terminalA=t[-1] == "A", issues=sorted(issues))
    return exp


A = "A"
for rid, tl in [
    ("t1-bnt162b2", A * 30 + LINKER + A * 70),
    ("t2-A120", A * 120),
    ("t3-A64", A * 64),
    ("t4-A5", A * 5),
    ("t5-masked-end", A * 30 + LINKER + A * 70 + "GCUAGC"),
    ("t6-empty", ""),
    ("t7-invalid", A * 30 + "XYZ" + A * 70),
    ("t8-DNA-input", (A * 30 + LINKER + A * 70).replace("U", "T")),
    ("t9-early-linker", A * 10 + LINKER + A * 100),
    ("t10-late-linker", A * 85 + LINKER + A * 25),
    ("t11-A100", A * 100),
    ("t12-trepotec-2x60_6", A * 60 + nsi + A * 60),
    ("t13-short-after", A * 40 + LINKER + A * 10),
    ("t14-two-linkers", A * 30 + LINKER + A * 30 + LINKER + A * 30),
]:
    rows.append(tail_analyze(rid, tl))

OUT.parent.mkdir(parents=True, exist_ok=True)
with gzip.GzipFile(filename="", mode="wb", fileobj=open(OUT, "wb"), mtime=0) as f:
    for r in rows:
        f.write((json.dumps(r, sort_keys=True) + "\n").encode())
print(f"wrote {len(rows)} rows to {OUT} (Biopython {BIOVER}, NsiI site {NsiI.site})")

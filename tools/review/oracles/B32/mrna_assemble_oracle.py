#!/usr/bin/env python3
"""MRNA-ASSEMBLE-001 oracle (independent of the C# code; no Seqeron code is imported or called).

An independent Python / Biopython re-assembly and translation of worked mRNA constructs, written from the rules of
docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md (not from the C# implementation). It computes, from OPENED sources only:

  1. BNT162b2 reference construct. The WHO INN 11889 (tozinameran) document (mirror https://berthub.eu/articles/11889.doc,
     an OLE .doc; the printed sequence uses psi for U) is parsed at run time (psi -> T). The element table of the document
     (cap 1-2, 5'UTR 3-54, signal 55-102, S protein 103-3879 with stop codons 3874-3879, 3'UTR 3880-4174, poly(A) 4175-4284)
     is asserted; the CDS is translated with Biopython; the transcript (document positions 2..4284: position 1 is the cap
     m7G) is the reference for the assembled transcript. GenBank PP544446.1 (E-utilities FASTA) is the independent second
     record: T7 core + A + 5'UTR + CDS + 3'UTR is compared with the assembled template (Hamming distance and the position).
  2. Worked polyepitope constructs (Schubert and Kohlbacher 2016 Dataset A with spacers HDH / HH; 27-mer cassettes from
     UniProt P06725 / P03485 joined by a 10-residue Gly/Ser linker, SEC + MITD printed in the Methods of Nature 2026,
     doi:10.1038/s41586-025-10004-2, fetched and regex-checked at run time). The codon sequence is an ARBITRARY deterministic
     back-translation (the alphabetically first codon of Bio.Data.CodonTable standard table); it is a test input, not a design
     claim. Everything else is computed: planned protein, transcript, template, element offsets, Biopython round-trip
     translation (translate(), to_stop, cds=True), Bio.Restriction site counts (linear search), BspQI run-off geometry
     (run-off end = top cut - ovhg), start-context scan, GC windows, uridine count, junction k-mers.
  3. Negative controls with Biopython error messages recorded verbatim.

Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
Usage:  python3 -I tools/review/oracles/B32/mrna_assemble_oracle.py [--cache DIR] [--out PATH]
        (network: berthub.eu, eutils.ncbi.nlm.nih.gov, rest.uniprot.org, www.nature.com; client name Seqeron-review/1.0;
         Biopython >= 1.89). Fully deterministic: no random numbers, no clock.
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import urllib.request

import Bio
from Bio.Data import CodonTable
from Bio.Restriction import BspQI, SapI
from Bio.Restriction import AllEnzymes
from Bio.Seq import Seq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
DEFAULT_OUT = os.path.join(ROOT, "tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz")
UA = {"User-Agent": "Seqeron-review/1.0"}
URL_WHO = "https://berthub.eu/articles/11889.doc"
URL_NUC = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id="
URL_UNIPROT = "https://rest.uniprot.org/uniprotkb/{}.txt"
URL_NATURE = "https://www.nature.com/articles/s41586-025-10004-2"

T7 = "TAATACGACTCACTATA"                      # 17 nt, TriLink N-7113 / Sikorski 2020 (MRNA-TAIL-CAP-001 Evidence S1)
LIN_SPACER = "C"                              # one non-A nucleotide between poly(A) and the reverse BspQI/SapI site (MRNA-IVT-001 row T1)
GS_LINKER = "GGGGSGGGGS"                      # (GGGGS)2: Chen 2013 flexible class; 30 nt as in Nature 2026 Methods (sequence itself ASSUMPTION)
LINKER_BNT = "GCATATGACT"                     # BNT162b2 poly(A) linker (WHO INN 11889; EP 3 167 059 B1)
ENZYMES = ["EcoRI", "XhoI", "NheI", "SpeI", "BsaI", "BspQI", "SapI", "HindIII", "KpnI", "NotI", "BamHI", "SmaI", "NsiI", "BsmBI"]
ENZ = {e.__name__: e for e in AllEnzymes}


def get(url, cache, name, binary=False):
    path = os.path.join(cache, name)
    if not os.path.exists(path):
        data = urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()
        with open(path, "wb") as fh:
            fh.write(data)
    with open(path, "rb") as fh:
        raw = fh.read()
    return raw if binary else raw.decode("utf8", "replace")


def fasta(text):
    return "".join(l.strip() for l in text.splitlines() if not l.startswith(">")).upper()


def uniprot_seq(text):
    i = text.index("\nSQ ")
    return "".join(c for c in text[i:].split("//")[0].split("\n", 2)[2] if c.isalpha())


def rc(s):
    return str(Seq(s).reverse_complement())


def sha(s):
    return hashlib.sha256(s.encode()).hexdigest()


def gc(s):
    return sum(c in "GC" for c in s) / len(s)


def gc_windows(s, w):
    vals = [gc(s[i:i + w]) for i in range(len(s) - w + 1)]
    return min(vals), max(vals)


# ---------------------------------------------------------------- arbitrary deterministic back-translation (test input)
def back_translate(protein):
    table = CodonTable.unambiguous_dna_by_id[1].forward_table
    first = {}
    for codon in sorted(table):
        first.setdefault(table[codon], codon)
    return "".join(first[a] for a in protein)


def enzyme_counts(dna):
    """Both strands, linear molecule (Bio.Restriction search)."""
    return {n: len(ENZ[n].search(Seq(dna), linear=True)) for n in ENZYMES}


def junction_kmers(left, linker, right, k):
    whole = left + linker + right
    out = []
    for s in range(len(whole) - k + 1):
        if s + k <= len(left):
            continue                                    # entirely inside the left epitope
        if s >= len(left) + len(linker):
            continue                                    # entirely inside the right epitope
        out.append((s, whole[s:s + k]))
    return out


def start_leader(utr5_rna, required_initiator):
    """Rule R3 (Evidence): leader = the part of the required initiator not already provided by the 5'UTR start."""
    if utr5_rna.startswith(required_initiator):
        return ""
    if len(required_initiator) == 2 and utr5_rna.startswith(required_initiator[1]):
        return required_initiator[0]
    return required_initiator


def assemble(name, source, epitopes, linkers, signal, mitd, utr5_dna, utr3_dna, tail_rna, initiator, stops, cds_override=None):
    """Independent re-assembly following Evidence rules R1-R9. All sequences DNA spelling unless named *_rna."""
    payload = epitopes[0]
    spans = [(0, len(epitopes[0]))]
    lspans = []
    for i in range(1, len(epitopes)):
        lspans.append((len(payload), len(payload) + len(linkers[i - 1])))
        payload += linkers[i - 1]
        spans.append((len(payload), len(payload) + len(epitopes[i])))
        payload += epitopes[i]
    protein = signal + payload + mitd                  # R1: planned protein
    if not protein.startswith("M"):
        raise SystemExit("planned protein must start with Met")
    cds_body = cds_override if cds_override is not None else back_translate(protein)
    cds = cds_body + "".join(stops)
    leader = start_leader(utr5_dna.replace("T", "U"), initiator.replace("T", "U")).replace("U", "T")
    tail_dna = tail_rna.replace("U", "T")
    transcript = leader + utr5_dna + cds + utr3_dna + tail_dna
    offs = {}
    pos = 0
    for key, seg in (("leader", leader), ("utr5", utr5_dna), ("cds", cds), ("utr3", utr3_dna), ("polyA", tail_dna)):
        offs[key] = [pos, pos + len(seg)]
        pos += len(seg)
    tpl_site = rc(BspQI.site)
    template = T7 + transcript + LIN_SPACER + tpl_site
    poly_a_end = len(T7) + len(transcript)              # 0-based exclusive end of the poly(A) in the template
    # ---- round trip (Biopython)
    full = str(Seq(cds).translate())
    to_stop = str(Seq(cds).translate(to_stop=True))
    assert to_stop == protein, (name, "round trip")
    internal_stop = full.rstrip("*").count("*")
    # ---- linearisation (Biopython): unique site, run-off = top cut - ovhg
    lin = {}
    for enz in (BspQI, SapI):
        pos_list = enz.search(Seq(template), linear=True)
        assert len(pos_list) == 1, (name, enz, pos_list)
        top_cut = pos_list[0] - 1
        run_off = top_cut - enz.ovhg
        lin[enz.__name__] = {"sites": len(pos_list), "topCut": top_cut, "ovhg": enz.ovhg, "runOffEnd": run_off,
                             "extraBases": run_off - poly_a_end}
        assert run_off == poly_a_end, (name, enz, run_off, poly_a_end)
    # ---- start context: upstream ATG in leader + 5'UTR; Kozak positions around the CDS ATG
    pre = leader + utr5_dna
    kozak = (pre[-6:] + cds[:3] + cds[3:5]).replace("T", "U")
    # ---- junctions
    jk = {}
    for k in (8, 9, 10):
        rows = []
        for j in range(len(epitopes) - 1):
            for s, pep in junction_kmers(epitopes[j], linkers[j], epitopes[j + 1], k):
                # local window start -> position in the planned protein: epitope j starts at len(signal)+spans[j][0]
                glob = len(signal) + spans[j][0] + s
                inside = any(pep in e for e in epitopes)
                rows.append({"junction": j, "start": glob, "peptide": pep, "inPlannedEpitope": inside})
        jk[str(k)] = rows
    row = {
        "kind": "worked_example", "name": name, "source": source,
        "epitopes": epitopes, "linkers": linkers, "signal": signal, "mitd": mitd,
        "utr5": utr5_dna, "utr3": utr3_dna, "polyARna": tail_rna, "initiator": initiator, "stops": stops,
        "plannedProtein": protein, "plannedProteinLength": len(protein), "payload": payload,
        "epitopeSpansInProtein": [[len(signal) + a, len(signal) + b] for a, b in spans],
        "linkerSpansInProtein": [[len(signal) + a, len(signal) + b] for a, b in lspans],
        "cdsBody": cds_body, "cds": cds, "cdsLength": len(cds), "leader": leader, "transcriptDna": transcript,
        "transcriptLength": len(transcript), "offsets": offs, "template": template, "templateLength": len(template),
        "t7": T7, "linearizationSpacer": LIN_SPACER, "polyAEndInTemplate": poly_a_end,
        "translateFull": full, "translateToStop": to_stop, "internalStops": internal_stop,
        "biopythonCdsCheck": str(Seq(cds).translate(cds=True)) if len(stops) == 1 else None,
        "linearization": lin, "t7Count": template.count(T7), "t7CountReverse": template.count(rc(T7)),
        "enzymeCountsInsert": enzyme_counts(transcript), "enzymeCountsTemplate": enzyme_counts(template),
        "upstreamAtgInLeaderAndUtr5": pre.count("ATG"), "kozakContext": kozak,
        "cdsGc": gc(cds), "cdsGcWindow50": list(gc_windows(cds, 50)), "cdsGcWindow100": list(gc_windows(cds, 100)),
        "transcriptGc": gc(transcript), "uridinesInTranscript": transcript.count("T"),
        "junctionKmers": jk,
        "sha256Cds": sha(cds), "sha256Transcript": sha(transcript),
    }
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default=os.path.join(os.environ.get("TMPDIR", "/tmp"), "mrna_assemble_oracle_cache"))
    ap.add_argument("--out", default=DEFAULT_OUT)
    args = ap.parse_args()
    os.makedirs(args.cache, exist_ok=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    rows = []

    # ---------------- 1. WHO INN 11889 -> BNT162b2 reference
    doc = get(URL_WHO, args.cache, "who11889.doc", binary=True).decode("utf-16le", "ignore")
    i = doc.index("Sequence / S")
    lines = [l for l in re.split(r"[\r\n]", doc[i:i + 12000]) if re.search(r"\s\d+\s*$", l)]
    who = "".join(re.sub(r"\s", "", re.match(r"^(.*?)\s+(\d+)\s*$", l).group(1)) for l in lines).replace("\u03a8", "T")
    assert len(who) == 4284 and set(who) <= set("ACGT"), len(who)
    for needle in ("5\u2019-UTR", "3-54", "55-102", "103-3879", "3874-3879", "3880-4174", "4175-4284"):
        assert needle in doc, needle
    utr5, sig_cds, cds_all, utr3, tail = who[2:54], who[54:102], who[54:3879], who[3879:4174], who[4174:4284]
    assert doc.count("30 adenosine residues") >= 1 and "10-nucleotide linker" in doc
    assert tail == "A" * 30 + LINKER_BNT + "A" * 70
    assert cds_all.endswith("TGATGA") and cds_all.startswith("ATG")
    prot = str(Seq(cds_all).translate())
    assert prot.endswith("**") and prot.count("*") == 2 and len(prot) - 2 == 1273
    protein = prot[:-2]
    assert protein[:16] == "MFVFLVLLPLVSSQCV"        # signal 55-102 = 48 nt = 16 codons
    assert str(Seq(sig_cds).translate()) == protein[:16]
    try:
        Seq(cds_all).translate(cds=True)
        two_stop_cds_error = None
    except Exception as e:                           # Biopython CDS definition: exactly one terminal stop
        two_stop_cds_error = f"{type(e).__name__}: {e}"
    assert str(Seq(cds_all[:-3]).translate(cds=True)) == protein
    transcript = who[1:]                              # position 1 is the cap m7G, not a transcribed nucleotide
    leader = start_leader(utr5.replace("T", "U"), "AG").replace("U", "T")
    assert leader == "A" and transcript == leader + utr5 + cds_all + utr3 + tail
    nuc = fasta(get(URL_NUC + "PP544446.1", args.cache, "PP544446.1.fa"))
    ex_start = nuc.find(T7)
    assert nuc.count(T7) == 1
    excerpt = nuc[ex_start: ex_start + len(T7) + len(leader) + len(utr5) + len(cds_all) + 290]
    mine = T7 + leader + utr5 + cds_all + utr3[:290]
    diffs = [(k, mine[k], excerpt[k]) for k in range(len(mine)) if mine[k] != excerpt[k]]
    rec_prot_diffs = []
    rec_cds = excerpt[len(T7) + 1 + 52: len(T7) + 1 + 52 + 3819]
    rec_aa = str(Seq(rec_cds).translate())
    rec_prot_diffs = [(k, protein[k], rec_aa[k]) for k in range(len(rec_aa)) if protein[k] != rec_aa[k]]
    transcript_u = transcript
    rows.append({
        "kind": "bnt162b2_reference",
        "source": "WHO INN 11889 (tozinameran) element table + sequence (mirror berthub.eu/articles/11889.doc, psi read as T); GenBank PP544446.1",
        "whoLength": len(who), "whoSha256": sha(who), "capNucleotideWhoPosition": 1, "leader": leader, "initiator": "AG",
        "utr5": utr5, "utr5WhoRange": [3, 54], "signalWhoRange": [55, 102], "cdsWhoRange": [55, 3879],
        "stopWhoRange": [3874, 3879], "utr3WhoRange": [3880, 4174], "polyAWhoRange": [4175, 4284],
        "cds": cds_all, "cdsLength": len(cds_all), "stops": "TGATGA", "utr3": utr3, "polyARna": tail.replace("T", "U"),
        "polyADna": tail, "tailLinker": LINKER_BNT, "protein": protein, "proteinLength": len(protein),
        "signalAminoAcids": protein[:16], "transcriptDna": transcript_u, "transcriptLength": len(transcript_u),
        "offsets": {"leader": [0, 1], "utr5": [1, 53], "cds": [53, 3878], "utr3": [3878, 4173], "polyA": [4173, 4283]},
        "biopythonCdsCheckTwoStops": two_stop_cds_error, "biopythonCdsCheckOneStop": "ok",
        "gcCds": gc(cds_all), "uridinesInTranscript": transcript_u.count("T"),
        "cdsGcWindow50": list(gc_windows(cds_all, 50)),
        "enzymeCountsUtr5": enzyme_counts(utr5), "enzymeCountsUtr3": enzyme_counts(utr3), "enzymeCountsCds": enzyme_counts(cds_all),
        "enzymeCountsTranscript": enzyme_counts(transcript_u),
        "xhoSiteInUtr3": [m.start() for m in re.finditer("CTCGAG", utr3)], "speSiteInUtr5": [m.start() for m in re.finditer("ACTAGT", utr5)],
        "recordAccession": "PP544446.1", "recordT7Index": ex_start, "recordExcerptLength": len(excerpt),
        "recordExcerpt": excerpt, "assembledVsRecordDiffs": [[k, a, b] for k, a, b in diffs],
        "recordProteinDiffs": [[k, a, b] for k, a, b in rec_prot_diffs],
    })

    # ---------------- 2. worked polyepitope examples
    html = get(URL_NATURE, args.cache, "tnbc.html")
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    sec = re.search(r"SEC, (M[A-Z]{20,40})\)", text).group(1)
    mitd = re.search(r"MITD, (I[A-Z]{40,70})\)", text).group(1)
    assert sec == "MRVMAPRTLILLLSGALALTETWAGS" and mitd == "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA"
    assert "glycine/serine linkers (30 bp long)" in text
    p00750 = uniprot_seq(get(URL_UNIPROT.format("P00750"), args.cache, "P00750.txt"))
    tpa = p00750[:22]
    assert tpa == "MDAMKRGLCCVLLLCGAVFVSP"
    pp65 = uniprot_seq(get(URL_UNIPROT.format("P06725"), args.cache, "P06725.txt"))
    m1 = uniprot_seq(get(URL_UNIPROT.format("P03485"), args.cache, "P03485.txt"))
    assert pp65[494:503] == "NLVPMVATV" and m1[57:66] == "GILGFVFTL"
    ep27 = [pp65[485:512], m1[48:75], pp65[119:146]]    # 1-based 486..512, 49..75, 120..146
    assert all(len(e) == 27 for e in ep27) and "NLVPMVATV" in ep27[0] and "GILGFVFTL" in ep27[1]
    bnt_utr5 = utr5
    bnt_utr3 = utr3
    # Dataset A: Schubert & Kohlbacher 2016 Fig. 2 legend (LINKER Evidence, Dataset A)
    rows.append(assemble("schubert_dataset_a_tpa_mitd", "Schubert & Kohlbacher 2016 Fig. 2 legend (epitopes, spacers); tPA UniProt P00750 1..22; MITD Nature 2026; BNT162b2 UTRs / tail (WHO INN 11889)",
                         ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"], ["HDH", "HH"], tpa, mitd, bnt_utr5, bnt_utr3,
                         (tail).replace("T", "U"), "AG", ["TGA"]))
    # 27-mer cassettes, SEC + MITD (Nature 2026 Methods), HBA1 UTRs (RefSeq NM_000558.5, MRNA-UTR-001 Evidence), ARCA (+1 = G), A120
    hba1_5 = "ACTCTTCTGGTCCCCACAGACTCAGAGAGAACCCACC"
    hba1_3 = "GCTGGAGCCTCGGTGGCCATGCTTCTTGCCCCTTGGGCCTCCCCCCAGCCCCTCCTCCCCTTCCTGCACCCGTACCCCCGTGGTCTTTGAATAAAGTCTGAGTGGGCGGCA"
    rows.append(assemble("cassette_27mers_sec_mitd_arca", "UniProt P06725 / P03485 27-mers; GS linker (Chen 2013, Nature 2026 30 nt); SEC + MITD Nature 2026; HBA1 UTRs RefSeq NM_000558.5; ARCA; A120",
                         ep27, [GS_LINKER, GS_LINKER], sec, mitd, hba1_5, hba1_3, "A" * 120, "G", ["TGA"]))
    rows.append(assemble("single_epitope_two_stops", "N = 1 edge case: one epitope, no linker, tPA + MITD, BNT162b2 UTRs, two stop codons (WHO 3874-3879 style)",
                         ["NLVPMVATV"], [], tpa, mitd, bnt_utr5, bnt_utr3, tail.replace("T", "U"), "AG", ["TGA", "TGA"]))
    # no spacer: the junction window e1|e2 equals the planned third epitope (hand case, Evidence R9)
    rows.append(assemble("no_spacer_junction_recreates_epitope", "Hand case: epitopes ACDEFGHIK / LMNPQRSTV / FGHIKLMNP without spacers (Schubert 2016: spacer length 0 is legal); window FGHIKLMNP spans junction 1",
                         ["ACDEFGHIK", "LMNPQRSTV", "FGHIKLMNP"], ["", ""], tpa, mitd, hba1_5, hba1_3, "A" * 120, "G", ["TGA"]))
    # BNT162b2 reproduction through the same assemble() rules, CDS supplied
    row = assemble("bnt162b2_supplied_cds", "WHO INN 11889 spike S protein (signal + S) with the published CDS supplied; elements as published",
                   [protein[16:]], [], protein[:16], "", bnt_utr5, bnt_utr3, tail.replace("T", "U"), "AG", ["TGA", "TGA"], cds_override=cds_all[:-6])
    assert row["transcriptDna"] == transcript_u, "re-assembly differs from the WHO sequence"
    rows.append(row)

    # ---------------- 3. negative controls, Biopython messages verbatim
    base_protein = "MKLVAAGGSKR"
    cds = back_translate(base_protein) + "TGA"
    neg = []

    def attempt(label, seq, **kw):
        try:
            return {"label": label, "cds": seq, "biopythonCds": str(Seq(seq).translate(cds=True)), "error": None,
                    "toStop": str(Seq(seq).translate(to_stop=True)), "full": str(Seq(seq).translate())}
        except Exception as e:
            return {"label": label, "cds": seq, "biopythonCds": None, "error": f"{type(e).__name__}: {e}",
                    "toStop": str(Seq(seq[: len(seq) // 3 * 3]).translate(to_stop=True)), "full": str(Seq(seq[: len(seq) // 3 * 3]).translate())}

    neg.append(attempt("valid", cds))
    syn = list(cds)
    syn[3:6] = list("AAG") if cds[3:6] != "AAG" else list("AAA")   # codon 2 (Lys) synonymous swap AAA<->AAG
    neg.append(attempt("synonymous_swap", "".join(syn)))
    nonsyn = cds[:3] + "GAA" + cds[6:]                 # codon 2: Lys -> Glu
    neg.append(attempt("nonsynonymous_codon2", nonsyn))
    neg.append(attempt("internal_stop_codon5", cds[:12] + "TAA" + cds[15:]))
    neg.append(attempt("no_start_GTG", "GTG" + cds[3:]))
    neg.append(attempt("start_TTG_biopython_accepts", "TTG" + cds[3:]))
    neg.append(attempt("frame_shift_delete_nt", cds[:7] + cds[8:]))
    neg.append(attempt("no_terminal_stop", cds[:-3]))
    rows.append({"kind": "negative_controls", "baseProtein": base_protein, "cases": neg,
                 "startCodonsTable1": list(CodonTable.unambiguous_dna_by_id[1].start_codons),
                 "stopCodonsTable1": list(CodonTable.unambiguous_dna_by_id[1].stop_codons)})

    # ---------------- 4. junction k-mer hand formula
    formula = []
    for le, ls, re_ in ((9, 3, 9), (9, 2, 9), (27, 10, 27), (9, 0, 9), (5, 3, 5), (3, 2, 3)):
        for k in (8, 9, 10, 11):
            left, linker, right = "A" * le, "G" * ls, "C" * re_
            n = len(junction_kmers(left, linker, right, k))
            total = max(0, le + ls + re_ - k + 1)
            inside_l = max(0, le - k + 1)
            inside_r = max(0, re_ - k + 1)
            assert n == total - inside_l - inside_r
            formula.append({"left": le, "linker": ls, "right": re_, "k": k, "count": n})
    rows.append({"kind": "junction_count_formula", "rule": "count = max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1)", "cases": formula})

    # ---------------- 5. restriction facts used by the TestSpec (Bio.Restriction recognition data)
    rows.append({"kind": "enzyme_sites", "biopython": Bio.__version__,
                 "enzymes": {n: {"site": str(ENZ[n].site), "elucidate": ENZ[n].elucidate(), "ovhg": ENZ[n].ovhg, "fst5": ENZ[n].fst5, "fst3": ENZ[n].fst3}
                             for n in ENZYMES}})

    with gzip.GzipFile(args.out, "wb", mtime=0) as fh:
        for r in rows:
            fh.write((json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n").encode())
    print(f"{len(rows)} rows -> {args.out}")


if __name__ == "__main__":
    main()

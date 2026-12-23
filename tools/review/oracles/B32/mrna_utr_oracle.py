#!/usr/bin/env python3
"""MRNA-UTR-001 oracle (independent of the C# code).

Computes the reference data for MrnaUtrDesign (5'UTR / 3'UTR design: published UTR library, Kozak context,
upstream-AUG / uORF scan, miRNA target-site screen of the UTRs, 5'UTR structure check):

  * element rows (sequences are NEVER typed in; each is cut out of an opened primary record at run time):
      - BNT162b2 (tozinameran) 5'UTR (positions 3-54) and 3'UTR (3880-4174): WHO INN document 11889 (.doc, converted with
        LibreOffice; "?" = N1-methyl-pseudouridine = U), cross-checked against GenBank PP544446.1 and PP544445.1;
      - mRNA-1273 5'UTR (3-58) and 3'UTR (3881-3996): Moderna 3.2.S.1.2 "Structure" (UK MHRA FOI release, pdftotext);
      - human HBA1 (NM_000558.5), HBA2 (NM_000517.6), HBB (NM_000518.5) 5'UTR / 3'UTR = the bases before / after the
        annotated CDS of the RefSeq record (NCBI efetch);
      - the AES and mtRNR1 segments of the BNT162b2 3'UTR located by local alignment against RefSeq AES NM_001130.6 and
        the human mitochondrial genome NC_012920.1 (identity, coordinates);
  * miRNA seeds: mature sequences hsa-miR-122-5p, hsa-miR-142-3p from the miRBase mature.fa download;
  * reference algorithms written from the published rules (not from the C# code):
      - upstream-AUG / uORF scan (Kozak 1987: any AUG before the CDS start; Johnstone 2016 EMBO J: uORF = AUG..stop closed
        before the CDS start, oORF = start upstream, stop downstream of the CDS AUG; Calvo 2009: out-of-frame);
      - Kozak context score: R at -3 / G at +4 rule (Kozak 1986/1987/1997 via Noderer 2014), GCCRCC-AUG-G consensus match
        count (Kozak 1987), Noderer 2014 motif RYMRMV-AUG-GC match count;
      - TargetScan site classes 8mer / 7mer-m8 / 7mer-A1 / 6mer (Bartel 2009) as plain string search on the UTR;
      - ViennaRNA 2.x RNA.fold MFE (default Turner 2004, 37 C, dangles 2) of the 5'UTR and of 5'UTR + first 30 CDS nt.

Nothing is read from the repository's C# code. Only small derived values are written.

Usage:  python3 -I mrna_utr_oracle.py <out.jsonl.gz> [<work-dir>]
        (needs network: eutils.ncbi.nlm.nih.gov, berthub.eu, assets.publishing.service.gov.uk, mirbase.org;
         LibreOffice (soffice) and pdftotext on PATH; biopython and ViennaRNA installed; client name Seqeron-review/1.0)
"""
import gzip, hashlib, json, os, re, subprocess, sys, time, urllib.request
import RNA
import Bio
from Bio import Align
from Bio.Seq import Seq

UA = {"User-Agent": "Seqeron-review/1.0"}
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
WHO_DOC = "https://berthub.eu/articles/11889.doc"
MODERNA_PDF = "https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf"
MIRBASE = "https://mirbase.org/download/mature.fa"


def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=180) as r:
                return r.read()
        except Exception:
            time.sleep(3 * (i + 1))
    raise SystemExit("fetch failed: " + url)


def efetch(acc, rettype="gb", extra=""):
    time.sleep(1)
    return get(f"{EU}?db=nuccore&id={acc}&rettype={rettype}&retmode=text{extra}").decode()


def gb_seq(t):
    return "".join(re.findall(r"[a-z]+", t.split("ORIGIN")[1])).upper()


def gb_cds(t):
    m = re.search(r"\n     CDS\s+(\d+)\.\.(\d+)", t)
    return int(m.group(1)), int(m.group(2))


def rna(s):
    return s.upper().replace("T", "U")


def dna(s):
    return s.upper().replace("U", "T")


# ---------------------------------------------------------------- reference algorithms (published rules)
STOPS = {"UAA", "UAG", "UGA"}


def scan_upstream_aug(utr5, cds):
    """Every AUG of the 5'UTR (Kozak 1987: any AUG before the CDS start) with its ORF.
    frame 0 = in frame with the CDS AUG; kind: 'uORF' (stop closed before the CDS AUG, Johnstone 2016),
    'oORF' (out-of-frame, stop downstream of the CDS AUG: overlapping), 'inframe_extension' (frame 0, no stop before the
    CDS AUG: N-terminal extension of the main protein)."""
    u, c = rna(utr5), rna(cds)
    full = u + c
    L = len(u)
    out = []
    for i in range(L - 2):
        if u[i:i + 3] != "AUG":
            continue
        frame = (L - i) % 3
        j = i
        stop_end = None
        while j + 3 <= len(full):
            if full[j:j + 3] in STOPS:
                stop_end = j + 3
                break
            j += 3
        if stop_end is not None and stop_end <= L:
            kind = "uORF"
        elif frame == 0:
            kind = "inframe_extension"
        else:
            kind = "oORF"
        out.append(dict(start=i, frame=frame, stop_end=stop_end, kind=kind,
                        length_nt=None if stop_end is None else stop_end - i,
                        context=kozak_context(full, i)))
    return out


def iupac_match(base, code):
    tab = {"R": "AG", "Y": "CU", "M": "AC", "V": "ACG", "G": "G", "C": "C", "A": "A", "U": "U"}
    return base in tab[code]


def kozak_context(full_rna, aug):
    """-6..-1 + AUG + +4,+5 (None where the sequence ends)."""
    up = full_rna[max(0, aug - 6):aug]
    up = "-" * (6 - len(up)) + up
    dn = full_rna[aug + 3:aug + 5]
    return up + "AUG" + dn


def kozak_score(full_rna, aug):
    """Rule-of-thumb class (R at -3 and G at +4: strong; one of them: adequate; none: weak) and two published motif
    match counts. -3 = base 3 before the A of AUG; +4 = base after the G of AUG."""
    s = rna(full_rna)
    m3 = s[aug - 3] if aug >= 3 else None
    p4 = s[aug + 3] if aug + 3 < len(s) else None
    r3 = m3 in ("A", "G") if m3 else False
    g4 = p4 == "G"
    cls = "strong" if (r3 and g4) else ("adequate" if (r3 or g4) else "weak")
    # Kozak 1987 GCC RCC AUG G : positions -6..-1 = G C C R C C, +4 = G
    kz = "GCCRCC"
    kcount = 0
    for k, code in enumerate(kz):
        pos = aug - 6 + k
        if pos >= 0 and iupac_match(s[pos], code):
            kcount += 1
    if p4 == "G":
        kcount += 1
    # Noderer 2014 motif RYMRMV AUG GC : positions -6..-1 = R Y M R M V, +4 = G, +5 = C
    nm = "RYMRMV"
    ncount = 0
    for k, code in enumerate(nm):
        pos = aug - 6 + k
        if pos >= 0 and iupac_match(s[pos], code):
            ncount += 1
    if p4 == "G":
        ncount += 1
    if aug + 4 < len(s) and s[aug + 4] == "C":
        ncount += 1
    return dict(cls=cls, minus3=m3, plus4=p4, kozak_consensus_matches=kcount, noderer_matches=ncount)


def target_sites(utr, mirna):
    """TargetScan site classes (Bartel 2009) by plain string search; start = first target base of the site (the m8
    base for 8mer / 7mer-m8, the first seed-6mer base for 7mer-A1 / 6mer); the A1 base is the last base of an 8mer and
    of a 7mer-A1."""
    t = rna(utr)
    mi = rna(mirna)

    def rc(x):
        return x[::-1].translate(str.maketrans("ACGU", "UGCA"))
    core6 = rc(mi[1:7])          # miRNA nt 2-7
    m8 = rc(mi[7])               # target base opposite nt 8 (just 5' of the core)
    sites = []
    for i in range(len(t) - 5):
        if t[i:i + 6] != core6:
            continue
        hasm8 = i > 0 and t[i - 1] == m8
        hasa1 = i + 6 < len(t) and t[i + 6] == "A"
        if hasm8 and hasa1:
            sites.append(dict(type="8mer", start=i - 1, end=i + 6))
        elif hasm8:
            sites.append(dict(type="7mer-m8", start=i - 1, end=i + 5))
        elif hasa1:
            sites.append(dict(type="7mer-A1", start=i, end=i + 6))
        else:
            sites.append(dict(type="6mer", start=i, end=i + 5))
    return sites


def fold(seq):
    s, e = RNA.fold(rna(seq))
    return s, round(e, 2)


def local_align(q, ref):
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.match_score, al.mismatch_score, al.open_gap_score, al.extend_gap_score = 2, -3, -5, -2
    a = al.align(q, ref)[0]
    (qs, qe), (rs, re_) = a.aligned[0][0], a.aligned[1][0]
    blocks = list(zip(a.aligned[0], a.aligned[1]))
    ident = sum(1 for (b0, b1) in blocks for k in range(b0[1] - b0[0]) if q[b0[0] + k] == ref[b1[0] + k])
    aligned_len = sum(b0[1] - b0[0] for b0, _ in blocks)
    return dict(q_start=int(blocks[0][0][0]), q_end=int(blocks[-1][0][1]), r_start=int(blocks[0][1][0]),
                r_end=int(blocks[-1][1][1]), identities=int(ident), aligned_len=int(aligned_len), score=float(a.score),
                n_blocks=int(len(blocks)))


def main(out, work="."):
    os.makedirs(work, exist_ok=True)
    rows = []

    # ---- WHO document (BNT162b2)
    doc = os.path.join(work, "who_11889.doc")
    open(doc, "wb").write(get(WHO_DOC))
    subprocess.run(["soffice", "--headless", "--convert-to", "txt:Text", "--outdir", work, doc], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    txt = open(os.path.join(work, "who_11889.txt"), encoding="utf8", errors="replace").read()
    body = txt[txt.find("Sequence / S"):]
    seq = ""
    for line in body.split("\n"):
        m = re.match(r"^\s*([ACGU?\u03a8\s]+?)\s+(\d+)\s*$", line)
        if m:
            seq += re.sub(r"\s", "", m.group(1))
            assert len(seq) == int(m.group(2))
    bnt = seq.replace("?", "U").replace("\u03a8", "U")                  # "? = 1-methyl-3'-pseudouridylyl" (WHO legend)
    assert len(bnt) == 4284 and bnt[54:57] == "AUG" and bnt[3873:3879] == "UGAUGA"
    bnt5, bnt3 = dna(bnt[2:54]), dna(bnt[3879:4174])
    bnt_cds = dna(bnt[54:3873])
    polya = dna(bnt[4174:4284])
    rows.append(dict(kind="element", id="BNT162b2_5UTR", part="5UTR", source="WHO INN 11889 (tozinameran) positions 3-54",
                     seq=bnt5, length=len(bnt5), sha256_doc=hashlib.sha256(open(doc, "rb").read()).hexdigest()))
    rows.append(dict(kind="element", id="BNT162b2_3UTR", part="3UTR", source="WHO INN 11889 positions 3880-4174",
                     seq=bnt3, length=len(bnt3)))
    rows.append(dict(kind="fact", id="BNT162b2_polyA", seq_pattern="A30-GCATATGACT-A70",
                     ok=bool(re.fullmatch(r"A{30}GCATATGACTA{70}", polya)), length=len(polya)))

    # ---- GenBank cross-check of the BNT162b2 UTRs (two independent clone sequences)
    for acc in ("PP544446.1", "PP544445.1"):
        t = efetch(acc)
        s = gb_seq(t)
        c0, c1 = gb_cds(t)
        # gene feature of the 2P spike: take the CDS annotated "2P modified spike protein"
        m = re.search(r"CDS\s+(\d+)\.\.(\d+)\n\s+/gene=\"BNT162b2\"", t)
        c0, c1 = int(m.group(1)), int(m.group(2))
        t7 = s.find("TAATACGACTCACTATA")
        pl5 = s[t7 + 17 + 1:c0 - 1]               # after T7 TATA and the first transcribed A (WHO position 2)
        pl3 = s[c1 + 3:]                          # after the second stop codon TGA (WHO: stop codons 3874-3879)
        rows.append(dict(kind="crosscheck", id=acc, cds=[c0, c1], t7_promoter_start=t7 + 1,
                         utr5_equals_who=pl5 == bnt5, utr5_len=len(pl5),
                         utr3_prefix_len_equal=len(os.path.commonprefix([pl3, bnt3])),
                         utr3_record_len_after_second_stop=len(pl3),
                         utr3_prefix_equals_who=bnt3.startswith(pl3[:len(os.path.commonprefix([pl3, bnt3]))]),
                         second_stop=s[c1:c1 + 3]))

    # ---- Moderna mRNA-1273
    pdf = os.path.join(work, "moderna_foi.pdf")
    open(pdf, "wb").write(get(MODERNA_PDF))
    subprocess.run(["pdftotext", "-layout", pdf, os.path.join(work, "moderna_foi.txt")], check=True)
    mt = open(os.path.join(work, "moderna_foi.txt"), encoding="utf8").read()
    blk = mt[mt.find("5’ GpppG2’OMe") + len("5’ GpppG2’OMe"):mt.find("OH3’")]
    # the document prints the cap as GpppG2'OMe (positions 1-2: cap G, 2'-O-methyl G); everything after it is position 3 on
    mod = "GG" + re.sub(r"[^ACGU]", "", blk)
    assert len(mod) == 4101, len(mod)           # "mRNA Sequence Molecule Length 4,101 nucleotides"
    i_atg = mod.find("AUGUUCGUGUUCCUGGUG")
    mod5 = dna(mod[2:i_atg])                      # positions 3..(ORF start - 1)
    rows.append(dict(kind="fact", id="mRNA-1273_layout", printed_length=len(mod), orf_start_index0=i_atg,
                     doc_positions="5UTR 3-58; ORF 59-3880; 3UTR 3881-3996; polyA tail 3997-4101"))
    mod3 = dna(mod[3880:3996])                    # 1-based 3881..3996
    rows.append(dict(kind="element", id="mRNA-1273_5UTR", part="5UTR", source="Moderna 3.2.S.1.2 Table 1, positions 3-58",
                     seq=mod5, length=len(mod5)))
    rows.append(dict(kind="element", id="mRNA-1273_3UTR", part="3UTR", source="Moderna 3.2.S.1.2 Table 1, positions 3881-3996",
                     seq=mod3, length=len(mod3)))
    mod_cds = dna(mod[i_atg:i_atg + 60])

    # ---- RefSeq globin UTRs
    refs = {}
    for name, acc in (("HBA1", "NM_000558.5"), ("HBA2", "NM_000517.6"), ("HBB", "NM_000518.5")):
        t = efetch(acc)
        s = gb_seq(t)
        c0, c1 = gb_cds(t)
        refs[name] = (s, c0, c1)
        rows.append(dict(kind="element", id=f"{name}_5UTR", part="5UTR", source=f"RefSeq {acc} 1..{c0 - 1}",
                         seq=s[:c0 - 1], length=c0 - 1))
        rows.append(dict(kind="element", id=f"{name}_3UTR", part="3UTR", source=f"RefSeq {acc} {c1 + 1}..{len(s)}",
                         seq=s[c1:], length=len(s) - c1))

    # ---- AES / mtRNR1 segments of the BNT162b2 3'UTR
    aes_t = efetch("NM_001130.6")
    aes = gb_seq(aes_t)
    ac0, ac1 = gb_cds(aes_t)
    mt_reg = "".join(efetch("NC_012920.1", "fasta", "&seq_start=600&seq_stop=1700").split("\n")[1:])
    for nm, ref, off in (("AES", aes, 0), ("mtRNR1", mt_reg, 599)):
        a = local_align(bnt3, ref)
        rows.append(dict(kind="alignment", id=f"BNT162b2_3UTR_vs_{nm}", ref=("NM_001130.6" if nm == "AES" else "NC_012920.1"),
                         q_start=a["q_start"], q_end=a["q_end"], r_start=a["r_start"] + off, r_end=a["r_end"] + off,
                         identities=a["identities"], aligned_len=a["aligned_len"], n_blocks=a["n_blocks"],
                         ref_cds=[ac0, ac1] if nm == "AES" else None,
                         seq=bnt3[a["q_start"]:a["q_end"]]))
    # globin vs vaccine UTR
    a = local_align(bnt5, refs["HBA1"][0][:refs["HBA1"][1] - 1])
    rows.append(dict(kind="alignment", id="BNT162b2_5UTR_vs_HBA1_5UTR", ref="NM_000558.5", **{k: a[k] for k in
                     ("q_start", "q_end", "r_start", "r_end", "identities", "aligned_len", "n_blocks")}))
    a = local_align(mod3, refs["HBA1"][0][refs["HBA1"][2]:])
    rows.append(dict(kind="alignment", id="mRNA-1273_3UTR_vs_HBA1_3UTR", ref="NM_000558.5", **{k: a[k] for k in
                     ("q_start", "q_end", "r_start", "r_end", "identities", "aligned_len", "n_blocks")}))

    # ---- miRNAs (miRBase mature.fa)
    fa = get(MIRBASE).decode()
    mir = {}
    for nm in ("hsa-miR-122-5p", "hsa-miR-142-3p", "hsa-miR-142-5p", "hsa-miR-21-5p", "hsa-miR-34a-5p"):
        m = re.search(r">" + nm + r" (MIMAT\d+) [^\n]*\n([ACGU]+)", fa)
        mir[nm] = m.group(2)
        rows.append(dict(kind="mirna", name=nm, accession=m.group(1), seq=m.group(2)))

    # ---- scans of every library UTR
    lib5 = {r["id"]: r["seq"] for r in rows if r["kind"] == "element" and r["part"] == "5UTR"}
    lib3 = {r["id"]: r["seq"] for r in rows if r["kind"] == "element" and r["part"] == "3UTR"}
    cds_head = {"BNT162b2_5UTR": bnt_cds[:60], "mRNA-1273_5UTR": mod_cds}
    for k, (s, c0, c1) in refs.items():
        cds_head[f"{k}_5UTR"] = dna(s[c0 - 1:c0 - 1 + 60])
    for uid, u in lib5.items():
        c = cds_head[uid]
        scan = scan_upstream_aug(u, c)
        full = rna(u + c)
        kz = kozak_score(full, len(u))
        for st, label in ((fold(u), "5UTR"), (fold(u + c[:30]), "5UTR+30nt")):
            rows.append(dict(kind="structure", id=uid, window=label, dotbracket=st[0], mfe=st[1],
                             vienna=RNA.__version__))
        rows.append(dict(kind="utr5_scan", id=uid, cds_head=c, upstream_aug=scan, kozak=kz, length=len(u)))
    for uid, u in lib3.items():
        rows.append(dict(kind="utr3_aug", id=uid, aug_positions=[m.start() for m in re.finditer("(?=ATG)", u)], length=len(u)))
        for nm, mseq in mir.items():
            rows.append(dict(kind="mirna_sites", id=uid, mirna=nm, sites=target_sites(u, mseq), length=len(u)))

    # ---- hand-checkable synthetic cases (their expected values are written out in the Evidence file)
    syn = [
        ("S1_no_aug", "GCCGCCACC", "AUGGCUGAA"),
        ("S2_inframe_uorf_closed", "AAAUGGCCUAACC", "AUGGCUGAA"),     # AUG at 2: AUG GCC UAA closed upstream, frame (13-2)%3=2
        ("S3_oorf_overlap", "AAUGCCCACC", "AUGGCUGAA"),               # AUG at 1 frame (10-1)%3=0 -> in-frame extension if no stop
        ("S4_outofframe_oorf", "AAAUGCCACC", "AUGGCUGAAUAA"),
        ("S5_two_uaug", "AUGAAAUGUAAGCC", "AUGGCUGAA"),
    ]
    for name, u, c in syn:
        rows.append(dict(kind="synthetic_scan", id=name, utr5=u, cds=c, upstream_aug=scan_upstream_aug(u, c)))
    kz_cases = ["GCCACCAUGG", "GCCGCCACCAUGG", "AUUUUUAUGU", "GCCGCCGCCAUGG", "UUUGUUAUGC", "ACCAUGG", "CCAUGG", "AAAAAAAUGA"]
    for s in kz_cases:
        a = s.find("AUG")
        rows.append(dict(kind="kozak_case", seq=s, aug=a, **kozak_score(s, a)))
    # perfectly complementary target sites (the Jain 2018 / Brown 2006 design): reverse complement of the whole miRNA
    for nm, mseq in mir.items():
        rc = mseq[::-1].translate(str.maketrans("ACGU", "UGCA"))
        flank = "GCGCGC" + rc + "CGCGCG"
        rows.append(dict(kind="mirna_design", mirna=nm, utr=dna(flank), sites=target_sites(flank, mseq)))

    rows.append(dict(kind="meta", vienna=RNA.__version__, biopython=Bio.__version__, python=sys.version.split()[0],
                     client="Seqeron-review/1.0"))
    with gzip.open(out, "wt", encoding="utf8", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")
    print(len(rows), "rows ->", out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else ".")

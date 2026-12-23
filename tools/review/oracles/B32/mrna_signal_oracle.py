#!/usr/bin/env python3
"""MRNA-SIGNAL-001 oracle (independent of the C# code).

Computes the reference data for MrnaSignal (signal-peptide / MHC-class-I trafficking-domain insertion):

  * element rows: the published amino-acid sequences of the signal peptides and of the MITD (as printed in the
    publications, see docs/Evidence/MRNA-SIGNAL-001-Evidence.md), each re-derived from a primary database record
    fetched at run time: UniProt REST (tPA P00750 1..22, mouse Ig kappa V region P01661 1..20, HLA-C P10321,
    HLA-B P01889, pp65 P06725, influenza M1 P03485) and the IPD-IMGT/HLA protein FASTA (hla_prot.fasta, GitHub
    ANHIG/IMGTHLA Latest) for the alleles that carry the published SEC (residues 1..24) and MITD (residues 308..362);
  * the pSecTag2 Ig kappa leader nucleotide sequence (Thermo Fisher manual) translated with Biopython;
  * construct rows: signal + epitope string + MITD assembled by plain string concatenation (the definition of the
    fusion in Kreiter 2008 / Nature 2025 Methods), with the expected offsets.

Nothing is read from the repository's C# code. Only small derived values are written; hla_prot.fasta (15 MB) is
fetched, searched, and only its SHA-256 and the hit counts are stored.

Usage:  python3 -I mrna_signal_oracle.py <out.jsonl.gz> [<work-dir>]
        (needs network: rest.uniprot.org, raw.githubusercontent.com; biopython installed; client name Seqeron-review/1.0)
"""
import gzip, hashlib, json, os, re, sys, urllib.request
from Bio.Seq import Seq

UA = {"User-Agent": "Seqeron-review/1.0"}
# Published strings, transcribed from the opened source (Nature 2026;10.1038/s41586-025-10004-2, Methods, ref. 10 = Kreiter 2008).
SEC = "MRVMAPRTLILLLSGALALTETWAGS"
MITD = "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA"
# pSecTag2/Hygro manual (Thermo Fisher), Ig k-chain leader, bases 905-967, codons as printed.
PSECTAG2_NT = "ATGGAGACAGACACACTCCTGCTATGGGTACTGCTGCTCTGGGTTCCAGGTTCCACTGGTGAC"


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
        return r.read()


def uniprot(acc):
    txt = get(f"https://rest.uniprot.org/uniprotkb/{acc}.txt").decode()
    sq = re.sub(r"\s", "", txt.split("SQ   SEQUENCE")[1].split("\n", 1)[1].split("//")[0])
    ft = {}
    for m in re.finditer(r"^FT   (SIGNAL|TRANSMEM|TOPO_DOM)\s+(\d+)\.\.(\d+)", txt, re.M):
        ft.setdefault(m.group(1), []).append((int(m.group(2)), int(m.group(3))))
    ver = re.search(r"entry version (\d+)", txt).group(1)
    return sq, ft, ver


def main(out, work="."):
    rows = []
    tpa, ft, v = uniprot("P00750")
    rows.append(dict(kind="element", id="tPA", aa=tpa[:22], source="UniProt P00750 TPA_HUMAN", ft_signal=ft["SIGNAL"][0], entry_version=v,
                     residues="1..22"))
    igk, ft, v = uniprot("P01661")
    rows.append(dict(kind="element", id="IgKappa", aa=igk[:20], source="UniProt P01661 KV3A9_MOUSE", ft_signal=ft["SIGNAL"][0], entry_version=v,
                     residues="1..20"))
    psec = str(Seq(PSECTAG2_NT).translate())
    rows.append(dict(kind="element", id="IgKappaPSecTag2", aa=psec, source="pSecTag2/Hygro manual, nt 905-967, translated (Biopython)", nt=PSECTAG2_NT,
                     starts_with_uniprot_igk_signal=psec.startswith(igk[:20])))
    hlac, ftc, vc = uniprot("P10321")
    hlab, ftb, vb = uniprot("P01889")
    # IMGT/HLA scan
    raw = get("https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/hla_prot.fasta")
    recs, h, s = [], None, []
    for l in raw.decode().splitlines():
        if l.startswith(">"):
            if h: recs.append((h, "".join(s)))
            h, s = l, []
        else:
            s.append(l.strip())
    recs.append((h, "".join(s)))
    gene = lambda hd: re.search(r"HLA\d+ (\w+)\*", hd).group(1)
    sec_hits = [(hd, q) for hd, q in recs if q.startswith(SEC[:24])]
    mitd_hits = [(hd, q) for hd, q in recs if MITD in q]
    ex_c = next(q for hd, q in recs if " C*03:02:01 " in hd + " ")
    ex_b = next(q for hd, q in recs if " B*15:01:01:01 " in hd + " ")
    rows.append(dict(kind="element", id="SEC", aa=SEC, source="Nature 2026 s41586-025-10004-2 Methods (ref 10 = Kreiter 2008); IMGT/HLA", residues_first24="1..24",
                     imgt_first24_alleles=len(sec_hits), imgt_first24_loci=sorted({gene(hd) for hd, _ in sec_hits}),
                     c0302_first24_matches=ex_c[:24] == SEC[:24], tail_gs=SEC[24:],
                     uniprot_P10321_signal=ftc["SIGNAL"][0], diffs_vs_P10321=[(i + 1, a, b) for i, (a, b) in enumerate(zip(hlac[:24], SEC[:24])) if a != b],
                     imgt_ref_sha256=hashlib.sha256(raw).hexdigest()))
    p = ex_b.find(MITD)
    rows.append(dict(kind="element", id="MITD", aa=MITD, length=len(MITD), source="Nature 2026 s41586-025-10004-2 Methods (ref 10 = Kreiter 2008); IMGT/HLA B*15:01:01:01 (HLA00162)",
                     b1501_start=p + 1, b1501_end=p + len(MITD), b1501_len=len(ex_b), imgt_alleles=len(mitd_hits), imgt_loci=sorted({gene(hd) for hd, _ in mitd_hits}),
                     uniprot_P01889_transmem=ftb["TRANSMEM"][0], uniprot_P01889_topo=ftb["TOPO_DOM"],
                     diffs_vs_P01889=[(i + 1, a, b) for i, (a, b) in enumerate(zip(hlab[307:], MITD)) if a != b]))
    # epitopes (UniProt-verified)
    pp65, _, _ = uniprot("P06725"); m1, _, _ = uniprot("P03485")
    epis = {"NLVPMVATV": ("P06725", 495, 503, pp65), "GILGFVFTL": ("P03485", 58, 66, m1)}
    for e, (acc, a, b, sq) in epis.items():
        assert sq[a - 1:b] == e, (e, acc)
        rows.append(dict(kind="epitope", aa=e, source=f"UniProt {acc} {a}..{b}"))
    payload = "".join(epis)
    for sid, sig in (("SEC", SEC), ("tPA", tpa[:22]), ("IgKappa", igk[:20])):
        for mitd in (True, False):
            prot = sig + payload + (MITD if mitd else "")
            rows.append(dict(kind="construct", signal=sid, mitd=mitd, payload=payload, protein=prot, signal_length=len(sig), payload_start=len(sig) + 1,
                             mitd_start=(len(sig) + len(payload) + 1) if mitd else None, length=len(prot)))
    with gzip.open(out, "wt", newline="\n") as f:
        for r in rows: f.write(json.dumps(r, sort_keys=True) + "\n")
    print(f"{len(rows)} rows -> {out}")


if __name__ == "__main__":
    main(sys.argv[1], *(sys.argv[2:3] or ["."]))

#!/usr/bin/env python3
"""MRNA-LINKER-001 oracle (independent of the C# code).

Computes, from OPENED sources only:
  1. The pVACvector default spacer list, parsed at run time from the reference-implementation source
     (griffithlab/pVACtools, pvactools/lib/run_argument_parser.py, `--spacers` default), plus the
     junction-ordering rule documented in docs/pvacvector/run.rst ("None" = no spacer, tested in listed order).
  2. The published Schubert & Kohlbacher (2016) Genome Med 8:9 Fig. 2 design
     KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV: concatenated sequence, epitope/linker spans (0-based, end-exclusive),
     and the brute-force set of junction k-mers (k-mers of left+linker+right that are NOT fully inside one
     epitope) for k = 8, 9, 10, 11.
  3. Chen 2013 (Adv Drug Deliv Rev 65:1357) empirical linker families: (GGGGS)n and A(EAAAK)nA (n = 2..5, Arai 2001).
Usage: python3 -I tools/review/oracles/B32/mrna_linker_oracle.py [--offline]
Network: raw.githubusercontent.com (client name Seqeron-review/1.0). --offline uses the transcribed list.
"""
import json, re, sys, urllib.request

URL = "https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/run_argument_parser.py"
TRANSCRIBED = "None,AAY,HHHH,GGS,GPGPG,HHAA,AAL,HH,HHC,HHH,HHHD,HHL,HHHC"


def pvacvector_default():
    if "--offline" in sys.argv:
        return TRANSCRIBED.split(","), "transcribed"
    req = urllib.request.Request(URL, headers={"User-Agent": "Seqeron-review/1.0"})
    src = urllib.request.urlopen(req, timeout=30).read().decode()
    m = re.search(r"'--spacers'.*?default=\"([^\"]+)\"", src, re.S)
    return m.group(1).split(","), "fetched"


def join(epitopes, linkers):
    assert len(linkers) == len(epitopes) - 1
    seq, e_spans, l_spans = "", [], []
    for i, e in enumerate(epitopes):
        e_spans.append((len(seq), len(seq) + len(e))); seq += e
        if i < len(linkers):
            l = "" if linkers[i] == "None" else linkers[i]
            l_spans.append((len(seq), len(seq) + len(l))); seq += l
    return seq, e_spans, l_spans


def junction_kmers(left, linker, right, k):
    s = left + linker + right
    out = []
    for i in range(len(s) - k + 1):
        inside_l = i + k <= len(left)
        inside_r = i >= len(left) + len(linker)
        if not (inside_l or inside_r):
            out.append((i, s[i:i + k]))
    return out


def main():
    lst, how = pvacvector_default()
    eps = ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"]
    lk = ["HDH", "HH"]
    seq, es, ls = join(eps, lk)
    res = {
        "pvacvector_default_spacers": lst, "pvacvector_source": how,
        "schubert_fig2": {"epitopes": eps, "linkers": lk, "sequence": seq, "length": len(seq),
                          "epitope_spans": es, "linker_spans": ls,
                          "junction_kmers_first_junction": {str(k): junction_kmers(eps[0], lk[0], eps[1], k) for k in (8, 9, 10, 11)},
                          "junction_kmer_counts": {str(k): len(junction_kmers(eps[0], lk[0], eps[1], k)) for k in (8, 9, 10, 11)}},
        "no_linker_join": join(eps, ["None", "None"])[0],
        "gly_ser": {str(n): "GGGGS" * n for n in (1, 2, 3)},
        "rigid": {str(n): "A" + "EAAAK" * n + "A" for n in (2, 3, 4, 5)},
    }
    print(json.dumps(res, indent=1))


main()

"""MRNA-IVT-001 oracle: independent reference values for in-vitro-transcription template design.

Computes, independent of the C# code (no Seqeron code is imported or called):
  1. T7 promoter data from the NCBI RefSeq record NC_001604.1 (Enterobacteria phage T7, 39,937 bp; the record cites
     Dunn & Studier 1983 J Mol Biol 166:477): the -17..+6 window of every annotated "T7 promoter" feature, the column-wise
     consensus of those windows, and the T7 RNA polymerase terminator Tphi window (the feature marks the last RNA nucleotide).
  2. ViennaRNA minimum free energy / structure of the Tphi window and of controls (stem-loop without U tract etc.).
  3. Biopython Bio.Restriction site finding (linear and circular) for every enzyme of the repo's REBASE table
     (Resources/rebase_enzymes.tsv, read only, to take the enzyme names) on synthetic test templates, plus the run-off
     3' end of a plasmid linearised at each unique site: run-off end (0-based count of template bases copied) =
     (top-strand cut) - ovhg, with Biopython's ovhg convention (-4 for EcoRI 5' overhang, +4 for KpnI 3' overhang);
     "extra" = run-off end - poly(A) end, i.e. non-poly(A) bases appended to the RNA 3' end (negative = poly(A) truncated).

Usage (the NCBI efetch of NC_001604.1 is cached in --genome; Biopython 1.89, ViennaRNA 2.8.0):
  python -I tools/review/oracles/B32/mrna_ivt_template_oracle.py --out tests/Seqeron/Seqeron.Genomics.Tests/TestData/Biopython/mrna_ivt_template_oracle.jsonl.gz [--genome /path/NC_001604.1.gb]
Test templates use random.Random(20261223); the rows are fully self-contained (sequence + expected values).
"""
import argparse, gzip, hashlib, json, os, random, re, sys, urllib.request
from collections import Counter

import Bio
import RNA
from Bio import SeqIO
from Bio.Restriction import AllEnzymes
from Bio.Seq import Seq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
TSV = os.path.join(ROOT, "src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/Resources/rebase_enzymes.tsv")
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001604.1&rettype=gb&retmode=text"
GENOME_LEN = 39937


def load_genome(path):
    if not os.path.exists(path):
        req = urllib.request.Request(EFETCH, headers={"User-Agent": "Seqeron-review/1.0"})
        open(path, "wb").write(urllib.request.urlopen(req, timeout=60).read())
    rec = SeqIO.read(path, "genbank")
    assert len(rec.seq) == GENOME_LEN, len(rec.seq)
    return rec


def promoter_rows(rec):
    s = str(rec.seq).upper()
    rows = []
    for f in rec.features:
        note = " ".join(f.qualifiers.get("note", []))
        if f.type == "regulatory" and note.startswith("T7 promoter"):
            p = int(f.location.start)  # 0-based index of +1
            rows.append(dict(kind="t7_promoter_refseq", name=note.split()[-1], plus1_index0=p,
                             window_m17_p6=s[p - 17:p + 6], plus1=s[p]))
    return rows, s


def consensus(windows):
    return "".join(Counter(w[i] for w in windows).most_common(1)[0][0] for i in range(23))


def fold(dna):
    st, mfe = RNA.fold(dna.replace("T", "U"))
    return st, round(mfe, 2)


def rand(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def runs(seq, base, minlen):
    return [[m.start(), m.end()] for m in re.finditer(f"{base}{{{minlen},}}", seq)]


def analyse_template(name, seq, polya_end, enzymes, plus1=17):
    """Biopython site finding + run-off geometry for a plasmid (circular) and for the linear molecule."""
    s = Seq(seq)
    out = {}
    unique = []
    for e in enzymes:
        lin = e.search(s, linear=True)
        circ = e.search(s, linear=False)
        if not lin and not circ:
            continue
        out[e.__name__] = dict(linear=[int(x) for x in lin], circular=[int(x) for x in circ],
                               ovhg=int(e.ovhg), overhang="5'" if e.is_5overhang() else "3'" if e.is_3overhang() else "blunt")
        if len(circ) == 1:
            top_count = int(circ[0]) - 1  # Biopython: 1-based first base after the top-strand cut
            runoff = top_count - int(e.ovhg)
            recog = [m.start() for m in re.finditer(e.compsite.pattern, seq)]
            # Circular geometry (U8 F-IVT-1, hand derivation): the polymerase starts at +1 and runs around the circle, so both
            # the poly(A) end (1..L nt after +1) and the run-off end (0..L-1 nt after +1) are measured from +1 modulo L.
            n = len(seq)
            polya_from_plus1 = (polya_end - plus1 - 1) % n + 1
            runoff_from_plus1 = (runoff - plus1) % n
            unique.append(dict(enzyme=e.__name__, top_cut_count=top_count, runoff_end=runoff,
                               extra=runoff - polya_end, extra_from_plus1=runoff_from_plus1 - polya_from_plus1,
                               recognition_starts=recog))
    return out, unique


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--genome", default="NC_001604.1.gb")
    a = ap.parse_args()
    rec = load_genome(a.genome)
    prow, s = promoter_rows(rec)
    cons = consensus([r["window_m17_p6"] for r in prow])
    rows = [dict(kind="meta", biopython=Bio.__version__, viennarna=RNA.__version__, refseq="NC_001604.1",
                 genome_len=len(s), genome_sha256=hashlib.sha256(s.encode()).hexdigest(), n_promoters=len(prow),
                 consensus_m17_p6=cons, core_18mer=cons[:18])]
    rows += prow
    # Tphi terminator: feature position = last RNA nucleotide
    tphi_end = next(int(f.location.start) for f in rec.features if "Tphi" in " ".join(f.qualifiers.get("note", [])))
    win = s[tphi_end + 1 - 50:tphi_end + 1]
    stem, mfe = fold(win)
    rows.append(dict(kind="tphi_refseq", last_rna_nt_index0=tphi_end, window50=win, structure=stem, mfe=mfe,
                     u_runs=runs(win, "T", 4), last_nt=win[-1]))
    # terminator / homopolymer controls (ViennaRNA structure facts, A/C/U runs)
    hp = win[:44]  # stem-loop part without the U tract (first 44 nt of the window)
    controls = {
        "tphi_without_u_tract": hp + "CAGACA" + "G",   # hairpin kept, U6 replaced
        "tphi_hairpin_only": hp,
        "polyA40": "A" * 40, "polyC12": "C" * 12, "polyU8": "T" * 8, "polyG8": "G" * 8,
        "pth_motif_UUUUCUUG": "GCATGCATGC" + "TTTTCTTG" + "ACGTACGTAC",
    }
    for k, v in controls.items():
        st, m = fold(v)
        rows.append(dict(kind="termination_control", name=k, sequence=v, structure=st, mfe=m,
                         t_runs_ge4=runs(v, "T", 4), a_runs_ge4=runs(v, "A", 4), c_runs_ge4=runs(v, "C", 4), g_runs_ge4=runs(v, "G", 4)))
    # restriction templates
    names = [l.split("\t")[0] for l in open(TSV, encoding="utf8") if l.strip() and not l.startswith("#")]
    enzymes = sorted((e for e in AllEnzymes if e.__name__ in set(names)), key=lambda e: e.__name__)  # sorted: reproducible row order
    rng = random.Random(20261223)
    prom = cons  # 23-mer -17..+6 of the RefSeq phi10 promoter (+1 = G)
    utr, cds, tail = rand(rng, 40), "ATG" + rand(rng, 270), "A" * 40
    flank = rand(rng, 30)
    base = prom + utr + cds
    specs = {
        "T1_bspqi_reverse_after_polya": base + tail + "C" + "GAAGAGC" + flank,
        "T2_bspqi_site_inside_insert": prom + utr + cds[:120] + "GCTCTTC" + cds[120:] + tail + "C" + "GAAGAGC" + flank,
        "T3_bspqi_forward_after_polya": base + tail + "GCTCTTC" + flank,
        "T4_kpni_after_polya_3overhang": base + tail + "GGTACC" + flank,
        "T5_ecori_after_polya_5overhang": base + tail + "GAATTC" + flank,
        "T6_smai_after_polya_blunt": base + tail + "CCCGGG" + flank,
        "T7_ecori_inside_insert_plus_bspqi": prom + utr + cds[:150] + "GAATTC" + cds[150:] + tail + "C" + "GAAGAGC" + flank,
        "T8_sapi_bsai_spacers": base + tail + "C" + "GAAGAGC" + flank + "GGTCTC" + rand(rng, 5),
    }
    for nm, seq in specs.items():
        polya_end = seq.index(tail, len(prom + utr)) + len(tail)  # the first A40 run after the promoter/UTR/CDS start
        sites, unique = analyse_template(nm, seq, polya_end, enzymes, plus1=17)
        rows.append(dict(kind="restriction_template", name=nm, sequence=seq, length=len(seq),
                         promoter_start0=0, plus1_index0=17, polya_start0=polya_end - 40, polya_end0=polya_end,
                         sites=sites, unique_cutters_circular=unique))
    with gzip.open(a.out, "wt", encoding="utf8", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")
    print(f"wrote {len(rows)} rows, consensus {cons}")


if __name__ == "__main__":
    main()

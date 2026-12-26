#!/usr/bin/env python3
"""B09 WP114 (F491, audit R15-14) oracle of `blastp -comp_based_stats 0 / 1 / 2 / 3` of the installed BLAST+ 2.12.0 (makeblastdb + blastp -db, `-seg no -soft_masking false -evalue 10`, -outfmt 5 so that the bit score and E-value are the
printed `%g` strings): every HSP (coordinates, raw score, bit score, E-value, identities, positives, alignment length) of 320 generated protein pairs / small databases under each of the four modes.
The pairs are our own: related pairs with a mutated shared core (several mutation levels), composition-skewed pairs (the query, the subject or both drawn from a few over-represented residues, low-complexity-like biased
blocks), two-domain pairs (several HSPs of one subject), unrelated pairs and databases of 2 - 4 subjects, with BLOSUM62 gap costs of the NCBI table (11/1, 10/1, 9/1, 12/1, 13/1, 11/2, 10/2, 9/2, 8/2, 7/2, 6/2).
Writes two gzip TSV files next to OUT: `OUT` = HSP rows (pair, mode, subject, qstart, qend, sstart, send, score, bits, evalue, identities, positives, length) and `OUT` with `_pairs` before the extension
(pair, kind, gapopen, gapextend, query, subjects `id:sequence` joined by `,`).
The generator writes only into its own work directory; it REFUSES (SystemExit) an output path that is absolute, starts with `~` or has a `..` component.
Usage: python3 scripts/alignment/generate_blastp_cbs_oracle.py OUT.tsv.gz [pairs] [seed]      (needs BLAST+ 2.12.0; OUT is a relative path without `..`)"""
import gzip
import os
import random
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

AA = "ACDEFGHIKLMNPQRSTVWY"
GAPS = [(11, 1), (11, 1), (11, 1), (10, 1), (9, 1), (12, 1), (13, 1), (11, 2), (10, 2), (9, 2), (8, 2), (7, 2), (6, 2)]
MODES = [0, 1, 2, 3]


def rand(r, alpha, n, weights=None):
    return "".join(r.choices(alpha, weights=weights, k=n))


def mutate(r, s, p, alpha=AA, weights=None):
    out = []
    for c in s:
        x = r.random()
        if x < p * 0.8:
            out.append(r.choices(alpha, weights=weights)[0])
        elif x < p * 0.9:
            continue
        elif x < p:
            out.append(c + rand(r, alpha, r.randint(1, 3), weights))
        else:
            out.append(c)
    return "".join(out)


def skew(r):
    k = r.randint(3, 8)
    chosen = r.sample(AA, k)
    w = [r.choice([6, 10, 20]) if a in chosen else 1 for a in AA]
    return w


def make_pair(r, kind):
    wq = ws = None
    if kind in ("biasq", "biasboth", "lowc"):
        wq = skew(r)
    if kind in ("biass", "biasboth"):
        ws = wq if (kind == "biasboth" and r.random() < 0.5) else skew(r)
    if kind == "lowc":
        ws = wq
    core_w = wq if wq is not None else ws
    core = rand(r, AA, r.randint(35, 110), core_w)
    mut = r.choice([0.05, 0.15, 0.25, 0.4])
    q = rand(r, AA, r.randint(15, 120), wq) + core + rand(r, AA, r.randint(15, 120), wq)
    if kind == "twodomain":
        core2 = rand(r, AA, r.randint(30, 80))
        q = rand(r, AA, r.randint(10, 60)) + core + rand(r, AA, r.randint(20, 70)) + core2 + rand(r, AA, r.randint(10, 60))
        s = rand(r, AA, r.randint(10, 80)) + mutate(r, core, mut) + rand(r, AA, r.randint(20, 90)) + mutate(r, core2, mut) + rand(r, AA, r.randint(10, 80))
    elif kind == "lowc":
        s = rand(r, AA, r.randint(10, 80), ws) + mutate(r, core, mut, AA, ws) + rand(r, AA, r.randint(10, 150), ws)
    elif kind == "unrelated":
        q = rand(r, AA, r.randint(30, 200))
        s = rand(r, AA, r.randint(30, 250))
    else:
        s = rand(r, AA, r.randint(10, 150), ws) + mutate(r, core, mut) + rand(r, AA, r.randint(10, 150), ws)
    subjects = [s]
    if r.random() < 0.25:
        for _ in range(r.randint(1, 3)):
            subjects.append(rand(r, AA, r.randint(40, 250), r.choice([None, skew(r)])))
    return q, subjects


def blastp(d, q, subjects, mode, go, ge):
    with open(os.path.join(d, "q.fa"), "w") as f:
        f.write(">q\n" + q + "\n")
    with open(os.path.join(d, "db.fa"), "w") as f:
        for i, s in enumerate(subjects):
            f.write(">s%d\n%s\n" % (i + 1, s))
    subprocess.run(["makeblastdb", "-in", os.path.join(d, "db.fa"), "-dbtype", "prot", "-out", os.path.join(d, "db")], capture_output=True, check=True)
    out = subprocess.run(["blastp", "-query", os.path.join(d, "q.fa"), "-db", os.path.join(d, "db"), "-comp_based_stats", str(mode), "-seg", "no", "-soft_masking", "false",
                          "-evalue", "10", "-gapopen", str(go), "-gapextend", str(ge), "-outfmt", "5", "-num_threads", "1"], capture_output=True, text=True)
    if out.returncode != 0:
        return None
    root = ET.fromstring(out.stdout)
    rows = []
    for hit in root.iter("Hit"):
        sid = hit.findtext("Hit_def").split()[0] if hit.findtext("Hit_def") else hit.findtext("Hit_id")
        for h in hit.iter("Hsp"):
            rows.append([sid, h.findtext("Hsp_query-from"), h.findtext("Hsp_query-to"), h.findtext("Hsp_hit-from"), h.findtext("Hsp_hit-to"), h.findtext("Hsp_score"),
                         h.findtext("Hsp_bit-score"), h.findtext("Hsp_evalue"), h.findtext("Hsp_identity"), h.findtext("Hsp_positive"), h.findtext("Hsp_align-len")])
    return rows


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    out = sys.argv[1]
    if os.path.isabs(out) or ".." in out.replace("\\", "/").split("/") or out.startswith("~"):
        raise SystemExit("refused: the output path must be relative to the work directory (no absolute path, no .., no ~)")
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 320
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261216
    r = random.Random(seed)
    kinds = ["related", "related", "biasq", "biass", "biasboth", "lowc", "twodomain", "unrelated"]
    pairs, hsps = ["pair\tkind\tgapopen\tgapextend\tquery\tsubjects"], ["pair\tmode\tsubject\tqstart\tqend\tsstart\tsend\tscore\tbits\tevalue\tidentities\tpositives\tlength"]
    with tempfile.TemporaryDirectory() as d:
        for i in range(n):
            kind = kinds[i % len(kinds)]
            q, subjects = make_pair(r, kind)
            go, ge = r.choice(GAPS)
            pairs.append("\t".join([str(i), kind, str(go), str(ge), q, ",".join("s%d:%s" % (k + 1, s) for k, s in enumerate(subjects))]))
            for mode in MODES:
                rows = blastp(d, q, subjects, mode, go, ge)
                for row in rows or []:
                    hsps.append("\t".join([str(i), str(mode)] + row))
    base, ext = out.split(".", 1) if "." in os.path.basename(out) else (out, "")
    d_ = os.path.dirname(out)
    name = os.path.basename(out)
    stem, _, rest = name.partition(".")
    pairs_path = os.path.join(d_, stem + "_pairs." + rest) if rest else os.path.join(d_, stem + "_pairs")
    for path, lines in ((out, hsps), (pairs_path, pairs)):
        with open(path, "wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=9, mtime=0) as gz:
                gz.write(("\n".join(lines) + "\n").encode())
    print("pairs", n, "hsp rows", len(hsps) - 1, "->", out, pairs_path)


if __name__ == "__main__":
    main()

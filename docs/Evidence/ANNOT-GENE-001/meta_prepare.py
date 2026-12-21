"""Prepare the clean-room metagenomic benchmark (B11 F67): held-out contigs + RefSeq CDS truth.

usage: python3 -I meta_prepare.py GENOMES.tsv GENOME_DIR OUT_DIR
  GENOMES.tsv : role<TAB>query<TAB>accession<TAB>category<TAB>organism<TAB>ftp   (header line; role = train | heldout)
  GENOME_DIR  : <accession>_genomic.fna.gz and <accession>_genomic.gff.gz from NCBI RefSeq (public domain)
Writes OUT_DIR/heldout_contigs.fa (+ heldout_truth.tsv: contig, start, end, strand of every annotated CDS fully inside the
contig, 1-based inclusive) and OUT_DIR/contig_manifest.tsv. Sampling is deterministic (seed below).
"""
import sys, os, gzip, random, re, json, hashlib

SEED = 20261221
CLASSES = [(1000, 200), (3000, 67), (10000, 20), (50000, 4)]   # (contig length, contigs per genome): ~200 kb per class per genome
MAX_N_FRACTION = 0.05


def read_fasta(path):
    name, parts = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name is not None: yield name, "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None: yield name, "".join(parts).upper()


def read_cds(path):
    cds = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line[0] == "#": continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS": continue
            if "pseudo=true" in f[8] or "partial=true" in f[8]: continue
            cds.setdefault(f[0], []).append((int(f[3]), int(f[4]), f[6]))
    return cds


def main():
    tsv, gdir, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    rng = random.Random(SEED)
    rows = [l.rstrip("\n").split("\t") for l in open(tsv)][1:]
    fa = open(os.path.join(out, "heldout_contigs.fa"), "w")
    truth = open(os.path.join(out, "heldout_truth.tsv"), "w")
    man = open(os.path.join(out, "contig_manifest.tsv"), "w")
    truth.write("contig\tstart\tend\tstrand\n"); man.write("contig\taccession\torganism\trecord\tstart\tlength\tclass\tn_truth\n")
    for role, query, acc, cat, org, ftp in rows:
        if role != "heldout": continue
        recs = list(read_fasta(os.path.join(gdir, acc + "_genomic.fna.gz")))
        cds = read_cds(os.path.join(gdir, acc + "_genomic.gff.gz"))
        total = sum(len(s) for _, s in recs)
        for L, count in CLASSES:
            made = 0; tries = 0; used = {}
            while made < count and tries < count * 50:
                tries += 1
                r = rng.random() * total; acc_len = 0
                for name, s in recs:
                    if r < acc_len + len(s): break
                    acc_len += len(s)
                if len(s) < L: continue
                st = rng.randrange(0, len(s) - L + 1)
                if any(not (st + L <= a or st >= b) for a, b in used.get(name, [])): continue
                w = s[st:st + L]
                if w.count("N") > MAX_N_FRACTION * L: continue
                used.setdefault(name, []).append((st, st + L))
                cid = "%s_%d_%d" % (acc, L, made + 1)
                fa.write(">%s\n%s\n" % (cid, w))
                n_t = 0
                for a, b, strand in cds.get(name, []):
                    if a - 1 >= st and b <= st + L:
                        truth.write("%s\t%d\t%d\t%s\n" % (cid, a - st, b - st, strand)); n_t += 1
                man.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\n" % (cid, acc, org, name, st + 1, L, L, n_t))
                made += 1
    # whole replicons of the held-out genomes (every annotated CDS is "inside"): the genome-scale comparison
    wfa = open(os.path.join(out, "heldout_genomes.fa"), "w"); wtr = open(os.path.join(out, "heldout_genomes_truth.tsv"), "w"); wman = open(os.path.join(out, "genome_manifest.tsv"), "w")
    wtr.write("contig\tstart\tend\tstrand\n"); wman.write("contig\taccession\torganism\trecord\tstart\tlength\tclass\tn_truth\n")
    for role, query, acc, cat, org, ftp in rows:
        if role != "heldout": continue
        cds = read_cds(os.path.join(gdir, acc + "_genomic.gff.gz"))
        for name, s in read_fasta(os.path.join(gdir, acc + "_genomic.fna.gz")):
            if len(s) < 5000: continue
            cid = "%s_%s" % (acc, name)
            wfa.write(">%s\n%s\n" % (cid, s))
            for a, b, strand in cds.get(name, []): wtr.write("%s\t%d\t%d\t%s\n" % (cid, a, b, strand))
            wman.write("%s\t%s\t%s\t%s\t1\t%d\t0\t%d\n" % (cid, acc, org, name, len(s), len(cds.get(name, []))))
    for f in (fa, truth, man, wfa, wtr, wman): f.close()
    rep = {n: hashlib.sha256(open(os.path.join(out, n), "rb").read()).hexdigest() for n in ("heldout_contigs.fa", "heldout_truth.tsv", "contig_manifest.tsv", "heldout_genomes.fa", "heldout_genomes_truth.tsv", "genome_manifest.tsv")}
    rep["seed"] = SEED; rep["classes"] = CLASSES
    json.dump(rep, open(os.path.join(out, "prepare_report.json"), "w"), indent=1, sort_keys=True)
    print(json.dumps(rep, indent=1))


main()

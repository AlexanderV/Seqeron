"""Prepare clean-room CPAT training / held-out sets from GENCODE (open access) FASTA.

usage: python3 -I cpat_prepare.py pc_transcripts.fa.gz lncRNA_transcripts.fa.gz OUT_DIR

Rules (all constants below):
  * coding  = protein-coding transcripts whose annotated CDS (header 'CDS:a-b', 1-based inclusive) is complete:
              length % 3 == 0, first codon ATG, last codon TAA/TAG/TGA, no internal stop; one transcript per gene
              (the longest CDS; ties: lexicographically smallest transcript id);
  * noncoding = lncRNA transcripts, one per gene (the longest; ties: smallest transcript id);
  * sequences with characters other than A,C,G,T,N are dropped;
  * the training non-coding set is subsampled to the size of the training coding set (CPAT trains on equal class sizes):
    transcripts ordered by sha256(SPLIT_SALT + "nc:" + transcript id), the first N kept;
  * the gene -> split assignment is sha256(SPLIT_SALT + gene id without version) -> held-out when the first
    4 bytes (big-endian) % 5 == 0, so no gene (isoform family) appears in both sets.
Outputs: train_coding_mrna.fa, train_coding_cds.fa, train_noncoding.fa, test_coding_mrna.fa, test_noncoding.fa,
         prepare_report.json (counts, sha256 of every output).
"""
import sys, os, gzip, json, hashlib, re

SPLIT_SALT = "seqeron-cpat-human-v1:"
HELD_OUT_MOD = 5
STOPS = {"TAA", "TAG", "TGA"}
OK = re.compile(r"^[ACGTN]+$")


def read_fasta(path):
    name, parts = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].rstrip("\n"), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def held_out(gene):
    h = hashlib.sha256((SPLIT_SALT + gene.split(".")[0]).encode()).digest()
    return int.from_bytes(h[:4], "big") % HELD_OUT_MOD == 0


def complete_cds(cds):
    if len(cds) < 6 or len(cds) % 3 or cds[:3] != "ATG" or cds[-3:] not in STOPS:
        return False
    return all(cds[i:i + 3] not in STOPS for i in range(0, len(cds) - 3, 3))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    pc, lnc, out = sys.argv[1:4]
    os.makedirs(out, exist_ok=True)
    stats = {"pc_records": 0, "pc_complete_cds": 0, "lnc_records": 0, "lnc_bad_chars": 0}
    best_pc = {}   # gene -> (cdslen, tid, mrna, cds)
    for h, s in read_fasta(pc):
        stats["pc_records"] += 1
        f = h.split("|")
        m = re.search(r"CDS:(\d+)-(\d+)", h)
        if not m or not OK.match(s):
            continue
        cds = s[int(m.group(1)) - 1:int(m.group(2))]
        if not complete_cds(cds):
            continue
        stats["pc_complete_cds"] += 1
        key = (-len(cds), f[0])
        if f[1] not in best_pc or key < best_pc[f[1]][0]:
            best_pc[f[1]] = (key, f[0], s, cds)
    best_nc = {}
    for h, s in read_fasta(lnc):
        stats["lnc_records"] += 1
        f = h.split("|")
        if not OK.match(s):
            stats["lnc_bad_chars"] += 1
            continue
        key = (-len(s), f[0])
        if f[1] not in best_nc or key < best_nc[f[1]][0]:
            best_nc[f[1]] = (key, f[0], s)
    assert not (set(best_pc) & set(best_nc)), "gene both coding and lncRNA"

    def w(path, items):
        with open(path, "w") as fh:
            for name, seq in items:
                fh.write(">%s\n%s\n" % (name, seq))

    sets = {k: [] for k in ("train_coding_mrna", "train_coding_cds", "train_noncoding", "test_coding_mrna", "test_noncoding")}
    for g in sorted(best_pc):
        _, tid, mrna, cds = best_pc[g]
        if held_out(g):
            sets["test_coding_mrna"].append((tid + "|" + g, mrna))
        else:
            sets["train_coding_mrna"].append((tid + "|" + g, mrna)); sets["train_coding_cds"].append((tid + "|" + g, cds))
    for g in sorted(best_nc):
        _, tid, s = best_nc[g]
        sets["test_noncoding" if held_out(g) else "train_noncoding"].append((tid + "|" + g, s))
    n_train = len(sets["train_coding_mrna"])
    nc_all = len(sets["train_noncoding"])
    sets["train_noncoding"] = sorted(sets["train_noncoding"], key=lambda t: hashlib.sha256((SPLIT_SALT + "nc:" + t[0].split("|")[0]).encode()).digest())[:n_train]
    stats["train_noncoding_before_subsample"] = nc_all
    rep = dict(stats, salt=SPLIT_SALT, held_out_mod=HELD_OUT_MOD, input_sha256={os.path.basename(pc): sha(pc), os.path.basename(lnc): sha(lnc)}, outputs={})
    for k, v in sets.items():
        p = os.path.join(out, k + ".fa"); w(p, v)
        rep["outputs"][k] = {"records": len(v), "bytes": os.path.getsize(p), "sha256": sha(p)}
    json.dump(rep, open(os.path.join(out, "prepare_report.json"), "w"), indent=1, sort_keys=True)
    print(json.dumps(rep, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()

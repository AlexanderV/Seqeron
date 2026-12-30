#!/usr/bin/env python3
"""Oracle for the AMRFinderPlus port (B17 WP20).

Reference: NCBI AMRFinderPlus (github.com/ncbi/amr, tag amrfinder_v4.2.22; `make amr_report amrfinder amrfinder_index
fasta_check fasta2parts gff_check dna_mutation disruption2genesymbol`), database
ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest (2026-10-29.1; `amrfinder_index <db>`),
BLAST+ 2.17.0, HMMER 3.4 (BLAST+ 2.12.0 gives other word-size-5 hits for tblastn -threshold 100: it builds the ordinary,
not the compressed, lookup at word size 5; 2.17.0 is the reference). No file of the database is stored in the repository.

Random targets are derived from reference proteins (substitutions, truncations, indels, internal stops, fusions,
frameshifts, contig-edge genes). The unmodified `amrfinder` produces the report; the same BLAST+/HMMER commands it runs
(flags copied from amrfinder.cpp) produce the search files given to the C# driver.

  amrfinder_oracle.py <amr build dir> <db dir> <work dir> <mode: prot|dna|both> <cases> <seed> [seed ...]
Driver modes: `files` (classification of the BLAST+/HMMER files) and `search` (the library's own searches).
"""
import os
import random
import subprocess
import sys
from pathlib import Path

from Bio.Data import CodonTable

AA = "ACDEFGHIKLMNPQRSTVWY"
FWD = CodonTable.unambiguous_dna_by_id[11].forward_table
BACK = {}
for codon, aa in FWD.items():
    BACK.setdefault(aa, []).append(codon)
STOPS = ["TAA", "TAG", "TGA"]
BLASTP_FAST = "-comp_based_stats 0 -seg no -max_target_seqs 10000 -dbsize 10000 -evalue 1e-10 -word_size 5".split()


def read_fasta(path):
    name, seq = None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                yield name, "".join(seq)
            name, seq = line[1:].split()[0], []
        elif line:
            seq.append(line)
    if name:
        yield name, "".join(seq)


class Sampler:
    def __init__(self, db, rng):
        self.rng = rng
        self.refs = [(n, s.rstrip("*")) for n, s in read_fasta(db / "AMRProt.fa")]
        fam = {}
        for line in open(db / "fam.tsv"):
            if not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                fam[f[0]] = f
        self.fam = fam

        def curated(node, depth=0):
            f = fam.get(node)
            while f:
                if float(f[6]) > 0:
                    return True
                f = fam.get(f[1])
            return False

        def has_hmm(node):
            f = fam.get(node)
            return bool(f) and f[3] != "-"

        keys = [(n, n.split("|")) for n, _ in self.refs]
        seqs = dict(self.refs)
        self.pools = [
            self.refs,
            [(n, seqs[n]) for n, p in keys if curated(p[3]) or curated(p[4])],
            [(n, seqs[n]) for n, p in keys if has_hmm(p[3]) or has_hmm(p[4])],
            [(n, seqs[n]) for n, p in keys if int(p[2]) > 1],
            [(n, seqs[n]) for n, p in keys if p[3] != p[4]],
        ]

    def ref(self):
        return self.rng.choice(self.pools[self.rng.choice([0, 0, 1, 1, 2, 2, 3, 4])])

    def mutate(self, seq):
        r = self.rng
        s = list(seq)
        rate = r.choice([0, 0, 0, 0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.2, 0.3])
        for i in range(len(s)):
            if r.random() < rate:
                s[i] = r.choice(AA)
        s = "".join(s)
        kind = r.choice(["full", "full", "full", "ntrunc", "ctrunc", "mid", "del", "ins", "stop", "flank", "tiny"])
        n = len(s)
        if kind == "ntrunc":
            s = s[int(n * r.uniform(0.03, 0.7)):]
        elif kind == "ctrunc":
            s = s[:max(1, int(n * r.uniform(0.3, 0.97)))]
        elif kind == "mid":
            a = int(n * r.uniform(0, 0.3))
            s = s[a:a + int(n * r.uniform(0.35, 0.95))]
        elif kind == "del":
            a = r.randrange(n)
            s = s[:a] + s[a + r.choice([1, 2, 5, 15, 40]):]
        elif kind == "ins":
            a = r.randrange(n)
            s = s[:a] + "".join(r.choice(AA) for _ in range(r.choice([1, 3, 10, 30]))) + s[a:]
        elif kind == "stop":
            a = r.randrange(n)
            s = s[:a] + "*" + s[a + 1:]
        elif kind == "flank":
            s = "M" + "".join(r.choice(AA) for _ in range(r.randrange(0, 40))) + s + "".join(r.choice(AA) for _ in range(r.randrange(0, 40)))
        elif kind == "tiny":
            a = r.randrange(n)
            s = s[a:a + r.randrange(20, 60)]
        if r.random() < 0.05 and s[:1] == "M":
            s = r.choice("LIV") + s[1:]
        return s or "M"

    def protein(self):
        s = self.mutate(self.ref()[1])
        if self.rng.random() < 0.08:  # fusion
            s = s + self.mutate(self.ref()[1])[1:]
        u = self.rng.random()
        if u < 0.03:  # ambiguous residues, some above fasta_check's limit of 20
            a = self.rng.randrange(len(s))
            s = s[:a] + "X" * self.rng.choice([1, 3, 12, 25]) + s[a + 1:]
        return s

    def codons(self, protein):
        return "".join(self.rng.choice(STOPS) if a == "*" else self.rng.choice(BACK.get(a) or BACK["A"]) for a in protein)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def rand_dna(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def make_case(sampler, rng, mode):
    proteins, contigs, loci = [], [], []
    if mode == "prot":
        for i in range(60):
            s = sampler.protein()
            if rng.random() < 0.3:
                s += "*"
            proteins.append((f"p{i:03d}", s))
        return proteins, contigs, loci
    pid = 0
    for c in range(25):
        parts, pos = [], 0
        name = f"ctg{c:02d}"
        edge = rng.random()
        lead = 0 if edge < 0.2 else rng.randrange(0, 4) if edge < 0.3 else rng.randrange(20, 300)
        parts.append(rand_dna(rng, lead))
        pos += lead
        genes = rng.choice([1, 1, 1, 2, 3])
        for g in range(genes):
            protein = sampler.protein().rstrip("*") or "M"
            dna = sampler.codons(protein)
            if rng.random() < 0.85:
                dna += rng.choice(STOPS)
            if rng.random() < 0.15 and len(dna) > 60:  # frameshift
                a = rng.randrange(20, len(dna) - 20)
                dna = dna[:a] + (rand_dna(rng, rng.choice([1, 2])) + dna[a:] if rng.random() < 0.5 else dna[a + rng.choice([1, 2]):])
            strand = rng.choice("+-")
            if (lead == 0 and g == 0) and rng.random() < 0.6:
                dna = dna[rng.randrange(0, max(1, len(dna) // 2)):]
            last = g == genes - 1
            if last and rng.random() < 0.2:
                dna = dna[:max(30, int(len(dna) * rng.uniform(0.4, 0.95)))]
                tail = rng.randrange(0, 4)
            else:
                tail = rng.randrange(0, 4) if last and rng.random() < 0.1 else rng.randrange(0, 250)
            gene = dna if strand == "+" else revcomp(dna)
            start = pos + 1
            parts.append(gene)
            pos += len(gene)
            spacer = rand_dna(rng, tail)
            parts.append(spacer)
            pos += len(spacer)
            translated = "".join(FWD.get(dna[i:i + 3], "*" if dna[i:i + 3] in STOPS else "X") for i in range(0, len(dna) - 2, 3))
            annotated = translated.rstrip("*")
            if mode == "both" and annotated and rng.random() < 0.85:
                if rng.random() < 0.1:
                    annotated = sampler.mutate(annotated).rstrip("*") or "M"
                proteins.append((f"g{pid:03d}", annotated))
                loci.append((f"g{pid:03d}", name, start, start + len(gene) - 1, strand))
                pid += 1
        sequence = "".join(parts)
        if rng.random() < 0.15:  # ambiguity codes in a contig
            a = rng.randrange(len(sequence))
            n = rng.choice([1, 2, 30, 200])
            sequence = sequence[:a] + ("N" * n if n > 2 else rng.choice("NRY") * n) + sequence[a + n:]
        contigs.append((name, sequence))
    if mode == "both" and not proteins:
        proteins.append(("g999", "M" + "A" * 30))
        loci.append(("g999", contigs[0][0], 1, 93, "+"))
    return proteins, contigs, loci


def run(cmd, out=None):
    with open(out, "w") if out else open(os.devnull, "w") as f:
        p = subprocess.run(cmd, stdout=f, stderr=subprocess.PIPE, text=True)
    if p.returncode:
        raise RuntimeError(f"{cmd}\n{p.stderr[-3000:]}")


def reference(amr, db, d, mode, proteins, contigs, loci, extra):
    args = [str(amr / "amrfinder"), "-d", str(db), "--print_node", "-q", "--threads", "1"] + extra
    if proteins:
        (d / "prot.fa").write_text("".join(f">{n}\n{s}\n" for n, s in proteins))
        args += ["-p", str(d / "prot.fa")]
        run(["blastp", "-query", str(d / "prot.fa"), "-db", str(db / "AMRProt.fa")] + BLASTP_FAST
            + ["-task", "blastp-fast", "-outfmt", "6 sseqid qseqid sstart send slen qstart qend qlen sseq qseq",
               "-out", str(d / "blastp")])
        run(["hmmsearch", "--tblout", str(d / "hmmsearch"), "--noali", "--domtblout", str(d / "dom"), "--cut_tc",
             "-Z", "10000", "--cpu", "4", str(db / "AMR.LIB"), str(d / "prot.fa")])
    if contigs:
        (d / "dna.fa").write_text("".join(f">{n}\n{s}\n" for n, s in contigs))
        args += ["-n", str(d / "dna.fa")]
        run(["tblastn", "-subject", str(d / "dna.fa"), "-query", str(db / "AMRProt.fa")] + BLASTP_FAST
            + ["-task", "tblastn-fast", "-window_size", "15", "-threshold", "100", "-db_gencode", "11",
               "-outfmt", "6 qseqid sseqid qstart qend qlen sstart send slen qseq sseq", "-out", str(d / "tblastn")])
    if loci:
        (d / "a.gff").write_text("##gff-version 3\n" + "".join(
            f"{c}\t.\tgene\t{a}\t{b}\t.\t{s}\t.\tID={p};Name={p}\n" for p, c, a, b, s in loci))
        args += ["-g", str(d / "a.gff")]
        (d / "loci.tsv").write_text("".join(f"{p}\t{c}\t{a}\t{b}\t{s}\n" for p, c, a, b, s in loci))
    run(args, d / "expected.tsv")


def main():
    amr, db, work, mode, cases = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve(), sys.argv[4], int(sys.argv[5])
    seeds = [int(s) for s in sys.argv[6:]] or [1]
    dirs = []
    for seed in seeds:
        rng = random.Random(seed)
        sampler = Sampler(db, rng)
        for case in range(cases):
            d = work / f"{mode}_{seed}_{case}"
            d.mkdir(parents=True, exist_ok=True)
            for f in d.iterdir():
                f.unlink()
            extra = []
            if rng.random() < 0.7:
                extra.append("--plus")
            if rng.random() < 0.15:
                extra += ["--ident_min", rng.choice(["0.5", "0.75", "0.95"])]
            if rng.random() < 0.2:
                extra += ["--coverage_min", rng.choice(["0.1", "0.3", "0.8"])]
            if rng.random() < 0.1:
                extra.append("--report_all_equal")
            proteins, contigs, loci = make_case(sampler, rng, mode)
            reference(amr, db, d, mode, proteins, contigs, loci, extra)
            (d / "args.txt").write_text(" ".join(extra))
            dirs.append(d)
    (work / f"cases_{mode}.txt").write_text("".join(f"{d}\n" for d in dirs))
    print(len(dirs), "cases written")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Oracle for the `--organism` part of the AMRFinderPlus port (B17 WP23, finding F75 and following).

Reference: the unmodified NCBI AMRFinderPlus 4.2.22 (`amrfinder -O <organism> [--mutation_all f] [--report_common]`, built from
github.com/ncbi/amr tag amrfinder_v4.2.22 and, separately, the bioconda package ncbi-amrfinderplus 4.2.22), database 2026-10-29.1,
BLAST+ 2.17.0, HMMER 3.4. The C# driver (amrfinder_driver.cs) gets the same search files as `amrfinder` produces internally:
blastp / tblastn (fast) / tblastn of AMRProt-susceptible.fa (blastp_slow, `-window_size 15 -threshold 100`) / blastn of the contigs
against AMR_DNA-<organism>.fa (columns `sseqid qseqid sstart send slen qstart qend qlen sseq qseq`).

Random targets: reference proteins of the organism (point-mutation and susceptible references) with the mutations of
AMRProt-mutation.tsv applied (and random substitutions, truncations, indels), contigs with the AMR_DNA-<organism> references
carrying the mutations of AMR_DNA-<organism>.tsv, plus everything of amrfinder_oracle.py.

  amrfinder_organism_oracle.py <amr build dir> <db dir> <work dir> <mode: prot|dna|both> <cases> <seed> [seed ...]
Run with `python3 -I`; the helper module amrfinder_oracle.py (same directory) is loaded by path.
"""
import importlib.util
import os
import random
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("amrfinder_oracle", HERE / "amrfinder_oracle.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)

SYMBOL = re.compile(r"^(?P<gene>.+)_(?P<ref>[A-Za-z]+)(?P<pos>-?\d+)(?P<allele>[A-Za-z]*)$")


def rows(path):
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        yield line.rstrip("\n").split("\t")


class Tables:
    def __init__(self, db):
        self.mut = {}      # organism -> accession -> [(pos, std)]
        self.sus = {}      # organism -> {accession: cutoff}
        for f in rows(db / "AMRProt-mutation.tsv"):
            self.mut.setdefault(f[0], {}).setdefault(f[1], []).append((int(f[2]), f[3]))
        for f in rows(db / "AMRProt-susceptible.tsv"):
            self.sus.setdefault(f[0], {})[f[2]] = float(f[3])
        self.dna = {}      # organism -> [(id, seq, [(pos, std)])]
        for fa in sorted(db.glob("AMR_DNA-*.fa")):
            org = fa.stem[len("AMR_DNA-"):]
            muts = {}
            for f in rows(fa.with_suffix(".tsv")):
                muts.setdefault(f[0], []).append((int(f[1]), f[2]))
            self.dna[org] = [(n, s.upper(), muts.get(n, [])) for n, s in base.read_fasta(fa)]
        self.organisms = sorted(set(self.mut) | set(self.sus) | set(self.dna))


class OrgSampler(base.Sampler):
    def __init__(self, db, rng, tables, org):
        super().__init__(db, rng)
        self.org = org
        self.t = tables
        acc = lambda n: n.split("|")[0].split(":")[0]
        mine = set(tables.mut.get(org, {})) | set(tables.sus.get(org, {}))
        self.orgrefs = [(n, s) for n, s in self.refs if acc(n) in mine]

    def ref(self):
        if self.orgrefs and self.rng.random() < 0.65:
            return self.rng.choice(self.orgrefs)
        return super().ref()

    def apply(self, seq, acc):
        r = self.rng
        s = seq
        shift = 0
        for pos, std in sorted(r.sample(self.t.mut[self.org][acc], min(len(self.t.mut[self.org][acc]), r.choice([1, 1, 2, 3])))):
            m = SYMBOL.match(std)
            if not m or "fs" in std:
                if "fs" in std and r.random() < 0.5 and pos - 1 + shift < len(s):  # an approximate frameshift
                    a = pos - 1 + shift
                    s = s[:a] + "".join(r.choice(base.AA) for _ in range(r.randrange(3, 20))) + "*"
                continue
            ref, allele = m.group("ref"), m.group("allele")
            a = pos - 1 + shift
            if s[a:a + len(ref)] != ref:
                continue
            if allele == "Ter":
                s = s[:a] + "*"
                break
            if allele == "del":
                allele = ""
            s = s[:a] + allele + s[a + len(ref):]
            shift += len(allele) - len(ref)
        return s

    def protein(self):
        name, seq = self.ref()
        acc = name.split("|")[0].split(":")[0]
        if acc in self.t.mut.get(self.org, {}) and self.rng.random() < 0.8:
            seq = self.apply(seq.rstrip("*"), acc)
        s = self.mutate(seq)
        if self.rng.random() < 0.03:
            a = self.rng.randrange(len(s))
            s = s[:a] + "X" * self.rng.choice([1, 3, 12]) + s[a + 1:]
        return s.rstrip("*") if "*" in s[:-1] and self.rng.random() < 0.5 else s


def dna_contigs(rng, tables, org, count):
    refs = tables.dna.get(org, [])
    out = []
    for i in range(count if refs else 0):
        name, seq, muts = rng.choice(refs)
        s = list(seq)
        for pos, std in rng.sample(muts, min(len(muts), rng.choice([0, 1, 1, 2]))):
            m = SYMBOL.match(std)
            if not m:
                continue
            ref, allele = m.group("ref"), m.group("allele")
            a = pos - 1
            if 0 <= a and "".join(s[a:a + len(ref)]) == ref:
                s[a:a + len(ref)] = list(allele)
        rate = rng.choice([0, 0, 0.002, 0.01, 0.03])
        for k in range(len(s)):
            if rng.random() < rate:
                s[k] = rng.choice("ACGT")
        if rng.random() < 0.2 and len(s) > 400:
            k = rng.randrange(100, len(s) - 100)
            if rng.random() < 0.5:
                del s[k:k + rng.choice([1, 2, 3, 10])]
            else:
                s[k:k] = list(base.rand_dna(rng, rng.choice([1, 3, 10])))
        seq2 = "".join(s)
        if rng.random() < 0.15:
            seq2 = seq2[rng.randrange(0, len(seq2) // 3):]
        if rng.random() < 0.15:
            seq2 = seq2[:rng.randrange(len(seq2) // 2, len(seq2))]
        seq2 = base.rand_dna(rng, rng.choice([0, 5, 100, 400])) + seq2 + base.rand_dna(rng, rng.choice([0, 5, 100, 400]))
        if rng.random() < 0.5:
            seq2 = base.revcomp(seq2)
        out.append((f"dna{i:02d}", seq2))
    return out


def reference(amr, db, d, mode, org, proteins, contigs, loci, extra, mutation_all):
    base.reference(amr, db, d, mode, proteins, contigs, loci, extra + ["-O", org] + (["--mutation_all", str(d / "expected_all.tsv")] if mutation_all else []))
    if contigs:
        if any(f[0] == org for f in rows(db / "AMRProt-susceptible.tsv")):
            base.run(["tblastn", "-subject", str(d / "dna.fa"), "-query", str(db / "AMRProt-susceptible.fa"), "-comp_based_stats", "0",
                      "-seg", "no", "-max_target_seqs", "10000", "-dbsize", "10000", "-evalue", "1", "-word_size", "3",
                      "-window_size", "15", "-threshold", "100", "-db_gencode", "11", "-outfmt",
                      "6 qseqid sseqid qstart qend qlen sstart send slen qseq sseq", "-out", str(d / "tblastn_slow")])
        if (db / f"AMR_DNA-{org}.fa").exists():
            base.run(["blastn", "-query", str(d / "dna.fa"), "-db", str(db / f"AMR_DNA-{org}.fa"), "-evalue", "1e-20", "-dust", "no",
                      "-max_target_seqs", "10000", "-outfmt", "6 sseqid qseqid sstart send slen qstart qend qlen sseq qseq",
                      "-out", str(d / "blastn")])


def main():
    amr, db, work, mode, cases = (Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve(),
                                  sys.argv[4], int(sys.argv[5]))
    seeds = [int(s) for s in sys.argv[6:]] or [1]
    tables = Tables(db)
    dirs = []
    for seed in seeds:
        rng = random.Random(seed)
        for case in range(cases):
            # nucleotide modes: mostly organisms with AMR_DNA references (blastn / dna_mutation)
            org = rng.choice(sorted(tables.dna)) if mode != "prot" and rng.random() < 0.75 else rng.choice(tables.organisms)
            org = os.environ.get("ORGANISM") or org   # e.g. Escherichia: StxTyper runs with --plus on nucleotides
            sampler = OrgSampler(db, rng, tables, org)
            d = work / f"{mode}_{seed}_{case}"
            d.mkdir(parents=True, exist_ok=True)
            for f in d.iterdir():
                f.unlink()
            extra = []
            plus = rng.random() < 0.7
            if plus:
                extra.append("--plus")
            if rng.random() < 0.1:
                extra += ["--ident_min", rng.choice(["0.5", "0.75", "0.95"])]
            if rng.random() < 0.1:
                extra += ["--coverage_min", rng.choice(["0.1", "0.3", "0.8"])]
            report_common = plus and rng.random() < 0.2
            if report_common:
                extra.append("--report_common")
            mutation_all = rng.random() < 0.6
            proteins, contigs, loci = base.make_case(sampler, rng, mode)
            if mode != "prot":
                contigs = contigs + dna_contigs(rng, tables, org, rng.choice([0, 2, 4, 6]))
            reference(amr, db, d, mode, org, proteins, contigs, loci, extra, mutation_all)
            args = extra + ["-O", org.replace(" ", "~")] + (["--mutation_all"] if mutation_all else [])
            (d / "args.txt").write_text(" ".join(args))
            dirs.append(d)
    (work / f"cases_{mode}.txt").write_text("".join(f"{d}\n" for d in dirs))
    print(len(dirs), "cases written")


if __name__ == "__main__":
    main()

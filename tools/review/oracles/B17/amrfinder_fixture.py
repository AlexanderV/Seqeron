#!/usr/bin/env python3
"""Builds the small AMRFinderPlus fixture of the unit tests (tests/.../TestData/AmrFinder) and records the reports of the
unmodified `amrfinder` 4.2.22 on it (BLAST+ 2.17.0, HMMER 3.4, database 2026-10-29.1; see amrfinder_oracle.py).

The fixture is a handful of records of the NCBI database (a US government work): reference proteins, the hierarchy nodes
above them and the HMMs of those nodes. Run:

  amrfinder_fixture.py <amr build dir> <full db dir> <work dir> <output dir>
"""
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from amrfinder_oracle import BACK, reference, read_fasta, revcomp  # noqa: E402

# (family node, number of reference proteins taken)
PICK = ["blaTEM-1", "blaTEM-156", "bleO", "qacG", "aac(6')-Ie", "aph(2'')-Ia", "aac(3)-IIa", "stxA2a", "stxB2a"]


def main():
    amr, db, work, out = [Path(a).resolve() for a in sys.argv[1:5]]
    rng = random.Random(7)
    fam = {}
    header = ""
    for line in open(db / "fam.tsv"):
        if line.startswith("#"):
            header = line
        else:
            fam[line.split("\t")[0]] = line
    refs, chosen = list(read_fasta(db / "AMRProt.fa")), {}
    for node in PICK:
        name, seq = next((n, s) for n, s in refs if n.split("|")[3] == node)
        chosen[name] = seq
        for other, sequence in refs:  # both parts of a fusion protein
            if other.split("|")[0] == name.split("|")[0] and int(name.split("|")[2]) > 1:
                chosen[other] = sequence
    nodes = []
    for name in chosen:
        for node in (name.split("|")[3], name.split("|")[4]):
            while node in fam:
                if node not in nodes:
                    nodes.append(node)
                node = fam[node].split("\t")[1]
    accessions = {fam[n].split("\t")[3] for n in nodes} - {"-", ""}
    hmms = []
    for record in (db / "AMR.LIB").read_text().split("\n//\n"):
        acc = next((l.split()[1] for l in record.splitlines() if l.startswith("ACC ")), None)
        if acc in accessions:
            hmms.append(record + "\n//\n")
    mini = work / "db"
    if mini.exists():
        shutil.rmtree(mini)
    shutil.copytree(db, mini, symlinks=True)
    (mini / "fam.tsv").write_text(header + "".join(fam[n] for n in nodes))
    (mini / "AMRProt.fa").write_text("".join(f">{n}\n{s}\n" for n, s in chosen.items()))
    (mini / "AMR.LIB").write_text("".join(hmms))
    for f in mini.glob("AMR.LIB.h3*"):
        f.unlink()
    for f in mini.glob("AMRProt.fa.*"):
        f.unlink()
    subprocess.run([str(amr / "amrfinder_index"), str(mini)], check=True, capture_output=True)

    by_node = {n.split("|")[3]: s.rstrip("*") for n, s in chosen.items()}
    other = lambda a: rng.choice([x for x in "ACDEFGHIKLMNPQRSTVWY" if x != a])

    def substitute(seq, positions):
        s = list(seq)
        for i in positions:
            s[i] = other(s[i])
        return "".join(s)

    def every(seq, step):
        return substitute(seq, range(5, len(seq) - 5, step))

    tem, tem156, bleo, qac = by_node["blaTEM-1"], by_node["blaTEM-156"], by_node["bleO"], by_node["qacG"]
    fusion = next(s for n, s in chosen.items() if n.split("|")[2] == "2").rstrip("*")
    gm = by_node["aac(3)-IIa"]
    proteins = [
        ("p01_allele", tem),
        ("p02_exact", bleo),
        ("p03_blast", substitute(tem, [100])),
        ("p04_partial", tem156[: int(len(tem156) * 0.6)]),
        ("p05_stop", bleo[:60] + "*" + bleo[61:]),
        ("p06_curated_parent", every(gm, 20)),
        ("p07_hmm", every(qac, 9)),
        ("p08_fusion", fusion),
        ("p09_stx", by_node["stxA2a"]),
        ("p10_stx", by_node["stxB2a"]),
        ("p11_none", "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(150))),
    ]

    def gene(protein, stop="TAA"):
        return "".join("TAA" if a == "*" else BACK[a][0] for a in protein) + stop

    def flank(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    contigs, loci = [], []

    def contig(name, parts):
        pos, seq = 1, ""
        for gap, dna, strand, pid in parts:
            seq += flank(gap)
            start = len(seq) + 1
            seq += dna if strand == "+" else revcomp(dna)
            if pid:
                loci.append((pid, name, start, len(seq), strand))
        seq += flank(120)
        contigs.append((name, seq))

    contig("c01", [(150, gene(tem), "+", "p01_allele"), (90, gene(bleo), "-", "p02_exact")])
    contig("c02", [(120, gene(substitute(tem, [100])), "-", "p03_blast")])
    contigs.append(("c03", flank(200) + gene(tem156, "")[:540]))  # partial at the contig end
    frameshift = gene(tem)
    contig("c04", [(100, frameshift[:400] + "G" + frameshift[400:], "+", None)])
    contig("c05", [(80, gene(bleo[:60] + "*" + bleo[61:]), "+", "p05_stop")])
    contig("c06", [(100, gene(fusion), "+", "p08_fusion")])
    contig("c07", [(100, gene(by_node["stxA2a"]), "+", "p09_stx"), (10, gene(by_node["stxB2a"]), "+", "p10_stx")])
    contig("c08", [(100, gene(every(gm, 20)), "+", "p06_curated_parent")])
    located = {l[0] for l in loci}
    annotated = [(n, s) for n, s in proteins if n in located]

    runs = {
        "prot": (proteins, [], [], ["--plus"]),
        "prot_core": (proteins, [], [], []),
        "prot_options": (proteins, [], [], ["--plus", "--ident_min", "0.95", "--coverage_min", "0.8"]),
        "dna": ([], contigs, [], ["--plus"]),
        "both": (annotated, contigs, loci, ["--plus"]),
    }
    out.mkdir(parents=True, exist_ok=True)
    for mode, (p, c, l, extra) in runs.items():
        d = work / mode
        if d.exists():
            shutil.rmtree(d)
        d.mkdir()
        reference(amr, mini, d, mode, p, c, l, extra)
        shutil.copy(d / "expected.tsv", out / f"expected_{mode}.tsv")
    for name, source in [("prot.fa", "prot"), ("dna.fa", "dna"), ("blastp.tsv", "prot"), ("hmmsearch.tbl", "prot"),
                         ("hmmsearch.domtbl", "prot"), ("tblastn.tsv", "dna")]:
        file = {"blastp.tsv": "blastp", "tblastn.tsv": "tblastn", "hmmsearch.tbl": "hmmsearch", "hmmsearch.domtbl": "dom"}.get(name, name)
        text = (work / source / file).read_text()
        if name.startswith("hmmsearch"):  # drop the trailer with host paths and dates
            text = "".join(l for l in text.splitlines(True) if not l.startswith("#"))
        (out / name).write_text(text)
    (out / "loci.tsv").write_text("".join("\t".join(map(str, l)) + "\n" for l in loci))
    shutil.copy(mini / "fam.tsv", out / "fam.tsv")
    shutil.copy(mini / "AMRProt.fa", out / "AMRProt.fa")
    with gzip.GzipFile(out / "AMR.LIB.gz", "wb", mtime=0) as f:
        f.write((mini / "AMR.LIB").read_bytes())
    for mode in runs:
        print(mode, (out / f"expected_{mode}.tsv").read_text())


if __name__ == "__main__":
    main()

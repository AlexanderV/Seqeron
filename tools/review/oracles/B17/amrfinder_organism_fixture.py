#!/usr/bin/env python3
"""Builds the small `--organism` fixture of the AMRFinderPlus unit tests (tests/.../TestData/AmrFinderOrganism) and records the
reports of the unmodified `amrfinder` 4.2.22 on it (BLAST+ 2.17.0, HMMER 3.4, database 2026-10-29.1; see amrfinder_organism_oracle.py).

The fixture holds records of the NCBI database (a US government work) of the organism Escherichia: the point-mutation proteins
soxS and gyrB, the susceptible protein acrR, the 16S rRNA reference rrsB/rrsC of AMR_DNA-Escherichia and their table rows.

  amrfinder_organism_fixture.py <amr build dir> <full db dir> <work dir> <output dir>
"""
import gzip
import random
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from amrfinder_oracle import BACK, read_fasta, revcomp, run  # noqa: E402
import amrfinder_oracle as base  # noqa: E402

ORG = "Escherichia"
MUTATION_PROTEINS = ["WP_000019358.1", "WP_000072067.1", "WP_000101737.1"]  # soxS, gyrB, acrR
SUPPRESSED = "AAA21095.1"  # arsB_R773, listed in AMRProt-suppress.tsv for Escherichia
DNA_REFERENCES = ["NC_000913.3@16S_ribosomal_RNA@16S_rrsB:4166659-4168201", "NC_000913.3@16S_ribosomal_RNA@16S_rrsC:3941808-3943350"]


def table(path, keep):
    header, rows = "", []
    for line in open(path):
        if line.startswith("#"):
            header = line
        elif keep(line.rstrip("\n").split("\t")):
            rows.append(line)
    return header, rows


def main():
    amr, db, work, out = [Path(a).resolve() for a in sys.argv[1:5]]
    rng = random.Random(23)
    refs = dict(read_fasta(db / "AMRProt.fa"))
    named = {n.split("|")[0]: (n, s) for n, s in refs.items()}
    chosen = {}
    for acc in MUTATION_PROTEINS + [SUPPRESSED]:
        name, seq = named[acc]
        chosen[name] = seq
    # a core family with an HMM keeps the HMM library non-empty (hmmpress refuses an empty one)
    bleo_name, bleo_seq = next((n, s) for n, s in refs.items() if n.split("|")[3] == "bleO")
    chosen[bleo_name] = bleo_seq
    fam = {}
    fam_header = ""
    for line in open(db / "fam.tsv"):
        if line.startswith("#"):
            fam_header = line
        else:
            fam[line.split("\t")[0]] = line
    nodes = []
    for name in chosen:
        for node in (name.split("|")[3], name.split("|")[4]):
            while node in fam:
                if node not in nodes:
                    nodes.append(node)
                node = fam[node].split("\t")[1]

    mini = work / "db"
    if mini.exists():
        shutil.rmtree(mini)
    shutil.copytree(db, mini, symlinks=True)
    for f in list(mini.glob("AMRProt.fa.*")) + list(mini.glob("AMR_DNA-*")) + list(mini.glob("AMR.LIB.h3*")):
        f.unlink()
    (mini / "fam.tsv").write_text(fam_header + "".join(fam[n] for n in nodes))
    (mini / "AMRProt.fa").write_text("".join(f">{n}\n{s}\n" for n, s in chosen.items()))
    h, rows = table(db / "AMRProt-mutation.tsv", lambda f: f[0] == ORG and f[1] in MUTATION_PROTEINS)
    (mini / "AMRProt-mutation.tsv").write_text(h + "".join(rows))
    h, rows = table(db / "AMRProt-susceptible.tsv", lambda f: f[0] == ORG and f[2] in MUTATION_PROTEINS)
    (mini / "AMRProt-susceptible.tsv").write_text(h + "".join(rows))
    (mini / "AMRProt-susceptible.fa").write_text("".join(
        f">{n}\n{s}\n" for n, s in read_fasta(db / "AMRProt-susceptible.fa") if n.split("|")[0] in MUTATION_PROTEINS))
    h, rows = table(db / "AMRProt-suppress.tsv", lambda f: f[0] == ORG and f[1] == SUPPRESSED)
    (mini / "AMRProt-suppress.tsv").write_text(h + "".join(rows))
    h, rows = table(db / "taxgroup.tsv", lambda f: f[0] == ORG)
    (mini / "taxgroup.tsv").write_text(h + "".join(rows))
    dna = [(n, s) for n, s in read_fasta(db / f"AMR_DNA-{ORG}.fa") if n in DNA_REFERENCES]
    (mini / f"AMR_DNA-{ORG}.fa").write_text("".join(f">{n}\n{s}\n" for n, s in dna))
    h, rows = table(db / f"AMR_DNA-{ORG}.tsv", lambda f: f[0] in DNA_REFERENCES)
    (mini / f"AMR_DNA-{ORG}.tsv").write_text(h + "".join(rows))
    # hierarchy nodes without an HMM: an empty library is not allowed, so the library keeps only the records of kept nodes
    accessions = {fam[n].split("\t")[3] for n in nodes} - {"-", ""}
    hmms = []
    for record in (db / "AMR.LIB").read_text().split("\n//\n"):
        acc = next((l.split()[1] for l in record.splitlines() if l.startswith("ACC ")), None)
        if acc in accessions:
            hmms.append(record + "\n//\n")
    (mini / "AMR.LIB").write_text("".join(hmms))
    subprocess.run([str(amr / "amrfinder_index"), str(mini)], check=True, capture_output=True)

    def seq_of(acc):
        return named[acc][1].rstrip("*")

    def mutate(seq, changes):
        s = list(seq)
        for pos, ref, alt in changes:
            assert s[pos - 1] == ref, (pos, ref, s[pos - 1])
            s[pos - 1] = alt
        return "".join(s)

    soxs, gyrb, acrr, arsb = [seq_of(a) for a in MUTATION_PROTEINS + [SUPPRESSED]]
    proteins = [
        ("p01_soxS_A12S", mutate(soxs, [(12, "A", "S")])),
        ("p02_gyrB_D426N_K447E", mutate(gyrb, [(426, "D", "N"), (447, "K", "E")])),
        ("p03_gyrB_wild_type", gyrb),
        ("p04_acrR_G28R", mutate(acrr, [(28, "G", "R")])),
        ("p05_acrR_truncated", acrr[:120]),
        ("p06_acrR_stop", acrr[:80] + "*" + acrr[81:]),
        ("p07_arsB_suppressed", arsb),
        ("p09_bleO", bleo_seq.rstrip("*")),
        ("p08_gyrB_novel", mutate(gyrb, [(300, gyrb[299], "W" if gyrb[299] != "W" else "A")])),
    ]

    def gene(protein, stop="TAA"):
        return "".join("TAA" if a == "*" else BACK[a][0] for a in protein) + stop

    def flank(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def snv(seq, changes):
        s = list(seq.upper())
        for pos, ref, alt in changes:
            assert s[pos - 1] == ref, (pos, ref, s[pos - 1])
            s[pos - 1] = alt
        return "".join(s)

    stx = dict(read_fasta(amr / "stx.prot"))
    stx_a = stx["AAM70045.1|stxA2a|stxA2a"].rstrip("*")
    stx_b = next(s for n, s in stx.items() if n.split("|")[1] == "stxB2a").rstrip("*")
    rrsb, rrsc = dna[0][1].upper(), dna[1][1].upper()
    contigs = [
        ("c01", flank(150) + gene(mutate(soxs, [(12, "A", "S")])) + flank(100)),
        ("c02", flank(120) + revcomp(gene(mutate(gyrb, [(426, "D", "N")]))) + flank(80)),
        ("c03", flank(200) + snv(rrsb, [(523, "A", "C")]) + flank(150)),
        ("c04", flank(100) + revcomp(snv(rrsc, [(964, "A", "G"), (527, "G", "T")])) + flank(60)),
        ("c05", flank(90) + rrsb + flank(90)),
        ("c06", flank(100) + gene(acrr[:120], "") + flank(50)),
        ("c07", flank(100) + gene(arsb) + flank(50)),
        ("c08", flank(120) + gene(stx_a) + flank(12) + gene(stx_b) + flank(60)),  # stx2a operon
        ("c09", flank(80) + revcomp(gene(stx_a)[:600] + gene(stx_a)[601:] + flank(8) + gene(stx_b)) + flank(40)),  # frameshift, minus strand
    ]
    runs = {
        "prot": (proteins, [], ["--plus", "--mutation_all", "ALL"]),
        "dna": ([], contigs, ["--plus", "--mutation_all", "ALL"]),
        "prot_report_common": (proteins, [], ["--plus", "--report_common"]),
    }
    out.mkdir(parents=True, exist_ok=True)
    for mode, (p, c, extra) in runs.items():
        d = work / mode
        if d.exists():
            shutil.rmtree(d)
        d.mkdir()
        extra = [str(d / "expected_all.tsv") if e == "ALL" else e for e in extra]
        base.reference(amr, mini, d, "dna" if c else "prot", p, c, [], extra + ["-O", ORG])
        if c:
            run(["blastn", "-query", str(d / "dna.fa"), "-db", str(mini / f"AMR_DNA-{ORG}.fa"), "-evalue", "1e-20", "-dust", "no",
                 "-max_target_seqs", "10000", "-outfmt", "6 sseqid qseqid sstart send slen qstart qend qlen sseq qseq",
                 "-out", str(d / "blastn")])
            run(["tblastn", "-subject", str(d / "dna.fa"), "-query", str(mini / "AMRProt-susceptible.fa"), "-comp_based_stats", "0",
                 "-seg", "no", "-max_target_seqs", "10000", "-dbsize", "10000", "-evalue", "1", "-word_size", "3",
                 "-window_size", "15", "-threshold", "100", "-db_gencode", "11", "-outfmt",
                 "6 qseqid sseqid qstart qend qlen sstart send slen qseq sseq", "-out", str(d / "tblastn_slow")])
        shutil.copy(d / "expected.tsv", out / f"expected_{mode}.tsv")
        if (d / "expected_all.tsv").exists():
            shutil.copy(d / "expected_all.tsv", out / f"expected_all_{mode}.tsv")
    with gzip.GzipFile(out / "AMR.LIB.gz", "wb", mtime=0) as f:
        f.write((mini / "AMR.LIB").read_bytes())
    shutil.copy(amr / "stx.prot", out / "stx.prot")
    run([str(amr / "stxtyper"), "-n", str(work / "dna" / "dna.fa"), "--amrfinder", "--print_node"], out / "expected_stxtyper.tsv")
    (out / "prot.fa").write_text((work / "prot" / "prot.fa").read_text())
    (out / "dna.fa").write_text((work / "dna" / "dna.fa").read_text())
    for name in ["fam.tsv", "AMRProt.fa", "AMRProt-mutation.tsv", "AMRProt-susceptible.tsv", "AMRProt-susceptible.fa",
                 "AMRProt-suppress.tsv", "taxgroup.tsv", f"AMR_DNA-{ORG}.fa", f"AMR_DNA-{ORG}.tsv"]:
        shutil.copy(mini / name, out / name)
    for mode in runs:
        print(mode)
        print((out / f"expected_{mode}.tsv").read_text())


if __name__ == "__main__":
    main()

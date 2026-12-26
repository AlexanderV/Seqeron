#!/usr/bin/env python3
"""Oracle for the port of `amrfinder -g` / `--annotation_format` / `--pgap` (B17 WP27, ReadAmrGff).

Reference: the unmodified `amrfinder` of NCBI AMRFinderPlus (tag amrfinder_v4.2.22, `make amr_report amrfinder
amrfinder_index fasta_check fasta2parts gff_check dna_mutation disruption2genesymbol fasta_extract`), BLAST+, HMMER 3.4.
Database: the 10-protein test fixture (tests/.../TestData/AmrFinder) plus empty organism tables. For every case a GFF file
of one annotation format is written for the fixture proteins and contigs, with random syntactic variants (percent
encoding, quotes, extra rows, pseudogenes, split loci, comments) and, in a part of the cases, one defect; `amrfinder -p -n -g`
(or -p -g) either prints the report or fails, and the C# driver (amrfinder_gff_driver.cs: ReadAmrGff + FindAmrReport)
must do the same.

  amrfinder_gff_oracle.py <amr build dir> <fixture dir> <work dir> <cases> <seed> [seed ...]
  amrfinder_gff_oracle.py fixtures <amr build dir> <fixture dir> <work dir>   (the unit-test fixtures, TestData/AmrGff)
  amrfinder_gff_oracle.py organisms <amr build dir> <fixture dir> <work dir> <cases> <seed>   (--list_organisms;
      driver mode: amrfinder_gff_driver.cs -- organisms <work dir>/organisms.txt)
"""
import gzip
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

FORMATS = ["bakta", "genbank", "microscope", "patric", "pgap", "prodigal", "prokka", "pseudomonasdb", "rast", "standard"]


def read_fasta(path):
    out = []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            out.append([line[1:].split()[0], ""])
        elif line:
            out[-1][1] += line.strip()
    return out


def build_db(amr, fixture, work):
    db = work / "db"
    if db.exists():
        return db
    db.mkdir(parents=True)
    for name in ["fam.tsv", "AMRProt.fa"]:
        shutil.copy(fixture / name, db / name)
    (db / "AMR.LIB").write_bytes(gzip.decompress((fixture / "AMR.LIB.gz").read_bytes()))
    organism = fixture.parent / "AmrFinderOrganism"
    for name in ["taxgroup.tsv", "AMRProt-mutation.tsv", "AMRProt-susceptible.tsv", "AMRProt-suppress.tsv"]:
        (db / name).write_text(open(organism / name).readline())
    (db / "AMRProt-susceptible.fa").write_text("")
    (db / "version.txt").write_text("2026-10-29.1\n")
    (db / "database_format_version.txt").write_text("4.2.1\n")
    subprocess.run(["makeblastdb", "-in", str(db / "AMRProt.fa"), "-dbtype", "prot"], check=True, capture_output=True)
    subprocess.run(["hmmpress", "-f", str(db / "AMR.LIB")], check=True, capture_output=True)
    return db


def encode(rng, value):
    """Percent-encode some characters (gff.cpp unPercent)."""
    if rng.random() > 0.15:
        return value
    return "".join(f"%{ord(c):02X}" if rng.random() < 0.3 else c for c in value)


class Case:
    def __init__(self, fixture, rng, fmt, defect):
        proteins = read_fasta(fixture / "prot.fa")
        contigs = read_fasta(fixture / "dna.fa")
        loci = [l.split("\t") for l in open(fixture / "loci.tsv").read().split("\n") if l]
        self.fmt = fmt
        self.pgap_flag = False
        self.lcl = False
        pgap = fmt == "pgap"
        standard_like = pgap and rng.random() < 0.4  # PGAP output that already is standard GFF (PD-5318)
        if pgap and rng.random() < 0.5:
            self.pgap_flag = True
            self.fmt = rng.choice(["genbank", "pgap"])
        self.protein_only = rng.random() < 0.15
        annotated = {l[0] for l in loci}
        proteins = [p for p in proteins if p[0] in annotated]
        used = {l[1] for l in loci}
        contigs = [c for c in contigs if c[0] in used or rng.random() < 0.5]
        rng.shuffle(proteins)
        pgap_local = pgap and not standard_like and rng.random() < 0.5
        self.lcl = pgap_local and not self.protein_only
        project = pgap and not standard_like and not pgap_local and rng.random() < 0.7

        gff_contig, fasta_contig = {}, {}
        for i, (name, _) in enumerate(contigs):
            gff_contig[name] = fasta_contig[name] = name
            if pgap_local:
                fasta_contig[name] = "lcl|" + name
            elif project:
                gff_contig[name] = "proj:" + name
                fasta_contig[name] = "gnl|proj|" + name
            elif fmt == "pseudomonasdb" and rng.random() < 0.7:
                fasta_contig[name] = rng.choice(["ref|", "gnl|PA|", "a|b|"]) + name
            elif fmt == "patric" and rng.random() < 0.5:
                gff_contig[name] = "accn|" + name

        locus_tag_header = fmt == "genbank" and not self.pgap_flag and rng.random() < 0.4
        ids, headers, attributes, pseudo = {}, {}, {}, {}
        for n, (name, _) in enumerate(proteins):
            fasta_id = header = name
            tag = f"LT_{n:03d}"
            pseudo[name] = fmt == "genbank" and rng.random() < 0.1
            if pgap:
                if standard_like:
                    attr = f"Name={encode(rng, name)}"
                elif project:
                    fasta_id = header = f"gnl|proj|{name}"
                    attr = f"Name=proj:{name}"
                else:
                    attr = f"Name={name}"
            elif fmt == "genbank":
                if locus_tag_header:
                    header = f"{name} [locus_tag={tag}] [gene=x]"
                    attr = f"Name=other{n};locus_tag={rng.choice(['', 'PRJ:'])}{tag}"
                elif pseudo[name]:
                    header = fasta_id = name
                    attr = f"Name=other{n};locus_tag={name}"
                else:
                    prefix = rng.choice(["", "", "PRJ:"])
                    attr = f"Name={prefix}{encode(rng, name)}"
            elif fmt == "standard":
                attr = f"Name={encode(rng, name)}"
            elif fmt == "prodigal":
                header = f"{name} # 1 # 2 # 1 # ID={tag};partial=00;start_type=ATG"
                attr = f"ID={tag};partial={rng.choice(['00', '01'])}"
            elif fmt == "microscope":
                header = fasta_id = f"acc{n}|ID:{n + 100}|g{n}|"
                attr = f"ID={n + 100}"
            elif fmt == "pseudomonasdb":
                attr = f"Alias={name};locus=L{n}"
            elif fmt == "patric":
                if rng.random() < 0.6:
                    fasta_id = header = f"{name}|{tag}"
                    attr = f"ID={name};locus_tag={tag}"
                else:
                    attr = f"ID={name}"
            else:
                attr = f"ID={encode(rng, name)}"
            if rng.random() < 0.1:
                key, _, rest = attr.partition("=")
                value, sep, tail = rest.partition(";")
                attr = f'{key}="{value}"{sep}{tail}'
            if rng.random() < 0.5:
                attr = rng.choice(["note=a b;", "product=beta%2Dlactamase;", "gene=abc; ", " Note = x;"]) + attr
            if rng.random() < 0.3:
                attr += rng.choice([";product=p q", ";partial=true", ";gbkey=CDS", ";"])
            ids[name], headers[name], attributes[name] = fasta_id, header, attr

        rows = []
        for name, contig, start, stop, strand in loci:
            if name not in ids:
                continue
            type_ = "CDS" if pgap else "pseudogene" if pseudo[name] else rng.choice(["CDS", "CDS", "gene"])
            row = [gff_contig[contig], rng.choice(["src", "Protein Homology", "."]), type_, start, stop,
                   rng.choice([".", "12.5"]), strand, "0", attributes[name]]
            rows.append(row)
            if rng.random() < 0.2:  # the same locus twice (gene + CDS)
                rows.append(row[:2] + [row[2] if pgap or pseudo[name] else "gene"] + row[3:])
            if rng.random() < 0.05 and int(stop) - int(start) > 200:  # a second locus of the protein
                rows.append(row[:3] + [start, str(int(start) + 90)] + row[5:])
        if rng.random() < 0.3:
            rows.append([gff_contig[loci[0][1]], "src", "tRNA", "x", "y", ".", "?", ".", "Name=ignored"])
        if pgap and rng.random() < 0.5:
            rows.append([gff_contig[loci[0][1]], "src", "gene", "1", "9", ".", "+", ".", "Name=ignored"])
        rng.shuffle(rows)
        if defect:
            self.damage(rng, rows, proteins, ids, headers, contigs)

        self.proteins = [(headers[name], seq) for name, seq in proteins]
        self.contigs = [(fasta_contig.get(name, name), seq) for name, seq in contigs]
        lines = ["##gff-version 3"]
        for row in rows:
            if rng.random() < 0.05:
                lines.append(rng.choice(["# comment", "", "##sequence-region c 1 2"]))
            lines.append(rng.choice(["", "", " "]) + "\t".join(row))
        if fmt in ("prokka", "bakta") and rng.random() < 0.7:
            lines += ["##FASTA", ">c01", "ACGT"]
        self.gff = "\n".join(lines) + "\n"

    def damage(self, rng, rows, proteins, ids, headers, contigs):
        row = rng.choice([r for r in rows if r[2] in ("CDS", "gene", "pseudogene")])
        kind = rng.choice(["strand", "order", "zero", "number", "columns", "drop_row", "contig", "hex", "control",
                           "dup_protein", "empty_contig", "no_header_key", "conflict"])
        if kind == "strand":
            row[6] = "."
        elif kind == "order":
            row[3], row[4] = str(int(row[4]) + 1), row[3]
        elif kind == "zero":
            row[3] = "0"
        elif kind == "number":
            row[4] = row[4] + rng.choice(["x", ".5"])
        elif kind == "columns":
            del row[rng.choice([1, 5, 7])]
        elif kind == "drop_row":
            key = row[8]
            rows[:] = [r for r in rows if r[8] != key]
        elif kind == "contig":
            row[0] = "nowhere"
        elif kind == "hex":
            row[1] = "a%G1"
        elif kind == "control":
            row[1] = "a%00b" if rng.random() < 0.5 else "a\x01b"
        elif kind == "dup_protein":
            name, seq = proteins[0]
            proteins.append([name, seq])
        elif kind == "empty_contig":
            row[0] = "%20"
        elif kind == "no_header_key" and len(proteins) > 1:
            name = proteins[1][0]
            headers[name] = ids[name]
        elif kind == "conflict":
            self.pgap_flag = True
            if self.fmt in ("genbank", "pgap"):
                self.fmt = "prokka"

    def write(self, directory):
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "prot.fa").write_text("".join(f">{h}\n{s}\n" for h, s in self.proteins))
        (directory / "dna.fa").write_text("".join(f">{h}\n{s}\n" for h, s in self.contigs))
        (directory / "annot.gff").write_text(self.gff)
        if self.protein_only:
            (directory / "protein_only").write_text("")
        (directory / "args.txt").write_text(f"{self.fmt} {'--pgap' if self.pgap_flag else ''}\n")


def run_amrfinder(amr, db, directory):
    fmt, *flags = (directory / "args.txt").read_text().split()
    command = [str(amr / "amrfinder"), "-d", str(db), "-p", "prot.fa", "-g", "annot.gff", "-a", fmt, *flags,
               "--print_node", "--threads", "1"]
    if not (directory / "protein_only").exists():
        command += ["-n", "dna.fa"]
    result = subprocess.run(command, cwd=directory, capture_output=True, text=True,
                            env={**os.environ, "PATH": f"{amr}:{os.environ['PATH']}"})
    (directory / "amrfinder.err").write_text(result.stderr)
    (directory / "expected.tsv").write_text(result.stdout if result.returncode == 0 else "ERROR\n")
    return result.returncode == 0


def fixtures(amr, fixture, work):
    """Deterministic cases of the ten formats for the unit tests, with the report of amrfinder for each."""
    target = fixture.parent / "AmrGff"
    target.mkdir(exist_ok=True)
    db = build_db(amr, fixture, work)
    for index, fmt in enumerate(FORMATS):
        rng = random.Random(1000 + index)
        while True:
            case = Case(fixture, rng, fmt, False)
            if not case.protein_only and (fmt != "pgap" or case.lcl):
                break
        directory = work / "fixtures" / fmt
        case.write(directory)
        assert run_amrfinder(amr, db, directory), (fmt, (directory / "amrfinder.err").read_text())
        (target / f"{fmt}.gff").write_text(case.gff)
        # deflines only: the sequences are those of TestData/AmrFinder (identified by the last column)
        originals = {s: n for n, s in read_fasta(fixture / "prot.fa")} | {s: n for n, s in read_fasta(fixture / "dna.fa")}
        (target / f"{fmt}.ids").write_text("".join(f"P\t{h}\t{originals[s]}\n" for h, s in case.proteins)
                                           + "".join(f"C\t{h}\t{originals[s]}\n" for h, s in case.contigs))
        (target / f"{fmt}.args").write_text((directory / "args.txt").read_text())
        (target / f"{fmt}.expected.tsv").write_text((directory / "expected.tsv").read_text())


def organisms(amr, fixture, work, cases, seed):
    """`amrfinder --list_organisms` on random taxgroup / mutation / susceptible tables."""
    rng = random.Random(seed)
    base = build_db(amr, fixture, work)
    listing = []
    names = ["Escherichia", "escherichia", "Salmonella", "Vibrio_cholerae", "Vibrio_vulnificus", "Zymomonas", "Acinetobacter_baumannii",
             "Burkholderia_cepacia", "Staphylococcus_aureus", "_x", "Neisseria"]
    for i in range(cases):
        db = work / f"org{seed}_{i:03d}"
        shutil.copytree(base, db, dirs_exist_ok=True, symlinks=True)
        for table in ["taxgroup.tsv", "AMRProt-mutation.tsv", "AMRProt-susceptible.tsv"]:
            header = open(base / table).readline().rstrip("\n")
            width = len(header.split("\t"))
            rows = ["\t".join([rng.choice(names)] + ["1"] * (width - 1)) for _ in range(rng.randrange(0, 8))]
            (db / table).write_text("\n".join([header, *rows]) + "\n")
        result = subprocess.run([str(amr / "amrfinder"), "-d", str(db), "--list_organisms"], capture_output=True, text=True,
                                env={**os.environ, "PATH": f"{amr}:{os.environ['PATH']}"})
        assert result.returncode == 0, result.stderr
        (db / "expected_organisms.txt").write_text(result.stdout)
        listing.append(str(db))
    (work / "organisms.txt").write_text("\n".join(listing) + "\n")
    print(f"amrfinder --list_organisms: {len(listing)} databases; {work / 'organisms.txt'}")


def main():
    if sys.argv[1] == "organisms":
        amr, fixture, work = (Path(a).resolve() for a in sys.argv[2:5])
        organisms(amr, fixture, work, int(sys.argv[5]), int(sys.argv[6]))
        return
    if sys.argv[1] == "fixtures":
        fixtures(Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve(), Path(sys.argv[4]).resolve())
        return
    amr, fixture, work = (Path(a).resolve() for a in sys.argv[1:4])
    cases, seeds = int(sys.argv[4]), [int(s) for s in sys.argv[5:]]
    db = build_db(amr, fixture, work)
    listing, ok, failed = [], 0, 0
    for seed in seeds:
        rng = random.Random(seed)
        for i in range(cases):
            fmt = FORMATS[i % len(FORMATS)]
            directory = work / f"s{seed}_{i:04d}_{fmt}"
            Case(fixture, rng, fmt, rng.random() < 0.3).write(directory)
            if run_amrfinder(amr, db, directory):
                ok += 1
            else:
                failed += 1
            listing.append(str(directory))
    (work / "cases.txt").write_text("\n".join(listing) + "\n")
    print(f"amrfinder: {ok} reports, {failed} errors; {db}")


if __name__ == "__main__":
    main()

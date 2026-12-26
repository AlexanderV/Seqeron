#!/usr/bin/env python3
"""Runs the unmodified scripts for the results of Arriba v2.5.1 (directory scripts) and STAR-Fusion (util) on random input.

usage: python3 -I fusion_scripts_oracle.py <arriba/scripts> <STAR-Fusion> <work directory> [cases of each kind] [seed] | gzip -9n > fusion_scripts_oracle.jsonl.gz

One JSON object per line. Needs bash, awk, samtools and perl.
  table   fusions.tsv, GTF file and genome -> annotate_exon_numbers.sh, convert_fusions_to_vcf.sh (without and with the exon numbers)
  virus   SAM file and environment variables -> quantify_virus_expression.sh (without and with BAM index, both must agree); "headerLines": lines of the header that the script counts as mapped reads
  reads   SAM file and fusions.tsv -> extract_fusion-supporting_alignments.sh, the records of each BAM file
  cells   fusion_predictions.tsv -> starF_partition_final_by_sc.pl ("cells"), then column_exclusions.pl JunctionReads,SpanningFrags ("abridged"), as STAR-Fusion runs them; the order of cells and reads is random in the original, here both are sorted (stable, by byte)
All coordinates of the kind "table" have three digits, because annotate_exon_numbers.sh compares them as text.
"""
import json, os, random, shutil, subprocess, sys

scripts, star, work = sys.argv[1:4]
count = int(sys.argv[4]) if len(sys.argv) > 4 else 12
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 30
HEADER = ("#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\tsite1\tsite2\ttype\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\tconfidence\treading_frame\ttags\t"
          "retained_protein_domains\tclosest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\tdirection1\tdirection2\tfilters\tfusion_transcript\tpeptide_sequence\t"
          "read_identifiers")


def path(name):
    return os.path.join(work, name)


def write(name, lines):
    with open(path(name), "w", newline="\n") as f:
        f.write("".join(line + "\n" for line in lines))


def read(name):
    with open(path(name)) as f:
        return f.read().split("\n")[:-1]


def run(*command, env=None, accepted=0):
    result = subprocess.run(command, capture_output=True, text=True, cwd=work, env={"PATH": os.environ["PATH"], "LC_ALL": "C", **(env or {})})
    if result.returncode not in (0, accepted):
        raise SystemExit("%s: %d %s" % (" ".join(command), result.returncode, result.stderr[-2000:]))
    return result.stdout


def bases(r, n, alphabet="ACGT"):
    return "".join(r.choice(alphabet) for _ in range(n))


def fusion_row(r, breakpoints, transcripts=(".", "."), reads="."):
    sites = [r.choice(["CDS", "CDS/splice-site", "5'UTR", "3'UTR/splice-site", "UTR", "exon", "intron", "intergenic", "intergenic"]) for _ in range(2)]
    genes = ["G%d(%d),G%d(%d)" % (r.randrange(9), r.randrange(500), r.randrange(9), r.randrange(500)) if s == "intergenic" else r.choice(["ABC%d" % r.randrange(9), "HLA-A", "a.b_c"]) for s in sites]
    ids = ["." if s == "intergenic" else "ENSG%d" % r.randrange(99) for s in sites]
    strands = [r.choice("+-.") + "/" + r.choice("+-.") for _ in range(2)]
    inserted = bases(r, r.randrange(1, 9), "ACGTacgt")
    transcript = r.choice([".", "ACGt|GGc", "AC[gt]A...GT|%s|cc___GTA-C?" % inserted, "...G|%s|A" % inserted, "^A(CC)|%s|g$" % r.choice(["N?a", "a-C[g]T", inserted]), "AC|%s|G|%s|T" % (bases(r, 2), inserted)])
    return "\t".join(genes + strands + breakpoints + sites + ["translocation", "1", "2", "0", "5", ".", r.choice(["low", "medium", "high"]), ".", ".", ".", ".", "."] + ids + list(transcripts)
                     + [r.choice(["upstream", "downstream"]) for _ in range(2)] + [".", transcript, ".", reads])


def table_case(r, number):
    genome = [(name, bases(r, r.randrange(960, 999), "ACGTACGTACGTacgtN")) for name in r.sample(["chr1", "2", "X", "HLA-A*01:01:01", "NC_007605.1", "GL000219.1"], 4)]
    transcripts, gtf = [], []
    for t in range(6):
        contig, name = r.choice(genome)[0], r.choice(["ENST%d.%d", "tx%d-%d"]) % (t, r.randrange(1, 9))
        exons, at = [], r.randrange(110, 200)
        while at < 900:
            exons.append((at, at + r.randrange(0, 90)))
            at = exons[-1][1] + r.randrange(6, 120)
        transcripts.append((contig, name, exons))
        order = list(enumerate(exons, 1))
        r.shuffle(order)
        for i, (start, end) in order:
            key = r.choice(['exon_number "%d";', "exon_number %d;"]) % i
            attributes = ['gene_id "g%d";' % t, 'transcript_id "%s";' % name, key] if r.random() < 0.9 else ['transcript_id "%s";' % name]
            gtf.append("\t".join([contig, "x", r.choice(["exon", "exon", "exon", "exon", "CDS"]), str(start), str(end), ".", "+", ".", " ".join(attributes)]))
    rows = []
    for _ in range(0 if number == 0 else r.randrange(1, 12)):
        chosen = [r.choice(transcripts) for _ in range(2)]
        breakpoints = []
        for contig, _, exons in chosen:
            edge = r.choice(r.choice(exons))
            breakpoints.append("%s:%d" % (contig, min(955, max(102, edge + r.randrange(-6, 7) if r.random() < 0.8 else r.randrange(102, 955)))))
        rows.append(fusion_row(r, breakpoints, [t if r.random() < 0.9 else "." for _, t, _ in chosen]))
    write("genome.fa", [line for name, sequence in genome for line in [">" + name + " x"] + [sequence[i:i + 60] for i in range(0, len(sequence), 60)]])
    write("fusions.tsv", [HEADER] + rows)
    write("genes.gtf", gtf)
    for index in ("genome.fa.fai",):
        if os.path.exists(path(index)):
            os.remove(path(index))
    run("bash", os.path.join(scripts, "annotate_exon_numbers.sh"), "fusions.tsv", "genes.gtf", "exons.tsv")
    run("bash", os.path.join(scripts, "convert_fusions_to_vcf.sh"), "genome.fa", "fusions.tsv", "fusions.vcf")
    run("bash", os.path.join(scripts, "convert_fusions_to_vcf.sh"), "genome.fa", "exons.tsv", "exons.vcf")

    def vcf(name):
        return [line if not line.startswith("##reference=") else "##reference=file:///genome.fa" for line in read(name)]
    return {"genome": genome, "fusions": read("fusions.tsv"), "gtf": gtf, "exons": read("exons.tsv"), "vcf": vcf("fusions.vcf"), "exonVcf": vcf("exons.vcf")}


def make_bam(sam):
    write("in.sam", sam)
    run("samtools", "sort", "--no-PG", "-o", "in.bam", "in.sam")


def virus_case(r, number):
    genomes = {"chr1": bases(r, 1500), "NC_1.1": bases(r, r.choice([150, 400, 900]))}
    for i in range(2, r.randrange(4, 8)):
        if r.random() < 0.6:  # related strain
            parent = genomes[r.choice([g for g in genomes if g != "chr1"])]
            rate = r.choice([0.0, 0.02, 0.1, 0.2])
            strain = "".join(b if r.random() >= rate else r.choice("ACGT") for b in parent)
            genomes["%sC_%d.1" % (r.choice("AN"), i)] = strain[r.randrange(0, 40):]
        else:
            genomes[r.choice(["AC_%d.2", "NC_%d", "xNC_%d"]) % i] = bases(r, r.choice([300, 1200, 3000]))
    names = list(genomes)
    r.shuffle(names)
    for v in names:
        if r.random() < 0.3:  # tandem repeats
            at, unit = r.randrange(10, 60), bases(r, 2)
            genomes[v] = genomes[v][:at] + "".join(unit + r.choice(["", "", "A", "G"]) for _ in range(r.randrange(6, 12))) + genomes[v][at:]
    sam = ["@HD\tVN:1.6\tSO:unsorted"] + ["@SQ\tSN:%s\tLN:%d" % (v, len(genomes[v])) for v in names] + ["@PG\tID:x\tPN:x"] * (number % 2)
    depth = {v: r.choice([0, 3, 12, 40, 80]) for v in names}
    for i in range(r.randrange(60, 220)):
        contig = r.choices(names, [depth[v] + 0.01 for v in names])[0]
        length = r.randrange(10, 45)
        start = r.randrange(0, max(1, len(genomes[contig]) - 60)) if r.random() < 0.7 else r.randrange(0, 60)
        sequence = genomes[contig][start:start + length]
        length, cigar = len(sequence), "%dM" % len(sequence)
        if length < 10:
            continue
        kind = r.randrange(14)
        if kind == 0:
            cigar = "%dM%dS" % (length - 3, 3)
        elif kind == 1:
            cigar = "4M2I%dM" % (length - 6)
        elif kind == 2:
            cigar = "5M%dN%dM" % (7, length - 5)
        elif kind == 3:
            cigar = "5M1X%dM" % (length - 6)
        elif kind == 4:
            cigar = "5M2D%dM" % (length - 5)
        flag = r.choice([0, 16, 1 + 2 + 64, 1 + 2 + 16 + 128, 256 + 1 + 2 + 64, 1 + 64, 1 + 8 + 64, 1024 + 3 + 64, 4])
        sam.append("\t".join(["r%d" % i, str(flag), contig, str(start + 1), "255", cigar, "*", "0", "0", sequence, "*"]))
    environment = {} if number % 3 else {k: v for k, v in [("MAX_LENGTH", r.choice(["8", "20"])), ("MAX_SHARED_KMERS", r.choice(["0", "2.5", "60"])), ("MIN_COVERED_GENOME_PCT", r.choice(["0", "30"])),
                                                            ("MIN_COVERED_GENOME_BASES", r.choice(["1", "250"])), ("VIRAL_CONTIGS", r.choice(["C_", "^NC_"]))] if r.random() < 0.7}
    make_bam(sam)
    if os.path.exists(path("in.bam.bai")):
        os.remove(path("in.bam.bai"))
    script = os.path.join(scripts, "quantify_virus_expression.sh")
    run("bash", script, "in.bam", "virus.tsv", env=environment, accepted=141)  # 141: without an index nobody reads the output of its first "echo"
    result = read("virus.tsv")
    run("samtools", "index", "in.bam")
    if len(result) > 1:  # without any viral read the script fails with an index ("Region list is empty")
        run("bash", script, "in.bam", "virus.tsv", env=environment, accepted=141)  # 141: without an index nobody reads the output of its first "echo"
        if read("virus.tsv") != result:
            raise SystemExit("the index changes the result")
    header = [line for line in run("samtools", "view", "-F", "4", "-h", "in.bam").split("\n") if line.startswith("@") and not line.startswith("@SQ\t")]
    return {"sam": sam, "environment": environment, "headerLines": len(header), "virus": result}


def reads_case(r, number):
    contigs = [("2", 5000000), ("1", 9000000), ("chrX", 2500000)]
    sam = ["@SQ\tSN:%s\tLN:%d" % c for c in contigs]
    rows, near = [], []
    for _ in range(r.randrange(1, 5)):
        breakpoints = []
        for _ in range(2):
            contig, length = r.choice(contigs)
            breakpoints.append((contig, r.choice([5, 999999, 1000000, 1000001, r.randrange(1, length)])))
        if r.random() < 0.4:
            breakpoints[1] = (breakpoints[0][0], min(2400000, breakpoints[0][1] + r.randrange(0, 900000)))
        near += breakpoints
        rows.append(fusion_row(r, ["%s:%d" % b for b in breakpoints], reads=",".join(r.sample(["r%d" % i for i in range(12)], r.randrange(1, 8)))))
    if number == 0:
        rows.append(fusion_row(r, ["1:4000000", "2:3"]))
    lengths = dict(contigs)
    for _ in range(r.randrange(30, 80)):
        contig, position = r.choice(near)
        center = max(position, 1000000)
        position = r.choice([position + r.randrange(-50, 50), center + 1000000 + r.randrange(-1, 3), center - 1000000 - 10 + r.randrange(-2, 3), 2000000 + r.randrange(0, 3), r.randrange(1, lengths[contig])])
        position = min(max(position, 1), lengths[contig] - 200)
        flag, cigar = r.choice([(0, "10M"), (16, "10M"), (99, "4M90N6M"), (147, "2S8M"), (0, "5M1I4M"), (4, "*"), (69, "*"), (2048, "6M4H")])
        if cigar == "6M4H":
            sequence = bases(r, 6)
        else:
            sequence = bases(r, 10)
        line = "\t".join(["r%d" % r.randrange(14), str(flag), contig, str(position), "3", cigar, "*", "0", "0", sequence, "*"] + r.choice([[], ["NH:i:%d" % r.randrange(1, 3)]]))
        sam += [line] * (2 if r.random() < 0.1 else 1)
    make_bam(sam)
    run("samtools", "index", "in.bam")
    write("fusions.tsv", [HEADER] + rows)
    run("bash", os.path.join(scripts, "extract_fusion-supporting_alignments.sh"), "fusions.tsv", "in.bam", "out")
    records = [run("samtools", "view", "out_%d.bam" % (i + 1)).split("\n")[:-1] for i in range(len(rows))]
    return {"sam": sam[:len(contigs)] + run("samtools", "view", "in.bam").split("\n")[:-1], "fusions": [HEADER] + rows, "reads": records}


def cells_case(r, number):
    columns = ["#FusionName", "JunctionReadCount", "SpanningFragCount", "est_J", "est_S", "SpliceType", "LeftGene", "LeftBreakpoint", "RightGene", "RightBreakpoint", "JunctionReads", "SpanningFrags", "LargeAnchorSupport",
               "FFPM", "LeftBreakDinuc", "LeftBreakEntropy", "RightBreakDinuc", "RightBreakEntropy", "annots"]
    if number % 3 == 1:
        columns.remove("FFPM")
    cells = [bases(r, 6) + r.choice(["", "-1"]) for _ in range(5)] + ["", "a"]
    table = ["\t".join(columns)]

    def read_names(n):
        names = [r.choice(["&", "", ""]) + r.choice(cells) + "@" + bases(r, 4) + "@" + "r%d" % r.randrange(30) for _ in range(n)]
        return ",".join(names + r.sample(names, min(len(names), r.randrange(2))) + ([] if r.random() < 0.9 else ["noCell"]) + ([""] if r.random() < 0.05 else [])) or "."
    for i in range(0 if number == 0 else r.randrange(1, 9)):
        junction, spanning = read_names(r.choice([0, 1, 4, 9])), read_names(r.choice([0, 1, 4, 9]))
        values = {"#FusionName": "G%d--H" % r.randrange(3), "JunctionReads": junction, "SpanningFrags": spanning, "JunctionReadCount": str(junction.count(",") + 1), "SpanningFragCount": str(spanning.count(",") + 1),
                  "LeftBreakpoint": "chr1:%d:+" % i, "RightBreakpoint": "chr2:%d:-" % i, "annots": r.choice(["[]", '["INTRACHROMOSOMAL[chr1:0.1Mb]"]', "."])}
        table.append("\t".join(values.get(c, "v%d" % i) for c in columns))
    write("table.tsv", table)
    result = run("perl", os.path.join(star, "util/sc/starF_partition_final_by_sc.pl"), "table.tsv").split("\n")[:-1]
    write("deconvolved.tsv", result)
    abridged = run("perl", os.path.join(star, "util/column_exclusions.pl"), "deconvolved.tsv", "JunctionReads,SpanningFrags").split("\n")[:-1]
    header = result[0].split("\t")
    lists = [header.index("JunctionReads"), header.index("SpanningFrags")]
    lines = [line.split("\t") for line in result[1:]]
    for line in lines:
        for column in lists:
            line[column] = ",".join(sorted(line[column].split(",")))
    return {"table": table, "cells": ["\t".join(line) for line in [header] + sorted(lines, key=lambda line: line[1].encode())],
            "abridged": abridged[:1] + sorted(abridged[1:], key=lambda line: line.split("\t")[1].encode())}


if os.path.exists(work):
    shutil.rmtree(work)
os.makedirs(work)
for kind, make in [("table", table_case), ("virus", virus_case), ("reads", reads_case), ("cells", cells_case)]:
    for case in range(count):
        print(json.dumps({"kind": kind, "case": case, **make(random.Random("%d %s %d" % (seed, kind, case)), case)}, separators=(",", ":")))

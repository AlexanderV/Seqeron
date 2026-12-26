"""Merges the inputs and executed-oracle outputs of WP13 into the embedded test resources.
usage: combine13.py transcripts <dir written by select13.py> <out.gz> | strands <dir written by STRANDS=1 gen13.py> <out.gz> | pfam <real dir of real13.py> <out.gz> | eml4_alk <ea dir of real13.py> <out.gz>"""
import gzip, re, sys
kind, d, out = sys.argv[1:]
rd = lambda p: open(p).read().rstrip("\n").split("\n")
def write(head, sections):
    with open(out, "wb") as raw, gzip.GzipFile("", "wb", 9, raw, mtime=0) as z:
        z.write(("\n".join(["# " + h for h in head] + [l for n, rows in sections for l in ["@" + n] + rows]) + "\n").encode())
if kind == "transcripts":
    sel = rd(f"{d}/sorted.txt")
    write([
        "Synthetic genes (gen13.py 21 9000 and LANDMARKS=1 gen13.py 21 30000, cases chosen by select13.py). S, P: executed Arriba v2.5.1 (harness13.cpp); S from the build with id-ordered maps in get_transcripts.",
        "S id site5 site3 transcript5 transcript3 reading_frame domains; P id transcript5 transcript3 site5 site3 reading_frame peptide (pairs with transcribed 3' bases).",
        "A: executed AGFusion 1.5.0 (agf13.py, pyensembl 2.47.0): id transcript5 transcript3 location5 location3 coding_potential junction5 junction3 effect protein cds.",
        "C: the same run: id transcript5 transcript3 cdna_junction5 cdna_junction3 cdna."],
        [("genome", rd(f"{d}/genome.fa")), ("gtf", rd(f"{d}/genes.gtf")), ("domains", rd(f"{d}/domains.gff3")), ("cases", rd(f"{d}/cases.tsv")),
         ("S", [l[2:] for l in sel if l[0] == "S"]), ("P", [l[2:] for l in sel if l[0] == "P" and not l.endswith("\t-")]),
         ("A", [l[2:] for l in rd(f"{d}/agf.txt") if l[0] == "A" and not l.endswith("ERROR")]), ("C", [l[2:] for l in rd(f"{d}/agf.txt") if l[0] == "C"])])
elif kind == "strands":
    write([
        "Cases with given strands on the genes of fusion_transcripts_arriba_agfusion_oracle.tsv.gz (STRANDS=1 gen13.py 21 600), executed Arriba v2.5.1 (harness13.cpp, build with id-ordered maps in get_transcripts).",
        "cases: id gene5 gene3 position5 position3 (0-based) downstream5 downstream3 segments5 segments3 non_template_bases strand5 strand3; a strand is + - or . (predicted_strands_ambiguous).",
        "S id site5 site3 transcript5 transcript3 reading_frame domains; transcript3 also without transcript5."],
        [("cases", rd(f"{d}/cases.tsv")), ("S", [l[2:] for l in rd(f"{d}/sorted.txt")])])
elif kind == "pfam":
    write([
        "domains: excerpt (14 genes) of database/protein_domains_hg38_GRCh38_v2.5.1.gff3 of Arriba v2.5.1 (MIT License, Copyright Sebastian Uhrig);",
        "domains were obtained from Pfam (CC0; Finn RD et al. 2016, Nucleic Acids Res 44:D279-D285). genes: gene bounds of Ensembl release 116 (GRCh38).",
        "cases: gene5 position5 downstream5 gene3 position3 downstream3 retained_protein_domains, executed Arriba v2.5.1 (domreal13.cpp)."],
        [("genes", rd(f"{d}/genes.gtf")), ("domains", rd(f"{d}/domains.gff3")), ("cases", rd(f"{d}/dom_orig.tsv")[:900])])
elif kind == "eml4_alk":
    ids = ["ENST00000318522", "ENST00000402711", "ENST00000401738", "ENST00000389048", "ENST00000618119", "ENST00000453137", "ENST00000431873"]
    gff = [l for l in rd(f"{d}/genes.gff3") if l[0] == "#" or l.split("\t")[2] == "gene" or any("transcript:" + i in l for i in ids)]
    gff = [re.sub(r";(description|logic_name|assembly_name|constitutive|ensembl_end_phase|ensembl_phase|exon_id|rank|version|ccdsid|protein_id|transcript_support_level)=[^;]*", "", l) for l in gff]
    keep = lambda t: t[1] in ids and t[2] in ids
    P = [l[2:].split("\t") for l in rd(f"{d}/orig.txt") if l[0] == "P" and not l.endswith("\t-") and keep(l[2:].split("\t"))]
    write([
        "gff3: excerpt of the Ensembl release 116 gene models (GRCh38) of EML4 and ALK. cases: id gene5 gene3 position5 position3 (0-based) downstream5 downstream3.",
        "P: executed Arriba v2.5.1 (harness13.cpp) with the GRCh38 sequence of both genes: id transcript5 transcript3 reading_frame."],
        [("gff3", gff), ("cases", ["\t".join(l.split("\t")[:7]) for l in rd(f"{d}/cases.tsv")]), ("P", ["\t".join([p[0], p[1], p[2], p[5]]) for p in P])])

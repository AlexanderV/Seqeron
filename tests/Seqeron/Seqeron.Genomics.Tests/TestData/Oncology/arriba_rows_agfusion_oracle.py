"""AGFusion 1.5.0 on the output files of Arriba (B23, WP35 / A5-2): reads arriba_output_oracle.txt.gz, gives the rows of every case that has its input to AGFusion's own parser
(agfusion.parsers.Arriba) and runs agfusion.model.FusionTranscript for all isoform pairs of the two genes, as agfusion.model.Fusion does.
usage: python3 -I arriba_rows_agfusion_oracle.py <arriba_output_oracle.txt.gz> <work> <out.tsv.gz>
Lines: `case row transcript1 transcript2 location1 location2 bases5 offset3 cDNA` (row: number of the line in the table of remaining and then of discarded fusions, from 0), `... outside` when a breakpoint is
outside of its transcript, and before them `TRANSCRIPT case transcript start-end...` for every transcript with its exons. Not there: transcripts that pyensembl cannot represent (two genes, two contigs or strands,
exons that overlap) and the cases with `-G`, whose features have other names."""
import collections, gzip, logging, os, re, sys, types, warnings
warnings.simplefilter("ignore")
source, work, target = sys.argv[1:4]
from pyensembl import Genome
from agfusion import model, parsers
logging.disable(logging.CRITICAL)
model.FusionTranscript._annotate = lambda self: None  # needs AGFusion's SQLite database of domains
db, log = types.SimpleNamespace(logger=logging.getLogger("x")), logging.getLogger("x")
COMP = str.maketrans("ACGTMRWSYKVHDBN", "TGCAKYWSRMBDHVN")
def contig(name):
    name = name[3:] if name.startswith("chr") else name
    return "MT" if name == "M" else name
cases, case = [], None
for line in gzip.open(source, "rt", errors="surrogateescape"):
    kind, _, rest = line.rstrip("\n").partition(" ")
    if kind == "CASE": case = collections.defaultdict(list, number=rest); cases.append(case)
    elif case is not None: case[kind].append(rest)
out, count = [], collections.Counter()
for case in cases:
    n = case["number"]
    if not case["SAM"] or not case["DROW"] or any(a == "-G" for a in case["ARG"]): continue
    genome = {contig(l.split(" ")[0]): l.split(" ")[1].upper() for l in case["CONTIG"]}
    transcripts, where = {}, collections.defaultdict(set)
    for line in case["GTF"]:
        f = line.split("\t")
        a = dict(reversed(re.findall(r'(\w+) "([^"]*)"', f[8])))
        if f[2] != "exon" or "transcript_id" not in a or "gene_id" not in a: continue
        t = transcripts.setdefault(a["transcript_id"], (set(), set(), []))
        t[0].add((contig(f[0]), f[6], a["gene_id"])); t[1].add(a.get("gene_name", "")); t[2].append((int(f[3]), int(f[4])))
        where[a["gene_id"]].add((contig(f[0]), f[6]))
    directory = os.path.join(work, n); os.makedirs(directory, exist_ok=True)
    genes, gtf, fasta = collections.defaultdict(list), [], []
    for name, (keys, _, exons) in transcripts.items():
        exons.sort()
        if len(keys) > 1 or any(len(where[k[2]]) > 1 for k in keys) or any(k[0] not in genome for k in keys) or any(y[0] <= x[1] for x, y in zip(exons, exons[1:])):
            count["transcripts skipped"] += 1; continue
        genes[next(iter(keys))].append((name, exons))
    for (c, strand, gene), isoforms in genes.items():
        def row(feature, start, end, *ids):
            text = " ".join(f'{k} "{v}";' for k, v in zip(("gene_id", "transcript_id", "exon_number", "exon_id"), (gene, *ids)))
            gtf.append(f'{c}\tx\t{feature}\t{start}\t{end}\t.\t{strand}\t.\t{text} gene_name "{gene}"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";')
        row("gene", min(e[0][0] for _, e in isoforms), max(e[-1][1] for _, e in isoforms))
        for name, exons in isoforms:
            row("transcript", exons[0][0], exons[-1][1], name)
            for i, (a, b) in enumerate(exons if strand == "+" else exons[::-1], 1): row("exon", a, b, name, i, f"{name}_{i}")
            bases = "".join(genome[c][a - 1:b] for a, b in exons)
            fasta.append(f">{name}\n{bases if strand == '+' else bases.translate(COMP)[::-1]}\n")
    paths = [os.path.join(directory, x) for x in ("a.gtf", "t.fa", "fusions.tsv")]
    rows = [r for r in case["ROW"][1:] + case["DROW"][1:]]
    for path, text in zip(paths, ("\n".join(gtf) + "\n", "".join(fasta), "\n".join([case["DROW"][0]] + rows) + "\n")): open(path, "w", errors="surrogateescape").write(text)
    os.environ["PYENSEMBL_CACHE_DIR"] = os.path.join(directory, "cache")
    g = Genome(reference_name="syn", annotation_name="syn", gtf_path_or_url=paths[0], transcript_fasta_paths_or_urls=[paths[1]]); g.index()
    isoforms = collections.defaultdict(list)
    for t in g.transcripts():
        isoforms[t.gene_id].append(t); out.append(f"TRANSCRIPT\t{n}\t{t.id}\t" + " ".join(f"{e.start}-{e.end}" for e in sorted(t.exons, key=lambda e: e.start)))
    fusions = parsers.Arriba(paths[2], log).fusions
    assert len(fusions) == len(rows)
    for r, fusion in enumerate(fusions):
        five, three = isoforms.get(fusion["gene5prime"], []), isoforms.get(fusion["gene3prime"], [])
        count["rows"] += 1; count["rows with both genes"] += bool(five and three)
        p5, p3 = fusion["gene5prime_junction"], fusion["gene3prime_junction"]
        genes5, genes3 = (types.SimpleNamespace(junction=p, gene=types.SimpleNamespace(name=x)) for p, x in ((p5, fusion["gene5prime"]), (p3, fusion["gene3prime"])))
        for a in five:
            for b in three:
                inside = a.contains(a.contig, p5, p5) and b.contains(b.contig, p3, p3)
                f = model.FusionTranscript(transcript1=a, transcript2=b, gene5prime=genes5, gene3prime=genes3, db=db, predict_effect=inside)
                count["pairs" if inside else "outside"] += 1
                out.append("\t".join(map(str, [n, r, a.id, b.id] + ([f.effect_5prime, f.effect_3prime, f.transcript_cdna_junction_5prime, f.transcript_cdna_junction_3prime, f.cdna.seq] if inside else ["outside"]))))
with open(target, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as z:
    z.write(("# AGFusion 1.5.0 (pyensembl 2.47.0) on the lines of arriba_output_oracle.txt.gz: arriba_rows_agfusion_oracle.py\n" + "\n".join(out) + "\n").encode())
print(dict(count), len(out), "lines")

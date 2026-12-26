"""starfusion_annotator_oracle.txt.gz and starfusion_coding_effect_oracle.txt.gz: what STAR-Fusion writes about its fusions, by the unmodified scripts of STAR-Fusion, FusionAnnotator and ctat-genome-lib-builder on random input (see README.md).
gen_starfusion_output.py annotator|coding|eml4alk <STAR-Fusion dir> <FusionAnnotator dir> <ctat-genome-lib-builder dir> <out.txt.gz> [first case] [number of cases]
annotator: gtf_to_gene_spans.pl, index_blast_pairs.pl, build_fusion_annot_db_index.pl, FusionAnnotator.
coding, eml4alk: build_prot_info_db.pl, index_pfam_domain_info.pl, column_exclusions.pl, fusion_to_coding_region_effect.pl. Needs the Perl modules DB_File, JSON::XS and Carp::Assert."""
import gzip, os, random, re, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
SUITE = sys.argv[1]
SF, FA, CGL = map(os.path.abspath, sys.argv[2:5])
SYMBOLS = ["ABL1", "BCR", "KMT2A", "TP53", "IGH", "CRLF2", "HLA-A", "PAX5", "ETV6", "RUNX1", "ALK", "EML4", "ROS1", "CD74", "abl1L", "MT-ND1", "NUTM1", "BRD4"]
STOPS = ("TAA", "TAG", "TGA")
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")

def runner(tmp):
    env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0", LC_ALL="C")
    def run(*cmd, to=None):
        r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, env=env, cwd=tmp)
        if r.returncode: raise RuntimeError(f"{cmd}\n{r.stderr[-1500:]}")
        if to: open(to, "w").write(r.stdout)
        return r.stdout
    return run

def annotator_case(number):
    rng = random.Random(8_000_009 + number); out = []
    with tempfile.TemporaryDirectory() as tmp:
        run, path = runner(tmp), lambda name: os.path.join(tmp, name)
        contigs = rng.sample(["chr1", "chr2", "chr9", "chr22", "chrX", "9", "chrM", "GL000219.1"], rng.choice([1, 2, 2, 3])); genes, gtf = [], []
        for i in range(rng.randrange(6, 12)):
            symbol = rng.choice(genes)[0] if genes and rng.random() < .06 else rng.choice([s for s in SYMBOLS if s not in {g[0] for g in genes}])
            ident, contig, strand = f"ENSG{rng.randrange(10**5):05d}{i:02d}.{rng.randrange(1, 20)}", rng.choice(contigs), rng.choice("+-")
            start, end = (lambda s: (s, s + rng.choice([rng.randrange(1, 60), rng.randrange(500, 90_000)])))(rng.randrange(1, rng.choice([2_000, 400_000, 3_000_000])))
            near = [g for g in genes if g[2] == contig]
            if near and rng.random() < .5:   # touching, nested, one base apart, at the limit of the neighbour distance
                _, _, _, _, a, b = rng.choice(near); size = end - start
                start = max(1, rng.choice([b, b + 1, b - 1, b + rng.randrange(1, 90), a, a + rng.randrange(0, b - a + 1), a - size, a - size - 1, b + 5000, b + 5001, b + 100_000, b + 100_001])); end = rng.choice([start + size, max(start, b)])
            name, kind = f' gene_name "{symbol}";', rng.random()
            if kind < .12: name = rng.choice(["", f' gene_name "{ident}";', ' gene_name "";']); symbol = ident
            genes.append((symbol, ident, contig, strand, start, end)); middle = (start + end) // 2
            for t, (a, b) in enumerate([(start, middle), (rng.randrange(start, end + 1), end)] if rng.random() < .8 and end > start else [(start, end)]):
                gtf.append(f'{contig}\tHAVANA\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id "{ident}"; transcript_id "ENST{i}{t}.1"; gene_type "{rng.choice(["protein_coding", "lncRNA"])}";{name}')
            if rng.random() < .05: gtf.append(f'{rng.choice(contigs)}\tHAVANA\texon\t{end + 5}\t{end + 50}\t.\t{rng.choice("+-")}\t.\tgene_id "{ident}"; transcript_id "ENST{i}R.1";{name}')   # the last record of an identifier gives contig and strand
        open(path("a.gtf"), "w").write("\n".join(gtf) + "\n"); order = {}
        for line in gtf: order.setdefault(re.search(r'gene_id "([^"]+)"', line).group(1), len(order))   # gtf_to_gene_spans.pl prints in hash order and the last line with a symbol counts: put the lines into the order of the annotation
        spans = sorted(run("perl", f"{CGL}/util/gtf_to_gene_spans.pl", path("a.gtf")).splitlines(), key=lambda x: order[x.split("\t")[0]]); open(path("spans"), "w").write("\n".join(spans) + "\n")
        symbols = sorted({g[0] for g in genes}); pair = lambda: "--".join(rng.choices(symbols, k=2)); keys = []
        for _ in range(rng.randrange(0, 14)):
            key = rng.choice([pair, pair, lambda: rng.choice(symbols), lambda: rng.choice(["GONE", "GONE--" + symbols[0]])])()
            simple = rng.choice([".", "Mitelman", "ChimerKB;ChimerPub", '["Mitelman","ChimerKB"]', "BodyMap", "DGD_PARALOGS", "Oncogene", "0", "", "TUMOR tag:1 [x]"]); complex_ = rng.choice([".", None, "", '{"a":1}'])
            keys.append("\t".join([key, simple] + ([] if complex_ is None else [complex_])))
        open(path("keys"), "w").write("".join(k + "\n" for k in keys)); columns = ["#query_gene_acc", "target_gene_acc", "avg_per_id", "min_Evalue", "pct_query_len", "pct_target_len"]
        blast = ["\t".join(columns if rng.random() < .8 else columns[:2] + columns[4:] + columns[2:4])]; heads = blast[0].split("\t")
        for _ in range(rng.randrange(0, 6)):
            row = dict(zip(columns, [rng.choice(symbols), rng.choice(symbols), f"{rng.uniform(60, 100):.2f}", rng.choice(["0", "0.0", "1e-30", "3.2e-101"]), rng.choice(["25", "24.99", "80.1", "3"]), rng.choice(["25.0", "10", "24.999", "99"])])); blast.append("\t".join(row[h] for h in heads))
        with gzip.open(path("blast.gz"), "wt") as f: f.write("\n".join(blast) + "\n")
        os.makedirs(path("lib")); run("perl", f"{CGL}/util/index_blast_pairs.pl", path("lib/blast_pairs.idx"), path("blast.gz"))
        run("perl", f"{CGL}/util/build_fusion_annot_db_index.pl", "--gene_spans", path("spans"), "--out_db_file", path("lib/fusion_annot_lib.idx"), *(["--key_pairs", path("keys")] if keys else []))
        names = [pair() for _ in range(14)] + [k.split("\t")[0] for k in keys if "--" in k] + [b.split("\t")[0] + "--" + b.split("\t")[1] for b in blast[1:]]
        for _ in range(4):
            a, b, c = rng.choices(symbols, k=3); names.append(rng.choice([f"{a},{b}--{c}", f"{c}--{a},{b}", f"{a}::{b}", f"id7|{a}--{b}", f"x|y|{a}--{b}", f"{a}--{b}--{c}", f"{a},,{b}--{c},", f",{a}--{b}", f"{a}-{b}", f"{a}--", f"--{b}", "0--" + b, f"{a}----{b}", f"NONE--{b}"]))
        open(path("fusions"), "w").write("".join(x + "\n" for x in ["#FusionName\tother"] + [n + "\tz" for n in names])); limit, both = rng.choice([100_000, 100_000, 5_000, 0]), rng.random() < .25
        result = run("perl", f"{FA}/FusionAnnotator", "--genome_lib_dir", path("lib"), "--annotate", path("fusions"), *(["--max_neighbor_dist", limit] if limit != 100_000 else []), *(["--include_reciprocal"] if both else [])).split("\n")[1:-1]
        assert len(result) == len(names)
        out += [f"CASE\t{number}\t{limit}\t{int(both)}"] + ["GTF\t" + x for x in gtf] + ["KEY\t" + x for x in keys] + ["BLAST\t" + x for x in blast] + ["NAME\t" + r.replace("\tz", "", 1) for r in result]
    return out

def coding_gene(rng, i, base, strand):
    """exons (genome order) from base on, bases of the transcript, coding range [c0, c1) with the stop codon in transcript coordinates, length of the stop codon"""
    exons, position = [], base
    for _ in range(rng.choice([1, 2, 3, 4, 5, 6])):
        length = rng.choice([1, 2, 3, 4, 5]) if rng.random() < .12 else rng.randrange(12, 90); exons.append((position, position + length - 1)); position += length + rng.randrange(3, 60)
    total = sum(b - a + 1 for a, b in exons); bases = rng.choices("ACGT", k=total)
    if rng.random() < .06 or total < 12: return exons, bases, 0, 0, 0
    lead = rng.choice([0, 0, 1, 2]) if rng.random() < .3 else 0; c0 = rng.choice([0, rng.randrange(0, max(1, total // 3))]); codons = (total - c0 - lead) // 3; codons -= rng.randrange(0, max(1, codons // 3))
    if codons < 2: return exons, bases, 0, 0, 0
    coding = [rng.choice([c for c in ("".join(x) for x in (rng.choices("ACGT", k=3) for _ in range(9))) if c not in STOPS] or ["GCC"]) for _ in range(codons)]
    if not lead and rng.random() < .9: coding[0] = "ATG"
    stop = 3 if rng.random() < .85 else 0
    if stop: coding[-1] = rng.choice(STOPS)
    if rng.random() < .04: coding[rng.randrange(codons // 2, codons)] = rng.choice(STOPS)   # an early stop: the original skips some of these isoforms
    text = "".join(coding); bases[c0 + lead:c0 + lead + len(text)] = text; return exons, bases, c0, c0 + lead + len(text), stop

HEAD = "#FusionName JunctionReadCount SpanningFragCount est_J est_S SpliceType LeftGene LeftBreakpoint RightGene RightBreakpoint JunctionReads SpanningFrags LargeAnchorSupport FFPM LeftBreakDinuc LeftBreakEntropy RightBreakDinuc RightBreakEntropy annots".split()

def tables(run, path, table):
    """fusion_predictions.tsv (header and rows, different pairs of breakpoints) through column_exclusions.pl and fusion_to_coding_region_effect.pl"""
    open(path("full.tsv"), "w").write("".join("\t".join(x) + "\n" for x in table)); run("perl", f"{SF}/util/column_exclusions.pl", path("full.tsv"), "JunctionReads,SpanningFrags", to=path("abridged.tsv"))
    effect = lambda *more: run("perl", f"{FA}/util/fusion_to_coding_region_effect.pl", "--fusions", path("abridged.tsv"), "--genome_lib_dir", path("lib"), *more).split("\n")[:-1]
    out = ["FULL\t" + x for x in open(path("full.tsv")).read().split("\n")[:-1]] + ["ABRIDGED\t" + x for x in open(path("abridged.tsv")).read().split("\n")[:-1]]
    width = len(table[0]) - 2; best = effect(); everything = effect("--show_all"); assert best[0] == everything[0] and len(best) == len(table)
    out += ["EFFECTHEAD\t" + best[0]] + [f"BEST\t{i}\t" + "\t".join(x.split("\t")[width:]) for i, x in enumerate(best[1:])]; row = {x[7] + "\t" + x[9]: i for i, x in enumerate(table[1:])}
    left, right = (best[0].split("\t").index(h) for h in ("LeftBreakpoint", "RightBreakpoint"))
    return out + sorted(f"ALL\t{row[x[left] + chr(9) + x[right]]}\t" + "\t".join(x[width:]) for x in (y.split("\t") for y in everything[1:]))

def eml4_alk():
    """the exon fusions E2;A20 to E20;A20 with the Ensembl 116 gene models in eml4_alk_ensembl116_arriba_oracle.tsv.gz and the sequence of GRCh38 (from rest.ensembl.org). Every gene has its own contig from 1 kb before the gene on; bases outside of the CDS are N."""
    with gzip.open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "eml4_alk_ensembl116_arriba_oracle.tsv.gz"), "rt") as f: lines = [x.rstrip("\n").split("\t") for x in f]
    lines, cases = ([x for x in lines if len(x) == n] for n in (9, 7)); genes, owner, contigs, gtf = {}, {}, {}, []
    for x in lines:
        if x[2] == "gene": g = re.search("Name=([^;]+)", x[8]).group(1); genes[re.search("ID=gene:([^;]+)", x[8]).group(1)] = (g, int(x[3]) - 1000, x[6], int(x[4]) + 1000)
        if x[2] == "mRNA": owner[re.search("ID=transcript:([^;]+)", x[8]).group(1)] = re.search("Parent=gene:([^;]+)", x[8]).group(1)
    first = {g: a for g, a, _, _ in genes.values()}; strand = {g: s for g, _, s, _ in genes.values()}; ident = {v[0]: k for k, v in genes.items()}
    for g, a, _, b in genes.values():
        text = subprocess.run(["curl", "-sSf", "-m", "60", "-A", "Seqeron-review/1.0", "-H", "Content-Type: text/plain", f"https://rest.ensembl.org/sequence/region/human/2:{a + 1}..{b}:1"], capture_output=True, text=True, check=True).stdout.strip(); assert len(text) == b - a
        contigs["chr" + g] = [text, bytearray(b"N" * len(text))]
    for x in lines:
        if x[2] in ("exon", "CDS"):
            t = re.search("Parent=transcript:([^;]+)", x[8]).group(1); g = genes[owner[t]][0]; a, b = int(x[3]) - first[g], int(x[4]) - first[g]; text, masked = contigs["chr" + g]
            gtf.append(f'chr{g}\tensembl\t{x[2]}\t{a}\t{b}\t.\t{x[6]}\t.\tgene_id "{owner[t]}"; transcript_id "{t}"; gene_name "{g}";')
            if x[2] == "CDS": masked[a - 1:b] = text[a - 1:b].encode()
    place = lambda g, p: f"chr{g}:{int(p) + 1 - first[g]}:{strand[g]}"
    rows = [[f"{a}--{b}", "5", "2", "5.00", "2.00", "ONLY_REF_SPLICE", f"{a}^{ident[a]}", place(a, p), f"{b}^{ident[b]}", place(b, q), "r1,r2,r3,r4,r5", "s1,s2", "YES_LDAS", "0.1234", "GT", "1.5000", "AG", "1.6000", name] for name, a, b, p, q, _, _ in cases if name.startswith("E")]
    with tempfile.TemporaryDirectory() as tmp:
        run, path = runner(tmp), lambda name: os.path.join(tmp, name); os.makedirs(path("lib")); contigs = {c: m.decode() for c, (_, m) in contigs.items()}
        open(path("ref.fa"), "w").write("".join(f">{c}\n{s}\n" for c, s in contigs.items())); open(path("a.gtf"), "w").write("\n".join(gtf) + "\n")
        run("perl", f"{CGL}/util/build_prot_info_db.pl", "--gtf", path("a.gtf"), "--genome_fa", path("ref.fa"), "--out_prefix", path("lib/ref_annot"))
        return ["CASE\tEML4-ALK\t0"] + [f"CONTIG\t{c}\t{s}" for c, s in contigs.items()] + ["GTF\t" + x for x in gtf] + tables(run, path, [HEAD] + rows)

def coding_case(number):
    rng = random.Random(9_000_011 + number); out = []
    with tempfile.TemporaryDirectory() as tmp:
        run, path = runner(tmp), lambda name: os.path.join(tmp, name); contigs = {}; models = []; os.makedirs(path("lib"))
        for contig in rng.sample(["chr1", "chr2", "chr9", "chr22", "chrX"], 2):
            position, pieces = rng.randrange(1, 30), []
            for _ in range(rng.choice([2, 3])):
                i = len(models); strand = rng.choice("+-"); exons, bases, c0, c1, stop = coding_gene(rng, i, position, strand); position = exons[-1][1] + rng.randrange(20, 90)
                sense = [p for a, b in exons for p in range(a, b + 1)]
                if strand == "-": sense.reverse()
                pieces += [(p, x if strand == "+" else x.translate(COMPLEMENT)) for p, x in zip(sense, bases)]
                symbol = rng.choice([s for s in SYMBOLS if s not in {m["symbol"] for m in models}]); ident = f"ENSG{rng.randrange(10**5):05d}{i:02d}.{rng.randrange(1, 9)}"
                models.append(dict(symbol=symbol, ident=ident, contig=contig, strand=strand, exons=exons, coding=set(sense[c0:c1 - stop]), stop=set(sense[c1 - stop:c1]) if stop else set(), start=set(sense[c0:c0 + 3]) if c1 else set(), named=rng.random() < .9))
            text = rng.choices("ACGT", k=position)
            for p, x in pieces: text[p - 1] = x
            for _ in range(2): p = rng.randrange(len(text)); text[p:p + 25] = [x.lower() for x in text[p:p + 25]]
            if rng.random() < .3: text[rng.randrange(len(text))] = "N"
            contigs[contig] = "".join(text)
        records = []   # (gene, transcript, line)
        def pieces_of(exons, wanted):
            for a, b in exons:
                hit = sorted(p for p in wanted if a <= p <= b)
                if hit: yield hit[0], hit[-1]
        for i, m in enumerate(models):
            style = rng.choice(["separate", "separate", "separate", "inside", "none"]); starts = rng.random() < .5
            for t in range(rng.choice([1, 1, 2, 3])):
                used = m["exons"] if t == 0 else [e for e in m["exons"] if rng.random() < .75] or m["exons"][:1]; name = f"ENST{i}{t}.2"
                def add(kind, a, b): records.append((i, name, f'{m["contig"]}\tHAVANA\t{kind}\t{a}\t{b}\t.\t{m["strand"]}\t.\tgene_id "{m["ident"]}"; transcript_id "{name}";' + (f' gene_name "{m["symbol"]}";' if m["named"] else "")))
                for a, b in used: add("exon", a, b)
                for a, b in pieces_of(used, m["coding"] | (m["stop"] if style == "inside" else set())): add("CDS", a, b)
                if style != "none":
                    for a, b in pieces_of(used, m["stop"]): add("stop_codon", a, b)
                if starts and m["start"] <= {p for a, b in used for p in range(a, b + 1)}:
                    for a, b in pieces_of(used, m["start"]): add("start_codon", a, b)
        open(path("ref.fa"), "w").write("".join(f">{c} x\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for c, s in contigs.items()))
        while True:   # an isoform whose reading frame is not found also removes the first isoform of its gene, which is a random one: such isoforms stay in genes with one isoform only
            open(path("a.gtf"), "w").write("\n".join(r[2] for r in records) + "\n"); run("perl", f"{CGL}/util/build_prot_info_db.pl", "--gtf", path("a.gtf"), "--genome_fa", path("ref.fa"), "--out_prefix", path("lib/ref_annot"))
            stored = {x[1:] for x in open(path("lib/ref_annot.cds")).read().split("\n") if x.startswith(">")}; lost = {(g, t) for g, t, line in records if "\tCDS\t" in line and t not in stored}; lost = {(g, t) for g, t in lost if len({r[1] for r in records if r[0] == g}) > 1}
            if not lost: break
            records = [r for r in records if (r[0], r[1]) not in lost]
        proteins = dict(re.findall(r">(\S+)\n(.*)\n", open(path("lib/ref_annot.cds")).read())); pfam = ["#                                       --- full sequence ---", "# target name        accession"]
        for t, cds in proteins.items():
            for _ in range(rng.choice([0, 1, 2, 3])):
                a = rng.randrange(1, max(2, len(cds) // rng.choice([1, 3]))); b = a + rng.randrange(0, max(1, len(cds) // 3)); e = rng.choice(["4.5e-42", "0.00031", "7.3e-21", "1"])
                pfam.append(f"{rng.choice(['Pkinase', 'SH2', 'BTG', 'zf-C2H2'])}  PF0{rng.randrange(1000, 9999)}.9  116 {t}    -   158   3.8e-42  142.7   0.0   1   1   {e}   4.5e-42  142.4   0.0     1   115     {a}   {b}     9   122 0.99 A domain family")
        if rng.random() < .3: pfam.insert(rng.randrange(2, len(pfam) + 1), "SH2 PF00017.9 77 cut")
        use_pfam = rng.random() < .8 and len(pfam) > 2
        if use_pfam:
            with gzip.open(path("pfam.gz"), "wt") as f: f.write("\n".join(pfam) + "\n")
            run("perl", f"{CGL}/util/index_pfam_domain_info.pl", "--pfam_domains", path("pfam.gz"), "--genome_lib_dir", path("lib"))
        # the table fusion_predictions.tsv
        head = HEAD
        rows, ffpm = [], rng.random() < .9
        def breakpoint(m, left):
            exons = m["exons"]; coding = sorted(m["coding"] | m["stop"]); e = rng.choice(exons); kind = rng.random()
            p = e[1] if (m["strand"] == "+") == left else e[0]
            if kind < .75 and coding: p = rng.choice(coding)
            elif kind < .82 and coding: p = rng.choice([coding[0], coding[-1]])
            elif kind < .88: p = rng.choice(e)
            elif kind < .91: p = rng.randrange(exons[0][0], exons[-1][1] + 9)
            return f'{m["contig"]}:{p}:{m["strand"] if rng.random() < .95 else "-" if m["strand"] == "+" else "+"}'
        for r in range(rng.randrange(5, 9)):
            a, b = rng.sample(models, 2); label = lambda m: m["symbol"] if m["named"] else m["ident"]; gene = lambda m: (f'{m["symbol"]}^{m["ident"]}' if m["named"] else m["ident"]) if rng.random() < .96 else rng.choice([m["ident"], label(m), "GONE^ENSG9"])
            j, s = rng.choice([1, 2, 12, 104]), rng.choice([0, 1, 7, 33]); names = lambda n, x: ",".join(sorted(f"{x}{k}" for k in rng.sample(range(99), min(n, 5)))) or "."; terms = [float(f"{rng.uniform(0, 30):.4f}") for _ in range(2)]
            row = [f"{label(a)}--{label(b)}", j, s, f"{j * rng.random():.2f}", f"{s * rng.random():.2f}", rng.choice(["ONLY_REF_SPLICE", "INCL_NON_REF_SPLICE"]), gene(a), breakpoint(a, True), gene(b), breakpoint(b, False), names(j, "r"), names(s, "s"), rng.choice(["YES_LDAS", "NO_LDAS"]), f"{sum(terms):.15g}",
                rng.choice(["GT", "gt", "AA"]), f"{rng.uniform(0, 2):.4f}", "AG", f"{rng.uniform(0, 2):.4f}", rng.choice([".", "Mitelman;INTERCHROMOSOMAL[chr1--chr2]", "INTRACHROMOSOMAL[chr1:0.10Mb]"])]; rows.append([str(x) for x in row])
        rows = list({(x[7], x[9]): x for x in rows}.values()); keep = [i for i, h in enumerate(head) if ffpm or h != "FFPM"]
        out += [f"CASE\t{number}\t{int(use_pfam)}"] + [f"CONTIG\t{c}\t{s}" for c, s in contigs.items()] + ["GTF\t" + r[2] for r in records] + (["PFAM\t" + x for x in pfam] if use_pfam else [])
        out += tables(run, path, [[x[i] for i in keep] for x in [head] + rows])
    return out

if __name__ == "__main__":
    first, count = (int(x) for x in (sys.argv[6:8] if len(sys.argv) > 7 else (0, 100)))
    if SUITE == "eml4alk": cases = [eml4_alk()]
    else:
        with ProcessPoolExecutor(3) as pool: cases = list(pool.map({"annotator": annotator_case, "coding": coding_case}[SUITE], range(first, first + count)))
    title = {"annotator": "FusionAnnotator", "coding": "fusion_to_coding_region_effect.pl and column_exclusions.pl", "eml4alk": "fusion_to_coding_region_effect.pl for EML4-ALK, Ensembl 116 and GRCh38"}[SUITE]
    data = ("\n".join([f"# {title} (gen_starfusion_output.py {SUITE}; review 2026-09, B23 WP29)"] + [x for c in cases for x in c]) + "\n").encode()
    with open(sys.argv[5], "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z: z.write(data)

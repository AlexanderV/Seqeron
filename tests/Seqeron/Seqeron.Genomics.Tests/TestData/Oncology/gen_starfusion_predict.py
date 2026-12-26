"""starfusion_predict_oracle.txt.gz: STAR-Fusion from Chimeric.out.junction to the final table, by the unmodified scripts of STAR-Fusion, FusionFilter and ctat-genome-lib-builder on random input (see README.md).
gen_starfusion_predict.py <STAR-Fusion dir> <FusionFilter dir> <ctat-genome-lib-builder dir> <AnnotFilterRule.pm> <out.txt.gz> [first case] [number of cases] [FusionAnnotator dir]
Commands in the order of the driver STAR-Fusion: STAR-Fusion.map_chimeric_reads_to_genes, .handle_multimapping_reads, .predict, .filter, incorporate_FFPM_into_final_report.pl, append_breakpoint_junction_info.pl,
filter_by_annotation_rules.pl, filter_likely_RT_artifacts.pl, filter_by_min_FFPM.pl; before them gtf_to_exon_gene_records.pl and gtf_to_gene_spans.pl of the library builder. The column annots is a random value per
fusion name. With the last argument (starfusion_chain_oracle.txt.gz) FusionAnnotator writes it, with a library that index_blast_pairs.pl and build_fusion_annot_db_index.pl make from random tables. Needs the Perl modules Set::IntervalTree and JSON::XS, and samtools."""
import gzip, io, json, os, random, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
SF, FF, CGL, RULE = map(os.path.abspath, sys.argv[1:5]); FA = os.path.abspath(sys.argv[8]) if len(sys.argv) > 8 else None
SYMBOLS = ["ABL1", "BCR", "KMT2A", "TP53", "IGH", "CRLF2", "HLA-A", "PAX5", "ETV6", "RUNX1", "ALK", "EML4", "ROS1", "CD74", "abl1L", "MT-ND1"]
ANNOTS = [".", ".", ".", ".", ".", '["Mitelman"]', '["ChimerKB","BodyMap"]', '["DGD_PARALOGS"]', '["INTERCHROMOSOMAL[chr9--chr22]"]']
NUM_TOTAL = r'''local $/; open(my $f, "<", $ARGV[0]) or die; my $c = <$f>; $c =~ /(sub get_num_total_rnaseq_frags \{.*?\n\}\n)/s or die; my $s = $1; $/ = "\n"; our @MIN_STAR_MAJOR_MINOR_VERSION = (2, 7, 8, "a"); use Carp; eval "$s; 1" or die $@; print get_num_total_rnaseq_frags($ARGV[1]);'''

def flip(strand): return "-" if strand == "+" else "+"

def gene_models(rng, contigs):
    """GTF lines; genes = (symbol, id, contig, strand, exons)"""
    genes, gtf = [], []
    for i in range(rng.randrange(7, 12)):
        symbol = rng.choice(genes)[0] if genes and rng.random() < .08 else rng.choice([s for s in SYMBOLS if s not in {g[0] for g in genes}])
        ident, contig, strand = f"ENSG{rng.randrange(10**5):05d}{i:02d}.{rng.randrange(1, 20)}", rng.choice(list(contigs)), rng.choice("+-")
        exons, position = [], 0
        for _ in range(rng.choice([1, 2, 3, 4, 5, 6])):
            length = rng.choice([1, 2, 3, 4]) if rng.random() < .08 else rng.randrange(20, 160)
            exons.append((position, position + length - 1)); position += length + rng.randrange(4, 260)
        span, limit = exons[-1][1] + 1, len(contigs[contig])
        if span > limit - 40: exons = exons[:1]; span = exons[-1][1] + 1
        near = [g for g in genes if g[2] == contig]
        start = rng.randrange(1, 24) if rng.random() < .03 else limit - span + 1 - rng.randrange(0, 12) if rng.random() < .05 else rng.randrange(20, limit - span)
        if near and rng.random() < .15: start = max(16, min(limit - span, rng.choice(near)[4][0][0] + rng.randrange(-300, 300)))
        exons = [(a + start, b + start) for a, b in exons]; genes.append((symbol, ident, contig, strand, exons)); copies = [contig]
        if rng.random() < .04: copies += [c for c in contigs if c.removeprefix("chr") != contig.removeprefix("chr") and len(contigs[c]) >= exons[-1][1]][:1]   # one identifier, same coordinates on two contigs (pseudoautosomal genes)
        name, kind = f' gene_name "{symbol}";', rng.random()
        if kind < .1: name = "" if kind < .05 else f' gene_name "{ident}";'; genes[-1] = (ident,) + genes[-1][1:]   # no symbol, or the identifier as symbol
        for copy, where in enumerate(copies):
            for t in range(rng.choice([1, 1, 2, 3])):
                used = [e for e in exons if t == 0 or rng.random() < .7] or exons[:1]
                if t and rng.random() < .6:
                    k = rng.randrange(len(used)); a, b = used[k]
                    if b - a > 12: used[k] = rng.choice([(a + rng.randrange(1, 9), b), (a, b - rng.randrange(1, 9))])
                for a, b in used: gtf.append(f'{where}\tHAVANA\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id "{ident}"; transcript_id "ENST{i}{t}{copy}.1";{name}')
        if rng.random() < .05:   # the identifier also has exons on the other strand
            shift = rng.randrange(1, 40)
            for a, b in exons: gtf.append(f'{contig}\tHAVANA\texon\t{a + shift}\t{b + shift}\t.\t{flip(strand)}\t.\tgene_id "{ident}"; transcript_id "ENST{i}R.1";{name}')
    return genes, gtf

def segment(rng, at_right, brk, anchor):
    """(start, CIGAR) of a chimeric segment whose last (at_right) or first aligned base is brk; the block at the breakpoint has `anchor` bases"""
    ops = [(anchor, "M")]
    for _ in range(rng.choice([0, 0, 0, 1, 1, 2])):
        gap = rng.choice(["N", "N", "D", "I", "p", "p"])
        ops += [({"N": rng.randrange(4, 250), "D": rng.randrange(1, 4), "I": rng.randrange(1, 4), "p": rng.randrange(-40, 60)}[gap], gap), (rng.choice([1, 2]) if rng.random() < .05 else rng.randrange(5, 60), "M")]
    if at_right: ops.reverse()
    near, far = [(rng.randrange(5, 70), "S")] if rng.random() < .9 else [], [(rng.randrange(1, 9), rng.choice("SH"))] if rng.random() < .15 else []
    text = (far + ops + near) if at_right else (near + ops + far)
    start = brk - sum(n for n, o in ops if o in "MNDp") + 1 if at_right else brk
    return start, "".join(f"{n}{o}" for n, o in text)

def junction_lines(rng, contigs, genes, old, groups):
    lines, number = [], 0
    def end3(g, exon): return exon[1] if g[3] == "+" else exon[0]
    def end5(g, exon): return exon[0] if g[3] == "+" else exon[1]
    def alignment(ca, sa, pa, cb, sb, pb, kind):
        """donor segment ends at pa on strand sa, acceptor segment begins at pb on strand sb"""
        anchor = lambda: rng.choice([24, 25, 25, 26]) if rng.random() < .3 else rng.randrange(8, 70)
        for _ in range(30):
            (ra, xa), (rb, xb) = segment(rng, sa == "+", pa, anchor()), segment(rng, sb == "-", pb, anchor())
            if min(ra, rb) > 0: break
        else: return None
        return [ca, pa + (1 if sa == "+" else -1), sa, cb, pb - (1 if sb == "+" else -1), sb, kind, rng.choice([0, 0, 0, 1, 3]), rng.choice([0, 0, 0, 2]), None, ra, xa, rb, xb]
    def fusion():
        steady = rng.random() < .75; a, b = rng.sample(genes, 2); ea, eb = rng.choice(a[4]), rng.choice(b[4]); shift = lambda: 0 if steady else rng.choice([0, 0, 1, -2, 3, -7])
        return a, b, end3(a, ea) + shift(), end5(b, eb) + shift()
    def read(f, spanning, antisense):
        a, b, pa, pb = f; kind = -1 if spanning else rng.choice([0, 1, 1, 1, 2])
        if spanning:
            pa -= rng.randrange(-9, 120) * (1 if a[3] == "+" else -1); pb += rng.randrange(-9, 120) * (1 if b[3] == "+" else -1)
        return alignment(b[2], flip(b[3]), pb, a[2], flip(a[3]), pa, kind) if antisense else alignment(a[2], a[3], pa, b[2], b[3], pb, kind)
    fusions = [fusion() for _ in range(rng.randrange(6, 11))]
    if rng.random() < .6: a, b, pa, pb = fusions[0]; fusions.append((a, b, pa + rng.randrange(-6, 7), pb + rng.randrange(-6, 7)))   # a neighbouring breakpoint of the same pair
    reads = []
    for f in fusions:
        only = rng.random() < .2   # spanning evidence only
        for spanning, count in ((False, 0 if only else rng.choice([1, 2, 3, 4, 5, 7])), (True, rng.randrange(4, 10) if only else rng.choice([0, 1, 1, 2, 3, 6]))): reads += [[read(f, spanning, rng.random() < .3)] for _ in range(count)]
    reads += [[read(fusion(), rng.random() < .4, rng.random() < .5)] for _ in range(6)]
    for r in reads:
        for _ in range(rng.choice([1, 2, 3]) if rng.random() < .12 else 0):   # multimapping read: more alignments
            other = rng.random()
            if other < .5 and r[0]: r.append(read(rng.choice(fusions), r[0][6] == -1, rng.random() < .3))
            elif other < .8: r.append(read(fusion(), rng.random() < .4, False))
            else:
                (ca, sa), (cb, sb) = ((c, len(contigs[c])) for c in rng.choices(list(contigs), k=2)); r.append(alignment(ca, rng.choice("+-"), rng.randrange(90, sa - 90), cb, rng.choice("+-"), rng.randrange(90, sb - 90), rng.choice([-1, 1])))
    rng.shuffle(reads); names = []
    for r in reads:
        r = [x for x in r if x and all(0 < x[i] <= len(contigs[x[c]]) + 5 for i, c in ((1, 0), (4, 3)))]
        name = rng.choice(names) if names and rng.random() < .03 else f"r{number}" + rng.choice(["", "", "", "", "", "/1", "/2"]); number += 1; names.append(name); group = rng.choice(groups)
        if lines and rng.random() < .08: r = [list(rng.choice(lines)[:14])] + r[1:]   # duplicate of another read
        for x in r:
            x = [str(v) for v in x]; x[9] = name
            lines.append(x[:14] + ([group] if old and group else []) + ([] if old else [str(len(r)), "150", str(rng.randrange(60, 140)), str(rng.randrange(100, 151)), "148", str(rng.randrange(2)), group]))
    return lines

def one_case(number):
    rng = random.Random(7_000_003 + number); out = []
    with tempfile.TemporaryDirectory() as tmp:
        root, lib = os.path.join(tmp, "STAR-Fusion"), os.path.join(tmp, "lib"); os.makedirs(root); os.makedirs(lib); util = os.path.join(root, "util")
        for source, name in ((os.path.join(SF, "util"), "util"), (os.path.join(SF, "PerlLib"), "PerlLib"), (FF, "FusionFilter")): shutil.copytree(source, os.path.join(root, name), ignore=shutil.ignore_patterns(".git", "testing"))
        shutil.copy(RULE, os.path.join(lib, "AnnotFilterRule.pm")); env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0", LC_ALL="C")
        path = lambda name: os.path.join(tmp, name); table = lambda name: [x.split("\t") for x in open(name).read().split("\n")[:-1]]
        def run(*cmd, to=None, stdin=None):
            r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, env=env, cwd=tmp, input=stdin)
            if r.returncode: raise RuntimeError(f"{cmd}\n{r.stderr[-1500:]}")
            if to: open(to, "w").write(r.stdout)
            return r.stdout
        # the genome library
        contigs = {c: "".join(rng.choices("ACGT", k=rng.randrange(2500, 6000))) for c in (["chr1", "1", "chr9"] if number % 8 == 3 else rng.sample(["chr1", "chr2", "chr9", "chr22", "chrX", "chr7", "chr10", "chr17", "chrM"], 3))}
        for c in contigs:
            for _ in range(3):
                s = rng.randrange(len(contigs[c]) - 200); word = contigs[c][s:s + rng.randrange(20, 200)]; contigs[c] = contigs[c][:s] + (word.lower() if rng.random() < .7 else rng.choice(["N" * 5, "R", "GT", "AG"])) + contigs[c][s:]
        genes, gtf = gene_models(rng, contigs)
        for _, _, c, strand, exons in genes:   # most introns are GT..AG
            for a, b in exons:
                if rng.random() < .85 and a > 3 and b + 2 <= len(contigs[c]):
                    left, right = ("AG", "GT") if strand == "+" else ("AC", "CT"); contigs[c] = contigs[c][:a - 3] + left + contigs[c][a - 1:b] + right + contigs[c][b + 2:]
        open(os.path.join(lib, "ref_annot.gtf"), "w").write("\n".join(gtf) + "\n")
        open(os.path.join(lib, "ref_genome.fa"), "w").write("".join(f">{c}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n" for c, s in contigs.items()))
        records = run("perl", f"{CGL}/util/gtf_to_exon_gene_records.pl", os.path.join(lib, "ref_annot.gtf")); run("sort", "-k", "1,1", "-k4,4g", "-k5,5g", stdin=records, to=path("sorted"))
        run("uniq", path("sorted"), to=os.path.join(lib, "ref_annot.gtf.mini.sortu"))
        # gtf_to_gene_spans.pl prints in hash order and the last line with a symbol counts: put the lines into the order of the annotation
        order = {}
        for line in gtf: order.setdefault(re.search(r'gene_id "([^"]+)"', line).group(1), len(order))
        spans = sorted(run("perl", f"{CGL}/util/gtf_to_gene_spans.pl", os.path.join(lib, "ref_annot.gtf")).splitlines(), key=lambda x: order[x.split("\t")[0]])
        open(os.path.join(lib, "ref_annot.gtf.gene_spans"), "w").write("\n".join(spans) + "\n"); symbols = sorted({g[0] for g in genes})
        pairs = sorted({"--".join(rng.sample(symbols, 2)) for _ in range(rng.choice([1, 3, 12]))}); similar = {}
        for _ in range(rng.choice([1, 1, 2, 4])):
            a, b = sorted(rng.sample(symbols, 2)); where = lambda s: sorted((lambda e: (max(1, e[0] - rng.randrange(20)), max(e[0], e[1] - rng.randrange(-20, 20))))(rng.choice(next(g for g in genes if g[0] == s)[4])) for _ in range(rng.choice([1, 2])))
            similar[f"{a}--{b}"] = {"gene_A": a, "coords_A": where(a), "gene_B": b, "coords_B": where(b)}
        store = 'my ($file) = @ARGV; my $h = TiedHash->new({ create => $file }); while (<STDIN>) { chomp; my ($k, $v) = split /\\t/; $h->store_key_value($k, $v); }'
        if FA:   # the library tables as the library builder makes them
            blast = ["#query_gene_acc\ttarget_gene_acc\tavg_per_id\tmin_Evalue\tpct_query_len\tpct_target_len"] + ["\t".join(p.split("--") + [f"{rng.uniform(60, 100):.2f}", "1e-30", rng.choice(["25", "80.1", "24.9"]), rng.choice(["3", "24.99", "99"])]) for p in pairs]
            with gzip.open(path("blast.gz"), "wt") as f: f.write("\n".join(blast) + "\n")
            run("perl", f"{CGL}/util/index_blast_pairs.pl", os.path.join(lib, "blast_pairs.idx"), path("blast.gz"))
        else: run("perl", "-I", f"{SF}/PerlLib", "-MTiedHash", "-e", store, os.path.join(lib, "blast_pairs.idx"), stdin="".join(f"{p}\t1\n" for p in pairs))
        run("perl", "-I", f"{SF}/PerlLib", "-MTiedHash", "-e", store, os.path.join(lib, "trans.blast.align_coords.align_coords.dbm"), stdin="".join(f"{k}\t{json.dumps(v)}\n" for k, v in similar.items()))
        # the junction file
        old = number % 5 == 4; groups = rng.choice([["GRPundef"], ["GRPundef"], ["sA", "sB"], ["GRPundef", "sA", "1x"]]) if not old else rng.choice([[""], [""], ["sA", "sB"]])
        header = "chr_donorA brkpt_donorA strand_donorA chr_acceptorB brkpt_acceptorB strand_acceptorB junction_type repeat_left_lenA repeat_right_lenB read_name start_alnA cigar_alnA start_alnB cigar_alnB num_chim_aln max_poss_aln_score non_chim_aln_score this_chim_aln_score bestall_chim_aln_score PEmerged_bool readgrp".split()
        lines = junction_lines(rng, contigs, genes, old, groups); total = rng.choice([10**5, 10**6, 3 * 10**6, 10**7]); dups, percent, promiscuity, dist, ffpm = rng.random() < .2, rng.choice([50, 50, 50, 25, 100, 49]), rng.choice([10, 10, 2]), rng.choice([5, 5, 2]), rng.choice([0.1, 0.1, 1])
        if percent == 100: percent = 99
        least = rng.choice([1, 0])   # --min_junction_reads
        fuzz = ["--brktp_fuzz_dist"] if rng.random() < .15 else []   # an option without a value in the original: the distance becomes 1
        text = ["\t".join(x) for x in lines]
        if not old:   # lines that the original drops: barcodes of STARsolo (23 columns, 22 without a read group), a truncated line
            for _ in range(rng.choice([0, 0, 1, 2])): k = rng.randrange(len(text) + 1); x = rng.choice(lines); text.insert(k, "\t".join(rng.choice([x[:9] + ["solo"] + x[10:] + ["ACGT", "TTTT"], x[:9] + ["solo"] + x[10:20] + ["ACGT", "TTTT"], x[:13]])))
        raw = ([] if old else ["\t".join(header)]) + text + ([] if old else ["# 2.7.11b   STAR --outReadsUnmapped None", f"# Nreads {total}\tNreadsUnique {total - 7}\tNreadsMulti 7"])
        open(path("Chimeric.out.junction"), "w").write("\n".join(raw) + "\n"); fragments = 0 if old else int(run("perl", "-e", NUM_TOTAL, f"{SF}/STAR-Fusion", path("Chimeric.out.junction")))
        # STAR-Fusion.map_chimeric_reads_to_genes takes 21 columns only, the scripts after it also the older 14 or 15: fill up the columns for the first script and take them out again
        padded = path("Chimeric.out.junction") if not old else path("padded")
        if old: open(padded, "w").write("\n".join("\t".join(x) for x in [header] + [x[:14] + ["0"] * 6 + (x[14:] or ["GRPundef"]) for x in lines]) + "\n")
        run("perl", f"{util}/STAR-Fusion.map_chimeric_reads_to_genes", "--genome_lib_dir", lib, "-J", padded, "-O", path("mapped"), "--CPU", rng.choice([1, 1, 3])); mapped = table(path("mapped"))
        if old: open(path("mapped"), "w").write("\n".join("\t".join(x[:14] + (x[20:21] if len(lines[i]) == 15 else []) + x[21:]) for i, x in enumerate(mapped)) + "\n")
        run("perl", f"{util}/STAR-Fusion.handle_multimapping_reads", "-J", path("mapped"), "--genome_lib_dir", lib, "--filt_file", path("fail"), "-M", percent, to=path("pass"))
        run("perl", f"{util}/STAR-Fusion.predict", "-J", path("pass"), "-O", path("sf"), *(["--no_remove_dups"] if dups else []), *fuzz); head, *rows = table(path("sf.fusion_candidates.preliminary"))
        # candidates with equal score and breakpoints come in hash order: order them by gene; the read names are a set
        names = lambda x: ",".join(sorted(x.split(","))); rows = [x[:8] + [names(x[8]), names(x[9])] + x[10:] for x in rows]
        rank, seen = {}, 0
        for x in rows: rank.setdefault((4 * int(x[1]) + int(x[2]), x[5], x[7]), len(rank))
        assert [rank[4 * int(x[1]) + int(x[2]), x[5], x[7]] for x in rows] == sorted(rank[4 * int(x[1]) + int(x[2]), x[5], x[7]] for x in rows)
        rows.sort(key=lambda x: (rank[4 * int(x[1]) + int(x[2]), x[5], x[7]], x[4], x[6])); prefix = path("sf")
        run("perl", f"{util}/STAR-Fusion.filter", "--fusion_preds", f"{prefix}.fusion_candidates.preliminary", "-J", path("Chimeric.out.junction"), "--tmpdir", tmp, "--min_junction_reads", least, "--min_sum_frags", 2, "--require_LDAS", 1, "--max_promiscuity", promiscuity,
            "--min_pct_dom_promiscuity", 20, "--min_novel_junction_support", 3, "--min_alt_pct_junction", 10.0, "--aggregate_novel_junction_dist", dist, "--min_spanning_frags_only", 5, "--genome_lib_dir", lib, "--out_prefix", prefix, "-d")
        dump = next(path(x) for x in ("F2.remove_minor_isoforms.reEM.fusions", "F.remove_minor_isoforms.fusions") if os.path.exists(path(x))); score = {(x[2], x[3]): x[6] for x in table(dump)}   # -d: the fusions of each stage with the result of score_fusion
        final = f"{prefix}.fusion_candidates.preliminary.filtered"
        if fragments: run("perl", f"{util}/incorporate_FFPM_into_final_report.pl", final, fragments, to=final + ".FFPM"); final += ".FFPM"
        run("perl", f"{util}/append_breakpoint_junction_info.pl", final, lib, to=path("spliced")); splice_head, *spliced = table(path("spliced"))
        # the same script on every preliminary candidate: breakpoints that the filter removes
        run("perl", f"{util}/append_breakpoint_junction_info.pl", f"{prefix}.fusion_candidates.preliminary", lib, to=path("prespliced")); info = {(x[5], x[7]): x[11:15] for x in table(path("prespliced"))[1:]}
        annots = {name: rng.choice(ANNOTS) for name in sorted({x[0] for x in rows})}; keys = []
        if FA:
            keys = [f"{k}\t{rng.choice(['Mitelman', 'ChimerKB;ChimerPub', 'BodyMap', 'DGD_PARALOGS', 'Oncogene', '.'])}\t." for k in sorted({x[0] for x in rows}) + symbols if rng.random() < .3]; open(path("keys"), "w").write("".join(k + "\n" for k in keys))
            run("perl", f"{CGL}/util/build_fusion_annot_db_index.pl", "--gene_spans", os.path.join(lib, "ref_annot.gtf.gene_spans"), "--out_db_file", os.path.join(lib, "fusion_annot_lib.idx"), *(["--key_pairs", path("keys")] if keys else []))
            run("perl", f"{FA}/FusionAnnotator", "--genome_lib_dir", lib, "--annotate", path("spliced"), to=path("annotated"))
        else: open(path("annotated"), "w").write("\n".join("\t".join(x) for x in [splice_head + ["annots"]] + [x + [annots[x[0]]] for x in spliced]) + "\n")
        final = path("annotated")
        run("perl", f"{root}/FusionFilter/util/filter_by_annotation_rules.pl", "--fusions", final, "--genome_lib_dir", lib); final += ".annot_filter.pass"
        run("perl", f"{util}/filter_likely_RT_artifacts.pl", "--fusions", final, "--genome_lib_dir", lib); final += ".RTartifact.pass"
        if fragments: run("perl", f"{util}/filter_by_min_FFPM.pl", final, ffpm); final += f".minFFPM.{ffpm}.pass"
        # the record of the case
        out.append(f"CASE\t{number}\t{percent}\t{int(dups)}\t{fragments}\t{promiscuity}\t{dist}\t{ffpm}\t{least}\t{1 if fuzz else 5}\t{len(text) - len(mapped)}"); out += [f"CONTIG\t{c}\t{s}" for c, s in contigs.items()] + ["GTF\t" + x for x in gtf] + ["SPAN\t" + "\t".join(x.split("\t")[:6]) for x in spans]
        out += ([f"BLAST\t{x}" for x in blast] + [f"KEY\t{x}" for x in keys] if FA else [f"PAIR\t{p}" for p in pairs]) + ["SIM\t" + "\t".join([v["gene_A"], v["gene_B"]] + [",".join(f"{a}-{b}" for a, b in v[k]) for k in ("coords_A", "coords_B")]) for v in similar.values()] + ["JUNC\t" + x for x in raw]
        hits = lambda text: "." if text == "." else ";".join(f'{h["gene_id"]}|{h["delta"]}|{h["sense_or_antisense"][0]}|{h["exon"]["orient"]}|{h["pt_align"]}|{h["anchor_length"]}|{h["chr"]}' for h in json.loads(text))
        out += [f"HITS\t{hits(x[-2])}\t{hits(x[-1])}" for x in mapped]; failed = open(path("fail")).read().split("\n")
        out += [f"FAIL\t{failed[i + 1].split(chr(9))[9]}\t{x[1:]}" for i, x in enumerate(failed) if x.startswith("#")]
        out += ["PRE\t" + "\t".join(x + info[x[5], x[7]]) for x in rows] + ([] if FA else [f"ANNOT\t{k}\t{v}" for k, v in annots.items()]); head, *rows = open(final).read().split("\n")[:-1]; out += ["HEAD\t" + head] + ["OUT\t" + x for x in rows] + [f"SCORE\t{score[x[7], x[9]]}" for x in (y.split("\t") for y in rows)]
    return out

def attempt(number):
    try: return one_case(number)
    except RuntimeError as e:   # append_breakpoint_junction_info.pl stops at a breakpoint less than 14 bases from the start of a contig ("Coordinates must be > 0")
        if "append_breakpoint" in str(e): return None
        raise RuntimeError(f"case {number}: {e}")

if __name__ == "__main__":
    first, count = (int(x) for x in (sys.argv[6:8] if len(sys.argv) > 7 else (0, 30)))
    with ProcessPoolExecutor(4) as pool: cases = list(pool.map(attempt, range(first, first + count)))
    print(f"{sum(c is not None for c in cases)} cases, {sum(c is None for c in cases)} stopped in append_breakpoint_junction_info.pl", file=sys.stderr)
    data = ("\n".join([f"# STAR-Fusion from Chimeric.out.junction to fusion_predictions.tsv (gen_starfusion_predict.py; review 2026-09, B23 WP{29 if FA else 20})"] + [x for c in cases if c for x in c]) + "\n").encode()
    with open(sys.argv[5], "wb") as f, gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z: z.write(data)

"""starfusion_table_oracle.tsv.gz: the final STAR-Fusion table (fusion_predictions.tsv), written by the unmodified STAR-Fusion / FusionFilter scripts from random candidate tables (see README.md).
gen_starfusion_table.py <STAR-Fusion dir> <FusionFilter dir> <AnnotFilterRule.pm> <out.tsv.gz>
Order of the commands: STAR-Fusion (driver) after STAR-Fusion.predict. Two steps of the driver need a genome and an annotation database and are replaced by column look-ups: append_breakpoint_junction_info.pl
(Left/RightBreakDinuc, Left/RightBreakEntropy) and FusionAnnotator (annots)."""
import gzip, io, os, random, shutil, subprocess, sys, tempfile
sf, ff, rule = map(os.path.abspath, sys.argv[1:4])
rng = random.Random(20261227); tmp = tempfile.TemporaryDirectory(); root = os.path.join(tmp.name, "STAR-Fusion"); lib = os.path.join(tmp.name, "lib"); os.makedirs(root); os.makedirs(lib)
for source, name in ((os.path.join(sf, "util"), "util"), (os.path.join(sf, "PerlLib"), "PerlLib"), (ff, "FusionFilter")): shutil.copytree(source, os.path.join(root, name), ignore=shutil.ignore_patterns(".git"))
shutil.copy(rule, os.path.join(lib, "AnnotFilterRule.pm"))
env = dict(os.environ, PERL_HASH_SEED="0", PERL_PERTURB_KEYS="0")
def run(*cmd, to=None):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, env=env, cwd=tmp.name)
    if r.returncode: raise SystemExit(f"{cmd}\n{r.stderr[-1500:]}")
    if to: open(to, "w").write(r.stdout)
GENES = ["ABL1", "BCR", "KMT2A", "TP53", "IGH", "CRLF2", "HLA-A", "PAX5", "ETV6", "RUNX1"]
IDS = {g: [f"{g}^ENSG{1000 + i}.1", f"{g}^ENSG{2000 - i}.3"] for i, g in enumerate(GENES)}
ANNOTS = [".", ".", ".", ".", '["Mitelman"]', '["ChimerKB","BodyMap"]', '["DGD_PARALOGS"]', '["INTERCHROMOSOMAL[chr9--chr22]"]']
DINUC = [("GT", "AG"), ("GT", "AG"), ("GT", "AG"), ("GC", "AG"), ("AA", "TT")]
IN = "#FusionName JunctionReadCount SpanningFragCount SpliceType LeftGene LeftBreakpoint RightGene RightBreakpoint JunctionReads SpanningFrags LargeAnchorSupport".split()
ADDED = "LeftBreakDinuc LeftBreakEntropy RightBreakDinuc RightBreakEntropy annots".split()
out = ["# STAR-Fusion final table oracle (gen_starfusion_table.py; review 2026-09, B23 WP16). CASE = fragments max_promiscuity aggregate_novel_junction_dist min_FFPM; SPAN = gene chr lend rend; PAIR = blast_pairs entry;",
       "# IN = candidate row (columns of <prefix>.fusion_candidates.preliminary, then the five columns that the driver appends later); HEAD / OUT = header and rows of fusion_predictions.tsv."]
for case in range(12):
    total, promiscuity, dist, ffpm = [(1000000, 10, 5, 0.1), (50000000, 3, 5, 0.1), (0, 10, 5, 0.1), (3000000, 10, 2, 1)][case % 4]
    prefix = os.path.join(tmp.name, f"c{case}"); out.append(f"CASE\t{total}\t{promiscuity}\t{dist}\t{ffpm}")
    spans = [(g, rng.choice(["chr1", "chr9"]), s := rng.randrange(1000, 900000), s + rng.randrange(5000, 200000)) for g in GENES]
    pairs = sorted({"--".join(rng.sample(GENES, 2)) for _ in range(4)})
    open(os.path.join(lib, "ref_annot.gtf.gene_spans"), "w").write("".join(f"{g}\t{c}\t{a}\t{b}\t+\t{g}\n" for g, c, a, b in spans))
    idx = os.path.join(lib, "blast_pairs.idx")
    if os.path.exists(idx): os.remove(idx)
    run("perl", "-I", os.path.join(ff, "lib"), "-MTiedHash", "-e", 'my $h = TiedHash->new({ create => shift }); $h->store_key_value($_, "1") for @ARGV;', idx, *pairs)
    out += ["\t".join(map(str, ("SPAN",) + s)) for s in spans] + [f"PAIR\t{p}" for p in pairs]
    rows, added, seen = [], {}, set(); reads = 0
    while len(rows) < 32:
        a, b = rng.sample(GENES, 2) if rng.random() < .8 else rng.choice([("BCR", "ABL1"), ("IGH", "CRLF2"), ("ETV6", "RUNX1")])
        left = f"chr{rng.choice([1, 9])}:{rng.choice([100, 102, 104, 109, 400])}:{rng.choice('+-')}"; right = f"chr{rng.choice([5, 22])}:{rng.choice([500, 503, 505, 900])}:{rng.choice('+-')}"
        la, rb = rng.choice(IDS[a]), rng.choice(IDS[b])
        if (la, left, rb, right) in seen: continue
        seen.add((la, left, rb, right)); nj = rng.choice([0, 1, 2, 3, 4, 6, 9]); ns = rng.choice([0, 0, 1, 2, 3, 5])
        names = [f"read{reads + k}" for k in range(nj + ns)]; reads += nj + ns
        names = [n if rng.random() > .3 else f"read{rng.randrange(reads + 1)}" for n in names]; names = list(dict.fromkeys(names)); jr, fr = names[:nj], names[nj:]
        rng.shuffle(jr)
        rows.append([f"{a}--{b}", len(jr), len(fr), rng.choice(["ONLY_REF_SPLICE", "INCL_NON_REF_SPLICE"]), la, left, rb, right, ",".join(jr) or ".", ",".join(fr) or ".", rng.choice(["YES_LDAS", "YES_LDAS", "NO_LDAS"])])
        d = rng.choice(DINUC) if jr else ("?", "?")
        added.setdefault((left, right), [d[0], f"{rng.uniform(0.5, 2):.4f}", d[1], f"{rng.uniform(0.5, 2):.4f}"]); added.setdefault(f"{a}--{b}", rng.choice(ANNOTS))
    # the best-supported row again under the other gene id of the same symbol: only LeftGene breaks the tie
    twin = max((r for r in rows if (IDS[r[0].split("--")[0]][r[4].endswith(".1")], r[5], r[6], r[7]) not in seen), key=lambda r: r[1] * 4 + r[2]); rows.append(twin[:4] + [IDS[twin[0].split("--")[0]][twin[4].endswith(".1")]] + twin[5:])
    extra = lambda name, left, right: added[left, right] + [added[name]]
    out += ["\t".join(map(str, ["IN"] + r + extra(r[0], r[5], r[7]))) for r in rows]
    open(prefix, "w").write("\n".join("\t".join(map(str, r)) for r in [IN] + rows) + "\n"); open(prefix + ".junctions", "w").write("chr_donorA\n")
    util = os.path.join(root, "util")
    run("perl", f"{util}/STAR-Fusion.filter", "--fusion_preds", prefix, "-J", prefix + ".junctions", "--tmpdir", tmp.name, "--min_junction_reads", 1, "--min_sum_frags", 2, "--require_LDAS", 1, "--max_promiscuity", promiscuity,
        "--min_pct_dom_promiscuity", 20, "--min_novel_junction_support", 3, "--min_alt_pct_junction", 10.0, "--aggregate_novel_junction_dist", dist, "--min_spanning_frags_only", 5, "--genome_lib_dir", lib, "--out_prefix", prefix)
    table = prefix + ".fusion_candidates.preliminary.filtered"
    if total: run("perl", f"{util}/incorporate_FFPM_into_final_report.pl", table, total, to=table + ".FFPM"); table += ".FFPM"
    head, *body = [x.split("\t") for x in open(table).read().splitlines()]; at = {n: i for i, n in enumerate(head)}
    open(prefix + ".wAnnot", "w").write("\n".join("\t".join(x) for x in [head + ADDED] + [r + extra(r[at["#FusionName"]], r[at["LeftBreakpoint"]], r[at["RightBreakpoint"]]) for r in body]) + "\n"); table = prefix + ".wAnnot"
    run("perl", os.path.join(root, "FusionFilter/util/filter_by_annotation_rules.pl"), "--fusions", table, "--genome_lib_dir", lib); table += ".annot_filter.pass"
    run("perl", f"{util}/filter_likely_RT_artifacts.pl", "--fusions", table, "--genome_lib_dir", lib); table += ".RTartifact.pass"
    if total: run("perl", f"{util}/filter_by_min_FFPM.pl", table, ffpm); table += f".minFFPM.{ffpm}.pass"
    head, *body = open(table).read().splitlines(); out += ["HEAD\t" + head] + ["OUT\t" + x for x in body]
    print(f"case {case}: {len(rows)} candidates, {len(body)} fusions", file=sys.stderr)
buffer = io.BytesIO()
with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as z: z.write(("\n".join(out) + "\n").encode())
open(sys.argv[4], "wb").write(buffer.getvalue())

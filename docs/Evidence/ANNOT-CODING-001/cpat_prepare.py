"""Prepare clean-room CPAT training / held-out sets from GENCODE or Ensembl (open access) FASTA.

usage: python3 -I cpat_prepare.py [--organism human] pc_transcripts.fa.gz lncRNA_transcripts.fa.gz OUT_DIR          (GENCODE: human, mouse)
       python3 -I cpat_prepare.py --organism fly|zebrafish --format ensembl cdna.all.fa.gz cds.all.fa.gz ncrna.fa.gz OUT_DIR
  The split salt is "seqeron-cpat-<organism>-v1:" (human keeps the F66 salt, so the human sets are unchanged).
  Ensembl format: coding = transcript_biotype protein_coding in cdna.all whose cds.all sequence is found inside the cdna
  sequence (the CDS offset is recovered by string search) and is complete (rule below); non-coding = ncrna.fa records whose
  transcript_biotype is in LNC_BIOTYPES and whose length >= LNC_MIN_LEN (the GENCODE lncRNA definition: > 200 nt, no CDS);
  when the training non-coding set is smaller than the coding one the CODING side is subsampled instead (equal class sizes).

       python3 -I cpat_prepare.py --organism zebrafish --format multi [--ensembl CDNA CDS NCRNA GTF] [--refseq RNA CDS_FROM_GENOMIC GFF ASSEMBLY_REPORT]
              [--noncode FASTA TSV BED] [--refseq-curated-only] [--no-overlap-filter] --cluster-with ens,refseq,noncode OUT_DIR       (B11 F76, locus split)
  multi format (zebrafish F76): each source supplies candidate transcripts (+ genomic gene extents and exons). The held-out side is
  decided per LOCUS CLUSTER = connected component of the extents of ALL annotated genes of all biotypes of the sources named in
  --cluster-with (either strand, any biotype; so isoforms, duplicates in the two annotations, antisense / overlapping genes of one locus
  fall on the same side); salt "seqeron-cpat-<organism>-locus-v1:", cluster id = canonical chromosome + ":" + first start.
  One transcript per same-class same-strand overlapping locus (longest CDS / longest transcript) over the selected sources, so no gene
  is counted twice. Non-coding transcripts that share exon sequence with a protein-coding transcript of ANY loaded annotation on the same
  strand are dropped (GENCODE definition of lncRNA; switch off with --no-overlap-filter). No filter on ORF length (CPAT paper: none).

Rules (all constants below):
  * coding  = protein-coding transcripts whose annotated CDS (header 'CDS:a-b', 1-based inclusive) is complete:
              length % 3 == 0, first codon ATG, last codon TAA/TAG/TGA, no internal stop; one transcript per gene
              (the longest CDS; ties: lexicographically smallest transcript id);
  * noncoding = lncRNA transcripts, one per gene (the longest; ties: smallest transcript id);
  * sequences with characters other than A,C,G,T,N are dropped;
  * the training non-coding set is subsampled to the size of the training coding set (CPAT trains on equal class sizes):
    transcripts ordered by sha256(SPLIT_SALT + "nc:" + transcript id), the first N kept;
  * the gene -> split assignment is sha256(SPLIT_SALT + gene id without version) -> held-out when the first
    4 bytes (big-endian) % 5 == 0, so no gene (isoform family) appears in both sets.
Outputs: train_coding_mrna.fa, train_coding_cds.fa, train_noncoding.fa, test_coding_mrna.fa, test_noncoding.fa,
         prepare_report.json (counts, sha256 of every output).
"""
import sys, os, gzip, json, hashlib, re

SPLIT_SALT = "seqeron-cpat-human-v1:"   # overwritten from --organism in main()
LNC_BIOTYPES = {"ncRNA", "lincRNA", "antisense", "sense_intronic", "sense_overlapping", "processed_transcript",
                "3prime_overlapping_ncrna", "bidirectional_promoter_lncrna", "lncRNA"}
LNC_MIN_LEN = 200
SEQ_K, SEQ_SAMPLE, SEQ_IDENTITY = 16, 8, 0.5     # sequence-identity redundancy / split rule of the multi format (fixed before any comparison)
HELD_OUT_MOD = 5
STOPS = {"TAA", "TAG", "TGA"}
OK = re.compile(r"^[ACGTN]+$")


def read_fasta(path):
    name, parts = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name, parts = line[1:].rstrip("\n"), []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def held_out(gene):
    h = hashlib.sha256((SPLIT_SALT + gene.split(".")[0]).encode()).digest()
    return int.from_bytes(h[:4], "big") % HELD_OUT_MOD == 0


def complete_cds(cds):
    if len(cds) < 6 or len(cds) % 3 or cds[:3] != "ATG" or cds[-3:] not in STOPS:
        return False
    return all(cds[i:i + 3] not in STOPS for i in range(0, len(cds) - 3, 3))


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def ensembl_fields(h):
    """-> (transcript id, gene id, transcript_biotype) from an Ensembl FASTA header."""
    f = h.split()
    kv = dict(x.split(":", 1) for x in f[1:] if ":" in x and not x.startswith(("primary_assembly", "chromosome", "scaffold", "description")))
    return f[0], kv.get("gene", ""), kv.get("transcript_biotype", "")


def load_gencode(pc, lnc, stats):
    best_pc, best_nc = {}, {}   # gene -> (key, tid, mrna, cds) / (key, tid, seq)
    for h, s in read_fasta(pc):
        stats["pc_records"] += 1
        f = h.split("|")
        m = re.search(r"CDS:(\d+)-(\d+)", h)
        if not m or not OK.match(s):
            continue
        cds = s[int(m.group(1)) - 1:int(m.group(2))]
        if not complete_cds(cds):
            continue
        stats["pc_complete_cds"] += 1
        key = (-len(cds), f[0])
        if f[1] not in best_pc or key < best_pc[f[1]][0]:
            best_pc[f[1]] = (key, f[0], s, cds)
    for h, s in read_fasta(lnc):
        stats["lnc_records"] += 1
        f = h.split("|")
        if not OK.match(s):
            stats["lnc_bad_chars"] += 1
            continue
        key = (-len(s), f[0])
        if f[1] not in best_nc or key < best_nc[f[1]][0]:
            best_nc[f[1]] = (key, f[0], s)
    return best_pc, best_nc


def load_ensembl(cdna, cds_fa, ncrna, stats, sink=None):
    """sink (multi format): list receiving every candidate (cls, tid, gene, seq, cds) before the best-per-gene reduction."""
    best_pc, best_nc = {}, {}
    cds_of = {h.split()[0]: s for h, s in read_fasta(cds_fa)}
    stats["cds_records"] = len(cds_of)
    for h, s in read_fasta(cdna):
        stats["pc_records"] += 1
        tid, gene, tb = ensembl_fields(h)
        if tb != "protein_coding" or tid not in cds_of or not OK.match(s):
            continue
        cds = cds_of[tid]
        if not OK.match(cds) or s.find(cds) < 0:
            stats["cds_not_in_cdna"] = stats.get("cds_not_in_cdna", 0) + 1
            continue
        if not complete_cds(cds):
            continue
        stats["pc_complete_cds"] += 1
        if sink is not None: sink.append(("c", tid, gene, s, cds))
        key = (-len(cds), tid)
        if gene not in best_pc or key < best_pc[gene][0]:
            best_pc[gene] = (key, tid, s, cds)
    for h, s in read_fasta(ncrna):
        stats["lnc_records"] += 1
        tid, gene, tb = ensembl_fields(h)
        if tb not in LNC_BIOTYPES or len(s) < LNC_MIN_LEN:
            stats["lnc_filtered_biotype_or_length"] = stats.get("lnc_filtered_biotype_or_length", 0) + 1
            continue
        if not OK.match(s):
            stats["lnc_bad_chars"] += 1
            continue
        if sink is not None: sink.append(("n", tid, gene, s, None))
        key = (-len(s), tid)
        if gene not in best_nc or key < best_nc[gene][0]:
            best_nc[gene] = (key, tid, s)
    return best_pc, best_nc


# ---------------------------------------------------------------------------------------------------------------------------
# multi format (B11 F76): several annotation sources, locus-cluster split
# ---------------------------------------------------------------------------------------------------------------------------
class Chroms:
    """Canonical chromosome names from the NCBI assembly report (GenBank accession; RefSeq / Ensembl / UCSC names map to it)."""
    def __init__(self, report):
        self.m = {}
        for l in open(report):
            if l.startswith("#") or not l.strip(): continue
            f = l.rstrip("\n").split("\t")
            canon = f[4] if f[4] != "na" else f[6]
            for n in {f[0], f[4], f[6], f[9] if len(f) > 9 else "na"}:
                if n != "na": self.m[n] = canon
            if f[0].isdigit() or f[0] in ("MT", "X", "Y"): self.m["chr" + f[0]] = canon
        self.unmapped = 0

    def __call__(self, name):
        c = self.m.get(name) or (self.m.get(name[3:]) if name.startswith("chr") else None)     # RNAcentral BED: "chr" + GenBank accession
        if c is None: self.unmapped += 1
        return c


def parse_gtf_attrs(s):
    return dict(re.findall(r'(\w+) "([^"]*)"', s))


def parse_gff_attrs(s):
    from urllib.parse import unquote
    return {k: unquote(v) for k, v in (kv.split("=", 1) for kv in s.split(";") if "=" in kv)}


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class Annotation:
    """One source: genes (extents of every gene of every biotype, for clustering), coding exons, candidate transcripts."""
    def __init__(self, name):
        self.name = name
        self.genes = []        # (chrom, start, end)
        self.coding_exons = [] # (chrom, strand, start, end)
        self.cands = []        # dict: src, tid, gene, cls, seq, cds, curated
        self.gene_info = {}    # gene -> (chrom, strand, start, end)
        self.exons = {}        # tid -> [(start, end)] of candidate non-coding transcripts (filled by the loader)
        self.stats = {}

    def count(self, k, n=1): self.stats[k] = self.stats.get(k, 0) + n


def load_ensembl_annotation(cdna, cds_fa, ncrna, gtf, chroms):
    a = Annotation("ensembl")
    a.stats.update({"pc_records": 0, "pc_complete_cds": 0, "lnc_records": 0, "lnc_bad_chars": 0})
    sink = []
    load_ensembl(cdna, cds_fa, ncrna, a.stats, sink)
    nc_tids = {t.split(".")[0] for c, t, g, s, d in sink if c == "n"}
    for line in open_text(gtf):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        ch = chroms(f[0])
        if ch is None: a.count("gtf_unmapped_chrom"); continue
        if f[2] == "gene":
            at = parse_gtf_attrs(f[8]); a.genes.append((ch, int(f[3]), int(f[4])))
            a.gene_info[at["gene_id"]] = (ch, f[6], int(f[3]), int(f[4]))
        elif f[2] == "exon":
            at = parse_gtf_attrs(f[8])
            if at.get("transcript_biotype", at.get("gene_biotype")) == "protein_coding": a.coding_exons.append((ch, f[6], int(f[3]), int(f[4])))
            if at["transcript_id"] in nc_tids: a.exons.setdefault(at["transcript_id"], []).append((int(f[3]), int(f[4])))
    for c, tid, gene, s, cds in sink:
        g = gene.split(".")[0]
        if g not in a.gene_info: a.count("no_gene_extent"); continue
        a.cands.append({"src": "ensembl", "tid": tid, "gene": "ensembl:" + g, "cls": c, "seq": s, "cds": cds, "curated": True,
                        "loc": a.gene_info[g], "exons": a.exons.get(tid.split(".")[0], [])})
    return a


def load_refseq_annotation(rna, cds_genomic, gff, chroms, curated_only):
    a = Annotation("refseq")
    gene_bt, rna_gene, rna_type, rna_src, rna_exons, prot2rna = {}, {}, {}, {}, {}, {}
    for line in open_text(gff):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        t = f[2]
        if t not in ("gene", "pseudogene", "mRNA", "lnc_RNA", "exon", "CDS"): continue
        ch = chroms(f[0])
        if ch is None: a.count("gff_unmapped_chrom"); continue
        at = parse_gff_attrs(f[8])
        if t in ("gene", "pseudogene"):
            a.genes.append((ch, int(f[3]), int(f[4]))); a.gene_info[at["ID"]] = (ch, f[6], int(f[3]), int(f[4]))
            gene_bt[at["ID"]] = at.get("gene_biotype", "pseudogene" if t == "pseudogene" else "")
        elif t in ("mRNA", "lnc_RNA"):
            rna_gene[at["ID"]] = at["Parent"]; rna_type[at["ID"]] = t; rna_src[at["ID"]] = f[1]
        elif t == "exon":
            p = at.get("Parent", "")
            if p.startswith(("rna-NM_", "rna-XM_")): a.coding_exons.append((ch, f[6], int(f[3]), int(f[4])))
            elif p.startswith(("rna-NR_", "rna-XR_")): rna_exons.setdefault(p[4:], []).append((int(f[3]), int(f[4])))
        elif t == "CDS" and "protein_id" in at:
            prot2rna[at["protein_id"]] = at["Parent"]
    cds_of = {}
    for h, s in read_fasta(cds_genomic):
        m = re.search(r"\[protein_id=([^\]]+)\]", h)
        if m and m.group(1) in prot2rna and prot2rna[m.group(1)] not in cds_of: cds_of[prot2rna[m.group(1)]] = s
    a.stats["cds_records"] = len(cds_of)
    for h, s in read_fasta(rna):
        a.count("pc_records" if h.startswith(("NM_", "XM_")) else "nc_records_all")
        tid = h.split()[0]; rid = "rna-" + tid
        if rid not in rna_type: continue
        gene = rna_gene[rid]; curated = tid.startswith(("NM_", "NR_"))
        if curated_only and not curated: a.count("predicted_dropped"); continue
        if not OK.match(s): a.count("bad_chars"); continue
        loc = a.gene_info[gene]
        if rna_type[rid] == "mRNA" and tid.startswith(("NM_", "XM_")):
            if gene_bt.get(gene) != "protein_coding": continue
            cds = cds_of.get(rid)
            if cds is None or not OK.match(cds) or s.find(cds) < 0: a.count("cds_not_in_rna"); continue
            if not complete_cds(cds): a.count("cds_incomplete"); continue
            a.count("pc_complete_cds")
            a.cands.append({"src": "refseq", "tid": tid, "gene": "refseq:" + gene, "cls": "c", "seq": s, "cds": cds, "curated": curated, "loc": loc, "exons": []})
        elif rna_type[rid] == "lnc_RNA" and tid.startswith(("NR_", "XR_")) and gene_bt.get(gene) == "lncRNA":
            a.count("lnc_records")
            if len(s) < LNC_MIN_LEN: a.count("lnc_too_short"); continue
            a.cands.append({"src": "refseq", "tid": tid, "gene": "refseq:" + gene, "cls": "n", "seq": s, "cds": None, "curated": curated, "loc": loc,
                            "exons": rna_exons.get(rid, [])})
    return a


def load_noncode_annotation(fasta, tsv, bed, chroms):
    """NONCODE zebrafish lncRNAs as redistributed by RNAcentral (CC0): type lncRNA, taxid 7955, with a genome placement (BED12 blocks)."""
    a = Annotation("noncode")
    urs = set()
    for l in open(tsv):
        f = l.rstrip("\n").split("\t")
        if len(f) > 4 and f[3] == "7955" and f[1] == "NONCODE" and f[4] == "lncRNA": urs.add(f[0] + "_7955")
    a.stats["noncode_lncRNA_urs"] = len(urs)
    place = {}
    for l in open_text(bed):
        f = l.rstrip("\n").split("\t")
        ch = chroms(f[0])
        if ch is None: a.count("bed_unmapped_chrom"); continue
        st = int(f[1]) + 1                      # BED start is 0-based
        sizes = [int(x) for x in f[10].strip(",").split(",")]; starts = [int(x) for x in f[11].strip(",").split(",")]
        ex = [(st + b, st + b + z - 1) for b, z in zip(starts, sizes)]
        a.genes.append((ch, st, int(f[2])))     # every RNAcentral placement takes part in the clustering
        if f[3] in urs: place.setdefault(f[3], []).append((ch, f[5], st, int(f[2]), ex))
    for h, s in (read_fasta(fasta) if fasta else ()):      # fasta None: clustering / overlap only
        k = h.split()[0]
        if k not in urs: continue
        a.count("noncode_records")
        if k not in place: a.count("no_genome_placement"); continue
        if len(s) < LNC_MIN_LEN: a.count("lnc_too_short"); continue
        s = s.upper().replace("U", "T")
        if not OK.match(s): a.count("bad_chars"); continue
        ch, strand, st, en, ex = place[k][0]
        if len(place[k]) > 1: a.count("multi_placement_first_used")
        a.cands.append({"src": "noncode", "tid": k, "gene": "noncode:" + k, "cls": "n", "seq": s, "cds": None, "curated": False,
                        "loc": (ch, strand, st, en), "exons": ex})
    return a


def merge_components(items):
    """items: [(chrom, start, end, tag)] -> list of lists of tag (connected components of overlapping extents on the same chromosome)."""
    comps, cur, cur_end, cur_chrom = [], [], -1, None
    for ch, st, en, tag in sorted(items, key=lambda x: (x[0], x[1], x[2])):
        if cur and (ch != cur_chrom or st > cur_end):
            comps.append(cur); cur = []
        if not cur: cur_chrom, cur_end = ch, en
        cur.append(tag); cur_end = max(cur_end, en)
    if cur: comps.append(cur)
    return comps


def cluster_ids(annots):
    """Locus clusters over the extents of all genes (all biotypes, both strands) of the given annotations -> sorted merged intervals per chromosome."""
    per = {}
    for a in annots:
        for ch, st, en in a.genes: per.setdefault(ch, []).append((st, en))
    out = {}
    for ch, iv in per.items():
        iv.sort(); merged = []
        for st, en in iv:
            if merged and st <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], en)
            else: merged.append([st, en])
        out[ch] = merged
    return out


def overlap_exons(exons, strand, index):
    """True when any exon (start, end) overlaps a merged coding-exon interval of index[(chrom, strand)]."""
    import bisect
    _, merged, starts = index
    for st, en in exons:
        j = bisect.bisect_right(starts, en) - 1       # merged intervals are disjoint and sorted: only this one can reach back to st
        if j >= 0 and merged[j][1] >= st: return True
    return False


def build_coding_index(annots):
    per = {}
    for a in annots:
        for ch, strand, st, en in a.coding_exons: per.setdefault((ch, strand), []).append((st, en))
    idx = {}
    for k, iv in per.items():
        iv.sort(); merged = []
        for st, en in iv:
            if merged and st <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], en)
            else: merged.append([st, en])
        idx[k] = (k, merged, [m[0] for m in merged])
    return idx


def prepare_multi(opts, stats):
    chroms = Chroms(opts["assembly_report"])
    srcs = {}
    if opts.get("ensembl"): srcs["ens"] = load_ensembl_annotation(*opts["ensembl"], chroms)
    if opts.get("refseq"): srcs["refseq"] = load_refseq_annotation(*opts["refseq"], chroms, opts["curated_only"])
    if opts.get("noncode"): srcs["noncode"] = load_noncode_annotation(*opts["noncode"], chroms)
    # annotations needed only for clustering / overlap (not as training sources) are loaded without candidates
    extra = {}
    for nm in opts["cluster_with"]:
        if nm not in srcs:
            if nm == "ens" and opts.get("ens_all"): extra[nm] = load_ensembl_annotation(*opts["ens_all"], chroms)
            elif nm == "refseq" and opts.get("refseq_all"): extra[nm] = load_refseq_annotation(*opts["refseq_all"], chroms, False)
            elif nm == "noncode" and opts.get("noncode_all"): extra[nm] = load_noncode_annotation(None, *opts["noncode_all"][1:], chroms)
    allann = dict(srcs); allann.update(extra)
    stats["unmapped_chromosome_records"] = chroms.unmapped
    for nm, a in sorted(allann.items()): stats["source_" + nm] = a.stats
    clusters = cluster_ids([allann[n] for n in opts["cluster_with"]])
    cidx = {ch: ([m[0] for m in v], v) for ch, v in clusters.items()}

    import bisect
    def cluster(ch, st):
        starts, v = cidx[ch]; i = bisect.bisect_right(starts, st) - 1
        assert i >= 0 and v[i][0] <= st <= v[i][1], (ch, st)
        return "%s:%d" % (ch, v[i][0])

    cod_idx = build_coding_index([a for a in allann.values()]) if not opts["no_overlap_filter"] else {}
    selected, dropped = [], {"nc_overlaps_coding_exon": 0}
    for nm, a in srcs.items():
        for c in a.cands:
            if c["cls"] == "n" and not opts["no_overlap_filter"]:
                strand = c["loc"][1]
                key = (c["loc"][0], strand)
                if key in cod_idx and overlap_exons(c["exons"] or [(c["loc"][2], c["loc"][3])], strand, cod_idx[key]):
                    dropped["nc_overlaps_coding_exon"] += 1; stats.setdefault("dropped_by_source", {}).setdefault(nm, 0); stats["dropped_by_source"][nm] += 1
                    continue
            selected.append(c)
    # one transcript per same-class same-strand overlapping locus over the selected sources (no gene counted twice)
    best, loci_n = {}, {"c": 0, "n": 0}
    groups = {}
    for i, c in enumerate(selected):
        ch, strand, st, en = c["loc"]
        groups.setdefault((c["cls"], strand), []).append((ch, st, en, i))
    for (cls, strand), items in groups.items():
        for comp in merge_components(items):
            loci_n[cls] += 1
            def key(i):
                c = selected[i]
                return (-len(c["cds"] if c["cls"] == "c" else c["seq"]), c["tid"])      # longest CDS / transcript, ties: smallest id (as F68)
            b = min(comp, key=key)
            best[b] = True
    stats["loci"] = loci_n; stats["dropped"] = dropped
    reps = [selected[i] for i in sorted(best)]
    for c in reps: c["locus_cluster"] = cluster(c["loc"][0], c["loc"][2])
    # sequence-identity step (paralogs / repeat-derived copies at other loci that the coordinates cannot see):
    # (1) CD-HIT-like greedy redundancy removal inside each class (longest first): a transcript sharing >= SEQ_IDENTITY of the sampled
    #     canonical 16-mers of the shorter one with an already kept transcript of the same class is dropped;
    # (2) transcripts still linked (any class) by such a pair join their locus clusters: one side.
    edges, skipped = sequence_edges([c["seq"] for c in reps], SEQ_IDENTITY) if not opts["no_sequence_identity"] else ([], 0)   # off: diagnostic variant only
    nb = {i: [] for i in range(len(reps))}
    for i, j in edges: nb[i].append(j); nb[j].append(i)
    order = sorted(range(len(reps)), key=lambda i: (-len(reps[i]["seq"]), reps[i]["tid"]))
    kept = set()
    for i in order:
        if any(j in kept and reps[j]["cls"] == reps[i]["cls"] for j in nb[i]): continue
        kept.add(i)
    stats["sequence_identity"] = {"threshold": SEQ_IDENTITY, "k": SEQ_K, "sample_mod": SEQ_SAMPLE, "edges": len(edges), "skipped_repetitive_kmers": skipped,
                                  "reps_before": len(reps), "dropped_redundant": len(reps) - len(kept),
                                  "dropped_redundant_by_class": {k: sum(1 for i in range(len(reps)) if i not in kept and reps[i]["cls"] == k) for k in "cn"}}
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i in kept: find(reps[i]["locus_cluster"])
    for i, j in edges:
        if i in kept and j in kept: parent[find(reps[i]["locus_cluster"])] = find(reps[j]["locus_cluster"])
    comp = {}
    for i in kept: comp.setdefault(find(reps[i]["locus_cluster"]), []).append(reps[i]["locus_cluster"])
    reps = [reps[i] for i in sorted(kept)]
    for c in reps: c["cluster"] = min(comp[find(c["locus_cluster"])])
    return reps, srcs


def sampled_kmers(seq, k=SEQ_K, mod=SEQ_SAMPLE):
    """Sorted unique sampled canonical (strand-agnostic) k-mers of seq as uint64; sampling is content-based (hash % mod == 0), so two
    sequences sharing a stretch share its sampled k-mers. k-mers containing N are skipped."""
    import numpy as np
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    code = np.full(256, 255, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"): code[ch] = i
    c = code[a]
    n = len(c) - k + 1
    if n <= 0: return np.zeros(0, dtype=np.uint64)
    ok = np.ones(n, dtype=bool); fwd = np.zeros(n, dtype=np.uint64); rev = np.zeros(n, dtype=np.uint64)
    for j in range(k):
        cj = c[j:j + n]
        ok &= cj < 4
        v = np.where(cj < 4, cj, 0).astype(np.uint64)
        fwd |= v << np.uint64(2 * (k - 1 - j)); rev |= (np.uint64(3) - v) << np.uint64(2 * j)
    can = np.minimum(fwd, rev)[ok]
    h = (can * np.uint64(0x9E3779B97F4A7C15)) >> np.uint64(40)
    return np.unique(can[(h % np.uint64(mod)) == 0])


def sequence_edges(seqs, threshold, bucket_cap=400, min_kmers=8):
    """Pairs (i, j) of sequences sharing >= threshold of the sampled canonical k-mers of the SHORTER one (containment)."""
    import numpy as np
    sets = [sampled_kmers(s) for s in seqs]
    sizes = np.array([len(x) for x in sets])
    ids = np.concatenate([np.full(len(x), i, dtype=np.int64) for i, x in enumerate(sets)])
    km = np.concatenate(sets)
    o = np.argsort(km, kind="stable"); km, ids = km[o], ids[o]
    bounds = np.flatnonzero(np.diff(km)) + 1
    starts = np.concatenate([[0], bounds]); ends = np.concatenate([bounds, [len(km)]])
    M = len(seqs); keys, skipped = [], 0
    for a, b in zip(starts, ends):
        s = b - a
        if s < 2: continue
        if s > bucket_cap: skipped += 1; continue
        g = ids[a:b]; iu, ju = np.triu_indices(s, 1)
        keys.append(g[iu] * M + g[ju])
    edges = []
    if keys:
        u, cnt = np.unique(np.concatenate(keys), return_counts=True)
        for key, n in zip(u, cnt):
            i, j = divmod(int(key), M)
            m = min(sizes[i], sizes[j])
            if m >= min_kmers and n / m >= threshold: edges.append((i, j))
    return edges, skipped


def leakage_report(sets):
    """Diagnostic only: fraction of 16-mers of every held-out transcript present in the training transcripts of the same class family
    (paralogs / duplicated loci that the coordinate clusters cannot see). Nothing is removed."""
    K = 16
    comp = str.maketrans("ACGT", "TGCA")
    def kmers(seq, step=1):
        rc = seq.translate(comp)[::-1]
        return {hash(x[i:i + K]) for x in (seq, rc) for i in range(0, len(x) - K + 1, step)}
    train = set()
    for k in ("train_coding_mrna", "train_noncoding"):
        for _, sq in sets[k]: train |= kmers(sq)
    out = {}
    for k in ("test_coding_mrna", "test_noncoding"):
        fr = []
        for _, sq in sets[k]:
            km = {hash(sq[i:i + K]) for i in range(0, len(sq) - K + 1, 4)}
            fr.append(sum(x in train for x in km) / max(1, len(km)))
        fr.sort(); n = max(1, len(fr))
        out[k] = {"n": len(fr), "median_shared_16mer_fraction": fr[len(fr) // 2] if fr else 0.0,
                  "n_ge_0.5": sum(x >= 0.5 for x in fr), "n_ge_0.9": sum(x >= 0.9 for x in fr), "max": fr[-1] if fr else 0.0}
    return out


def main():
    global SPLIT_SALT
    args, organism, fmt = sys.argv[1:], "human", "gencode"
    mo = {"cluster_with": ["ens", "refseq", "noncode"], "curated_only": False, "no_overlap_filter": False, "no_sequence_identity": False}
    nargs = {"--ensembl": ("ensembl", 4), "--refseq": ("refseq", 3), "--noncode": ("noncode", 3), "--ens-all": ("ens_all", 4),
             "--refseq-all": ("refseq_all", 3), "--noncode-all": ("noncode_all", 3)}
    while args and args[0].startswith("--"):
        if args[0] == "--organism": organism = args[1]; args = args[2:]
        elif args[0] == "--format": fmt = args[1]; args = args[2:]
        elif args[0] in nargs:
            k, n = nargs[args[0]]; mo[k] = args[1:1 + n]; args = args[1 + n:]
        elif args[0] == "--assembly-report": mo["assembly_report"] = args[1]; args = args[2:]
        elif args[0] == "--cluster-with": mo["cluster_with"] = args[1].split(","); args = args[2:]
        elif args[0] == "--refseq-curated-only": mo["curated_only"] = True; args = args[1:]
        elif args[0] == "--no-overlap-filter": mo["no_overlap_filter"] = True; args = args[1:]
        elif args[0] == "--no-sequence-identity": mo["no_sequence_identity"] = True; args = args[1:]
        else: raise SystemExit("unknown option " + args[0])
    SPLIT_SALT = "seqeron-cpat-%s-%sv1:" % (organism, "locus-" if fmt == "multi" else "")
    out = args[-1]; inputs = args[:-1]
    os.makedirs(out, exist_ok=True)
    stats = {"pc_records": 0, "pc_complete_cds": 0, "lnc_records": 0, "lnc_bad_chars": 0}
    is_held = held_out
    if fmt == "multi":
        reps, srcs = prepare_multi(mo, stats)
        best_pc, best_nc, side, prov = {}, {}, {}, []
        inputs = [p for v in mo.values() if isinstance(v, list) and v and all(isinstance(x, str) and os.path.exists(x) for x in v) for p in v]
        inputs += [mo["assembly_report"]]
        for r in reps:
            g = r["gene"]
            side[g] = int.from_bytes(hashlib.sha256((SPLIT_SALT + r["cluster"]).encode()).digest()[:4], "big") % HELD_OUT_MOD == 0
            if r["cls"] == "c": best_pc[g] = (None, r["tid"], r["seq"], r["cds"])
            else: best_nc[g] = (None, r["tid"], r["seq"])
            prov.append((r["tid"], r["src"], r["cls"], r["cluster"], "test" if side[g] else "train", len(r["seq"]), int(r["curated"])))
        is_held = lambda g: side[g]
        stats["source_set"] = sorted(srcs); stats["cluster_with"] = mo["cluster_with"]
        stats["refseq_curated_only"] = mo["curated_only"]; stats["sequence_identity_step"] = not mo["no_sequence_identity"]; stats["overlap_filter"] = not mo["no_overlap_filter"]
    elif fmt == "gencode":
        pc, lnc = inputs
        best_pc, best_nc = load_gencode(pc, lnc, stats)
    else:
        best_pc, best_nc = load_ensembl(*inputs, stats)
    assert not (set(best_pc) & set(best_nc)), "gene both coding and lncRNA"

    def w(path, items):
        with open(path, "w") as fh:
            for name, seq in items:
                fh.write(">%s\n%s\n" % (name, seq))

    sets = {k: [] for k in ("train_coding_mrna", "train_coding_cds", "train_noncoding", "test_coding_mrna", "test_noncoding")}
    for g in sorted(best_pc):
        _, tid, mrna, cds = best_pc[g]
        if is_held(g):
            sets["test_coding_mrna"].append((tid + "|" + g, mrna))
        else:
            sets["train_coding_mrna"].append((tid + "|" + g, mrna)); sets["train_coding_cds"].append((tid + "|" + g, cds))
    for g in sorted(best_nc):
        _, tid, s = best_nc[g]
        sets["test_noncoding" if is_held(g) else "train_noncoding"].append((tid + "|" + g, s))
    n_train = len(sets["train_coding_mrna"])
    nc_all = len(sets["train_noncoding"])
    stats["train_noncoding_before_subsample"] = nc_all
    stats["train_coding_before_subsample"] = n_train
    n_eq = min(n_train, nc_all)        # equal class sizes (CPAT): subsample the larger side by sha256 order
    order = lambda tag: (lambda t: hashlib.sha256((SPLIT_SALT + tag + t[0].split("|")[0]).encode()).digest())
    sets["train_noncoding"] = sorted(sets["train_noncoding"], key=order("nc:"))[:n_eq]
    if n_eq < n_train:
        keep = {t[0] for t in sorted(sets["train_coding_mrna"], key=order("c:"))[:n_eq]}
        for k in ("train_coding_mrna", "train_coding_cds"):
            sets[k] = [t for t in sets[k] if t[0] in keep]
    rep = dict(stats, salt=SPLIT_SALT, organism=organism, format=fmt, held_out_mod=HELD_OUT_MOD,
               input_sha256={os.path.basename(p): sha(p) for p in inputs}, outputs={})
    for k, v in sets.items():
        p = os.path.join(out, k + ".fa"); w(p, v)
        rep["outputs"][k] = {"records": len(v), "bytes": os.path.getsize(p), "sha256": sha(p)}
    if fmt == "multi":
        keep = {t[0].split("|")[0] for v in sets.values() for t in v}
        with open(os.path.join(out, "provenance.tsv"), "w") as fh:
            fh.write("transcript\tsource\tclass\tcluster\tside\tlength\tcurated\n")
            for row in prov:
                if row[0] in keep: fh.write("\t".join(map(str, row)) + "\n")
        rep["source_counts_in_sets"] = {}
        pr = {row[0]: row for row in prov}
        for k, v in sets.items():
            c = {}
            for t in v: c[pr[t[0].split("|")[0]][1]] = c.get(pr[t[0].split("|")[0]][1], 0) + 1
            rep["source_counts_in_sets"][k] = c
        rep["leakage_diagnostic_16mer"] = leakage_report(sets)
    json.dump(rep, open(os.path.join(out, "prepare_report.json"), "w"), indent=1, sort_keys=True)
    print(json.dumps(rep, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()

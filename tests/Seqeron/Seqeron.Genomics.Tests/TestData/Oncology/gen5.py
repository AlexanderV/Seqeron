"""Synthetic one-isoform genes (24, both strands, 4-7 exons) and random breakpoints of every location for the frame oracle of ONCO-FUSION-003.
usage: gen5.py <seed> <number of cases> <out dir>.  Bases outside the coding region contain no T in transcript orientation, so that no stop codon arises there."""
import random, json, os, sys
seed, ncase, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
os.makedirs(out, exist_ok=True)
rng = random.Random(seed)
COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]
def rnd(n): return "".join(rng.choice("ACGT") for _ in range(n))
NT = "ACG"
def rndn(n): return "".join(rng.choice(NT) for _ in range(n))
STOPS = ["TAA", "TAG", "TGA"]
CODONS = [a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c not in STOPS]

genes = []
fa = []
gtf = []
for gi in range(24):
    strand = "+" if gi % 2 == 0 else "-"
    u5 = rng.randint(20, 90)
    ncod = rng.randint(40, 120)
    cds = "ATG" + "".join(rng.choice(CODONS) for _ in range(ncod)) + rng.choice(STOPS)  # includes stop
    u3 = rng.randint(30, 120)
    mrna = rndn(u5) + cds + rndn(u3)
    # avoid ATG-less start issue: nothing else
    cds_len_nostop = len(cds) - 3
    L = len(mrna)
    nex = rng.randint(4, 7)
    while True:
        cuts = sorted(rng.sample(range(25, L - 25), nex - 1))
        if all(b - a >= 25 for a, b in zip([0] + cuts, cuts + [L])):
            # ATG must be inside one exon
            if not any(c in (u5 + 1, u5 + 2) for c in cuts):
                break
    bounds = list(zip([0] + cuts, cuts + [L]))  # mRNA intervals transcript order
    left = rng.randint(300, 600)
    # genome: left flank, then exons separated by introns (genome ascending). for '-' strand, genome-forward = revcomp(mrna)-order
    introns = [rng.randint(80, 400) for _ in range(nex - 1)]
    if strand == "+":
        segs = [mrna[a:b] for a, b in bounds]
        ex_m = bounds  # genome-ascending order == transcript order
    else:
        segs = [rc(mrna[a:b]) for a, b in reversed(bounds)]
        ex_m = list(reversed(bounds))
    g = rndn(left) if strand == '+' else rc(rndn(left))
    exons = []  # genome ascending: (start0, end0 inclusive, m_a, m_b)
    for i, s in enumerate(segs):
        st = len(g); g += s; en = len(g) - 1
        exons.append((st, en, ex_m[i][0], ex_m[i][1]))
        if i < nex - 1:
            g += rndn(introns[i]) if strand == '+' else rc(rndn(introns[i]))
    right = rng.randint(300, 600)
    g += rndn(right) if strand == '+' else rc(rndn(right))
    name = f"G{gi}"
    contig = f"c{gi}"
    fa.append(f">{contig}\n{g}\n")
    # CDS in mRNA coords [u5, u5+cds_len_nostop)
    cds_m = (u5, u5 + cds_len_nostop)
    gtf.append(f'{contig}\tsrc\tgene\t{exons[0][0]+1}\t{exons[-1][1]+1}\t.\t{strand}\t.\tgene_id "{name}"; gene_name "{name}"; gene_biotype "protein_coding";')
    gtf.append(f'{contig}\tsrc\ttranscript\t{exons[0][0]+1}\t{exons[-1][1]+1}\t.\t{strand}\t.\tgene_id "{name}"; gene_name "{name}"; transcript_id "T{gi}";')
    for (st, en, ma, mb) in exons:
        gtf.append(f'{contig}\tsrc\texon\t{st+1}\t{en+1}\t.\t{strand}\t.\tgene_id "{name}"; gene_name "{name}"; transcript_id "T{gi}";')
        # coding overlap in mRNA coordinates
        ca, cb = max(ma, cds_m[0]), min(mb, cds_m[1])
        if ca < cb:
            if strand == "+":
                gs, ge = st + (ca - ma), st + (cb - ma) - 1
            else:
                # exon genome st..en holds mrna ma..mb reversed: m index m -> genome en-(m-ma)
                gs, ge = en - (cb - 1 - ma), en - (ca - ma)
            gtf.append(f'{contig}\tsrc\tCDS\t{gs+1}\t{ge+1}\t.\t{strand}\t0\tgene_id "{name}"; gene_name "{name}"; transcript_id "T{gi}";')
    genes.append(dict(name=name, contig=contig, strand=strand, u5=u5, cds_len=cds_len_nostop, mlen=L,
                      exons=exons, glen=len(g)))
open(out + "/genome.fa", "w").write("".join(fa))
open(out + "/genes.gtf", "w").write("\n".join(gtf) + "\n")

def m_of(gene, pos):
    """transcript-order mRNA index of an exonic genome position, else None"""
    for (st, en, ma, mb) in gene["exons"]:
        if st <= pos <= en:
            return ma + (pos - st) if gene["strand"] == "+" else ma + (en - pos)
    return None

def pick_pos(gene, kind):
    ex = gene["exons"]; s = gene["strand"]
    u5, cl = gene["u5"], gene["cds_len"]
    def exonic_with(pred):
        for _ in range(1000):
            st, en, ma, mb = rng.choice(ex)
            pos = rng.randint(st, en)
            m = m_of(gene, pos)
            if pred(m): return pos
        return None
    if kind == "cds": return exonic_with(lambda m: u5 <= m < u5 + cl)
    if kind == "u5": return exonic_with(lambda m: m < u5)
    if kind == "u3": return exonic_with(lambda m: m >= u5 + cl)
    if kind == "intron":
        i = rng.randrange(len(ex) - 1)
        lo, hi = ex[i][1] + 1, ex[i + 1][0] - 1
        return rng.randint(lo, hi)
    d = rng.randint(1, 60)
    first, last = ex[0][0], ex[-1][1]
    # inter_down: beyond transcript end in transcript orientation; inter_up: before start
    if (kind == "inter_down") == (s == "+"): return last + d
    return first - d
KINDS = ["cds", "cds", "cds", "u5", "u3", "intron", "intron", "inter_down", "inter_up"]
cases = []
for ci in range(ncase):
    a, b = rng.sample(range(24), 2)
    k5, k3 = rng.choice(KINDS), rng.choice(KINDS)
    p5 = pick_pos(genes[a], k5); p3 = pick_pos(genes[b], k3)
    if p5 is None or p3 is None: continue
    cases.append((ci, a, b, k5, k3, p5, p3))
with open(out + "/cases.tsv", "w") as f:
    for c in cases:
        f.write("\t".join(map(str, c)) + "\n")
json.dump(genes, open(out + "/genes.json", "w"))
print(len(cases), "cases")

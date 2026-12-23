"""NEO-PROTEIN-001 oracle: expected mutant proteins / HGVS p. / effect classes / peptide windows from varcode + pyensembl.

Independent of the C# code. Research-grade, alpha, not for clinical or diagnostic use.

What it computes
  The reference implementation varcode (openvax; effect prediction on a transcript model) driven by pyensembl on a MINI
  transcript model: the Ensembl release-116 (GRCh38.p14) GTF lines, cDNA and peptide FASTA records of the four MANE-Select
  transcripts BRAF ENST00000646891, KRAS ENST00000311936, TP53 ENST00000269305, HBA2 ENST00000251595, plus three small
  SYNTHETIC transcripts (contigs SYN1/SYN2/MT, seeded random genome) that exercise cases the four real genes do not
  (3'UTR without an in-frame stop, minus strand, vertebrate-mitochondrial table 2). For every variant the script records
    * the varcode effect class and `short_description` (the raw tool answer),
    * the SPEC-derived HGVS p. name (HGVS nomenclature "stable" protein pages; extension count by the VEP rule
      first_stop_index - 1 - ref_len, Ensembl TranscriptVariationAllele._stop_loss_extra_AA) built from varcode's mutant protein,
    * the mutant protein sequence (varcode `mutant_protein_sequence`), no terminal '*',
    * the pVACtools peptide windows (pvactools/lib/fasta_generator.py get_wildtype_subsequence, flank = k-1) and all
      k-mer windows spanning the changed residue(s), k = 8..11, computed from the varcode mutant protein.
  Where varcode and the spec differ (stop-loss extension count not printed, `p.767=` vs `p.Ter767=`, `p.GG12DS` vs
  `p.Gly12_Gly13delinsAspSer`) the SPEC form is the expected value and the difference is flagged in `varcode_vs_spec`.
  The genome FASTA is NOT used by varcode; it is used here only to (a) pick the reference alleles and (b) prove that the
  CDS assembled from genome + GTF (the C# route) equals the Ensembl cDNA/peptide (varcode's route): `genome_equals_cdna`.

Outputs (gzip jsonl, byte-reproducible) under tests/Seqeron/Seqeron.Genomics.Tests/TestData/NeoProteinOracle/:
  neo_protein_model.jsonl.gz      row 0 = provenance/versions/checksums; then one row per transcript: GTF lines, cDNA,
                                  Ensembl peptide, genome-derived checks.
  neo_protein_genome.jsonl.gz     genome slices {contig,start,end,seq} 1-based inclusive: every exon +/- 12 nt (real genes) or the
                                  whole contig (synthetic). Bases outside the slices are not stored.
  neo_protein_variants.jsonl.gz   curated variants (26 Evidence rows + extras): VCF allele, c. change, class, HGVS, protein, windows.
  neo_protein_sweep.jsonl.gz      systematic differential corpus: all start/stop codon bases x 3 alts, both bases at every exon
                                  junction x 3 alts, seeded random CDS SNVs (compact rows: mutant length + sha256 (+ stop-loss tail)).

Usage
  python3 neo_protein_oracle.py --ensembl-dir DIR [--fetch] [--work DIR] [--out DIR]
    --ensembl-dir  directory holding (or receiving, with --fetch) the full Ensembl 116 files from ftp.ensembl.org:
                   Homo_sapiens.GRCh38.116.chr.gtf.gz, Homo_sapiens.GRCh38.cdna.all.fa.gz, Homo_sapiens.GRCh38.pep.all.fa.gz,
                   Homo_sapiens.GRCh38.dna.chromosome.{7,12,16,17}.fa.gz   (about 480 MB, never committed)
    --work         scratch for the mini files and the pyensembl cache (default: a temp dir)
  Requires: pip install varcode==15.14.1 pyensembl==2.47.0   (python 3.13.x; gtfparse 3.4.7, pyfaidx 0.9.4, pandas 3.1.2)
Recorded run (2026-12-23): python 3.13.18, varcode 15.14.1, pyensembl 2.47.0, gtfparse 3.4.7, pyfaidx 0.9.4, pandas 3.1.2.
"""
import argparse
import collections
import gzip
import hashlib
import json
import os
import random
import re
import sys
import tempfile
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "NeoProteinOracle"))
FTP = "https://ftp.ensembl.org/pub/release-116/"
FILES = {
    "gtf": ("gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gtf.gz", "Homo_sapiens.GRCh38.116.chr.gtf.gz",
            "f101fe4b1a350deaf26ab04bb565ba3e638e467fdc14c5c20b989b03edc87e05"),
    "cdna": ("fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz", "Homo_sapiens.GRCh38.cdna.all.fa.gz",
             "683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1"),
    "pep": ("fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz", "Homo_sapiens.GRCh38.pep.all.fa.gz",
            "9b43da92651b35814597af6a8b18f500b768679a49fa4678224f384917ce7668"),
}
GENES = {  # gene -> (transcript id, contig); MANE Select, Ensembl 116
    "BRAF": ("ENST00000646891", "7"), "KRAS": ("ENST00000311936", "12"),
    "TP53": ("ENST00000269305", "17"), "HBA2": ("ENST00000251595", "16")}
PAD = 12  # nt of intronic/UTR-flank kept on each side of an exon in the stored genome slices

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
def rc(s): return s.translate(COMP)[::-1]

def make_table(mito=False):
    b = "TCAG"
    aa = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG" if not mito
          else "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG")
    t, i = {}, 0
    for x in b:
        for y in b:
            for z in b:
                t[x + y + z] = aa[i]; i += 1
    return t
T1, T2 = make_table(), make_table(True)
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
         "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
         "*": "Ter", "U": "Sec"}
def translate(s, table=T1):
    return "".join(table.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))

def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()

def write(out, name, rows):
    path = os.path.join(out, name + ".jsonl.gz")
    with gzip.GzipFile(path, "wb", mtime=0) as f:  # mtime=0: byte-reproducible
        for r in rows: f.write((json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n").encode())
    print("wrote", path, len(rows), "rows", os.path.getsize(path), "bytes")

# ---------------------------------------------------------------------------------------------------------------- inputs
def ensure_files(d, fetch):
    os.makedirs(d, exist_ok=True)
    need = dict(FILES)
    for c in sorted({v[1] for v in GENES.values()}):
        n = f"Homo_sapiens.GRCh38.dna.chromosome.{c}.fa.gz"
        need["chr" + c] = (f"fasta/homo_sapiens/dna/{n}", n, None)
    sums = {}
    for k, (rel, name, sha) in need.items():
        p = os.path.join(d, name)
        if not os.path.exists(p):
            if not fetch: sys.exit(f"missing {p}; rerun with --fetch")
            req = urllib.request.Request(FTP + rel, headers={"User-Agent": "Seqeron-review/1.0"})
            with urllib.request.urlopen(req) as r, open(p, "wb") as f:
                while True:
                    b = r.read(1 << 20)
                    if not b: break
                    f.write(b)
        sums[name] = sha256_file(p)
        if sha and sums[name] != sha: sys.exit(f"checksum mismatch for {name}: {sums[name]}")
    return sums

def read_chrom(d, c):
    seq = []
    for l in gzip.open(os.path.join(d, f"Homo_sapiens.GRCh38.dna.chromosome.{c}.fa.gz"), "rt"):
        if l[0] != ">": seq.append(l.strip())
    return "".join(seq)

def build_mini(d, work):
    """Subset of GTF / cDNA / peptide FASTA to the four transcripts (+ their gene lines); returns file paths."""
    mini = os.path.join(work, "mini"); os.makedirs(mini, exist_ok=True)
    tids = {v[0] for v in GENES.values()}
    gtf_p, cdna_p, pep_p = (os.path.join(mini, n) for n in ("mini.gtf", "mini.cdna.fa", "mini.pep.fa"))
    genes_wanted, lines = set(), []
    with gzip.open(os.path.join(d, FILES["gtf"][1]), "rt") as f:
        for l in f:
            if l[0] == "#": continue
            m = re.search(r'transcript_id "([^"]+)"', l)
            if m and m.group(1) in tids:
                lines.append(l); genes_wanted.add(re.search(r'gene_id "([^"]+)"', l).group(1))
    with gzip.open(os.path.join(d, FILES["gtf"][1]), "rt") as f:
        for l in f:
            if l[0] != "#" and l.split("\t")[2] == "gene" and re.search(r'gene_id "([^"]+)"', l).group(1) in genes_wanted:
                lines.append(l)
    order = {"gene": 0, "transcript": 1}
    lines.sort(key=lambda l: (l.split("\t")[8].split('gene_id "')[1][:15], order.get(l.split("\t")[2], 2)))
    # keep original (file) order inside a transcript: stable sort above only separates gene/transcript first
    open(gtf_p, "w").writelines(lines)
    for key, out_p in (("cdna", cdna_p), ("pep", pep_p)):
        keep, w = False, open(out_p, "w")
        for l in gzip.open(os.path.join(d, FILES[key][1]), "rt"):
            if l[0] == ">":
                m = re.match(r">(ENS[TP]\d+)(?:\.\d+)? ", l)
                keep = bool(re.search(r"transcript:(ENST\d+)", l) and re.search(r"transcript:(ENST\d+)", l).group(1) in tids) \
                    if key == "pep" else bool(m and m.group(1) in tids)
            if keep: w.write(l)
        w.close()
    return gtf_p, cdna_p, pep_p

def fasta_records(path):
    rec, name, hdr = {}, None, None
    for l in open(path):
        l = l.rstrip("\n")
        if l.startswith(">"):
            hdr = l; name = re.search(r"(ENST\d+)", l).group(1); rec[name] = [hdr, []]
        else: rec[name][1].append(l)
    return {k: (v[0], "".join(v[1])) for k, v in rec.items()}

# ------------------------------------------------------------------------------------------------------- transcript model
class Model:
    def __init__(self, gene, tid, contig, gtf_lines, genome, table=T1):
        self.gene, self.tid, self.contig, self.table = gene, tid, contig, table
        recs = [l.rstrip("\n").split("\t") for l in gtf_lines]
        self.strand = [r for r in recs if r[2] == "transcript"][0][6]
        iv = lambda t: sorted((int(r[3]), int(r[4])) for r in recs if r[2] == t)
        self.exons, self.cds, self.stop, self.start = iv("exon"), iv("CDS"), iv("stop_codon"), iv("start_codon")
        self.genome = genome
        s = lambda ivs: "".join(genome(contig, a, b) for a, b in ivs)
        sp = (lambda ivs: s(ivs)) if self.strand == "+" else (lambda ivs: rc(s(ivs)))
        self.cdna = sp(self.exons)
        self.cds_full = sp(sorted(self.cds + self.stop))      # CDS + stop codon, transcript sense
        self.protein_gen = translate(self.cds_full, table)
        self.ivs_tx = sorted(self.cds + self.stop, reverse=(self.strand == "-"))
    def c_to_g(self, c):  # 1-based c. (CDS incl stop) -> genomic pos
        n = c
        for a, b in self.ivs_tx:
            L = b - a + 1
            if n <= L: return a + n - 1 if self.strand == "+" else b - n + 1
            n -= L
        raise ValueError(c)
    def junction_cs(self):  # c. index of the last base of every CDS interval except the last
        out, n = [], 0
        for a, b in self.ivs_tx[:-1]:
            n += b - a + 1; out.append(n)
        return out
    def vcf(self, c, refs, alts):
        """transcript-sense c. change (contiguous) -> (contig, pos, ref, alt) on the plus strand"""
        n = len(refs)
        assert self.cds_full[c - 1:c - 1 + n] == refs, (self.gene, c, self.cds_full[c - 1:c - 1 + n], refs)
        if self.strand == "+": return self.contig, self.c_to_g(c), refs, alts
        return self.contig, self.c_to_g(c + n - 1), rc(refs), rc(alts)

# --------------------------------------------------------------------------------------------------------- synthetic data
def synthetic(work):
    """Three tiny deterministic transcripts. Returns list of (gene, tid, contig, genome_seq, gtf_lines, cdna, pep, mito)."""
    rng = random.Random(30)
    nostop = [c for c, a in T1.items() if a != "*"]
    out = []
    def rnd(n): return "".join(rng.choice("ACGT") for _ in range(n))
    def gtfline(contig, ftype, a, b, strand, phase, gene, tid, extra=""):
        at = f'gene_id "ENSG{gene}"; gene_version "1"; transcript_id "ENST{tid}"; transcript_version "1"; ' \
             f'gene_name "{gene}"; gene_source "synthetic"; gene_biotype "protein_coding"; transcript_name "{gene}-201"; ' \
             f'transcript_source "synthetic"; transcript_biotype "protein_coding"; {extra}tag "basic"; tag "MANE_Select";'
        if ftype == "gene":
            at = f'gene_id "ENSG{gene}"; gene_version "1"; gene_name "{gene}"; gene_source "synthetic"; gene_biotype "protein_coding";'
        return f"{contig}\tsynthetic\t{ftype}\t{a}\t{b}\t.\t{strand}\t{phase}\t{at}\n"
    def build(gene, contig, strand, n_codons, utr3, split, mito):
        """plus-strand layout: 20 nt 5'UTR | exon1 | intron 30 | exon2 | 3'UTR; CDS = ATG + codons + stop; stop = TAA (TGA/AGA in mito)."""
        tab = T2 if mito else T1
        body = [rng.choice([c for c in nostop if (c not in ("ATG",))]) for _ in range(n_codons)]
        cds = "ATG" + "".join(body) + ("AGA" if mito else "TAA")
        utr5 = rnd(20)
        e1 = utr5 + cds[:split]; e2 = cds[split:] + utr3
        intron = "GT" + rnd(26) + "AG"
        flank = rnd(15)
        if strand == "+":
            seq = flank + e1 + intron + e2 + flank
            a1 = 16; b1 = 15 + len(e1); a2 = b1 + len(intron) + 1; b2 = a2 + len(e2) - 1
            cds1 = (a1 + 20, b1); cds_end_g = a2 + len(cds) - split - 1
            cds2 = (a2, cds_end_g - 3); stopc = (cds_end_g - 2, cds_end_g)
            startc = (cds1[0], cds1[0] + 2)
            tx = (a1, b2)
            ex = [(a1, b1), (a2, b2)]
            cdsl = [(cds1, 0), (cds2, (3 - split % 3) % 3)]
            cdna = e1 + e2
        else:  # minus: build the plus-strand genome as reverse complement of the transcript-sense layout
            tsense = flank + e1 + intron + e2 + flank
            seq = rc(tsense)
            L = len(seq)
            # transcript-sense coordinates -> plus coordinates: p = L - t + 1
            f = lambda a, b: (L - b + 1, L - a + 1)
            a1 = 16; b1 = 15 + len(e1); a2 = b1 + len(intron) + 1; b2 = a2 + len(e2) - 1
            cds1t = (a1 + 20, b1); cds_end_t = a2 + len(cds) - split - 1
            cds2t = (a2, cds_end_t - 3); stopt = (cds_end_t - 2, cds_end_t)
            startt = (cds1t[0], cds1t[0] + 2)
            cds1, cds2, stopc, startc = f(*cds1t), f(*cds2t), f(*stopt), f(*startt)
            ex = [f(a1, b1), f(a2, b2)]; tx = f(a1, b2)
            cdsl = [(cds1, 0), (cds2, (3 - split % 3) % 3)]
            cdna = e1 + e2
        pep = translate(cds, tab).rstrip("*")
        lines = [gtfline(contig, "gene", min(x for x, _ in ex), max(y for _, y in ex), strand, ".", gene, gene)]
        lines.append(gtfline(contig, "transcript", tx[0], tx[1], strand, ".", gene, gene))
        order = list(enumerate(ex)) if strand == "+" else list(enumerate(ex))
        for i, (a, b) in sorted(enumerate(ex), key=lambda t: t[1][0]):
            lines.append(gtfline(contig, "exon", a, b, strand, ".", gene, gene, f'exon_number "{(i + 1)}"; exon_id "ENSE{gene}{i + 1}"; exon_version "1"; '))
        for i, (iv, ph) in enumerate(cdsl):
            lines.append(gtfline(contig, "CDS", iv[0], iv[1], strand, ph, gene, gene, f'exon_number "{i + 1}"; protein_id "ENSP{gene}"; protein_version "1"; '))
        lines.append(gtfline(contig, "start_codon", startc[0], startc[1], strand, 0, gene, gene))
        lines.append(gtfline(contig, "stop_codon", stopc[0], stopc[1], strand, 0, gene, gene))
        # real Ensembl GTF has no UTR lines in the mini subset requirement for varcode; pyensembl derives UTR from exons
        # (the 4 real genes do carry five_prime_utr/three_prime_utr lines; the synthetic ones omit them on purpose)
        key = {"+": lambda r: (int(r.split("\t")[3]), 0)}.get(strand, lambda r: (int(r.split("\t")[3]), 0))
        return seq, lines, cdna, pep, cds
    # SYN1: plus strand; 3'UTR 20 nt with NO in-frame stop in the frame after the stop codon (truncated to 18 nt = 6 codons)
    utr_nostop = "".join(rng.choice(nostop) for _ in range(6)) + "GA"   # 20 nt: 6 sense codons + 2 trailing nt
    out.append(("SYN1", "SYN1", "SYN1") + build("SYN1", "SYN1", "+", 18, utr_nostop, 47, False) + (False,))
    # SYN2: minus strand; 3'UTR with an in-frame stop 2 codons after the old stop (ext finite)
    utr_stop = rnd(0) + "GGG" + "CCA" + "TAG" + "ACGTAC"
    out.append(("SYN2", "SYN2", "SYN2") + build("SYN2", "SYN2", "-", 20, utr_stop, 31, False) + (False,))
    # SYN3 (MT): vertebrate mitochondrial code (table 2): AGA stop; 3'UTR irrelevant
    out.append(("SYN3", "SYN3", "MT") + build("SYN3", "MT", "+", 16, rnd(12), 28, True) + (True,))
    return out

# -------------------------------------------------------------------------------------------------------------- oracle run
def spec_hgvs(wt, mut, cls, stop_codon_changed, ext_k, ext_aa, first_diff):
    """HGVS p. (three-letter, one-letter) from the SPEC; independent of varcode's own strings."""
    def both(f):  # f(aa_name_fn)
        return f(lambda a: THREE[a]), f(lambda a: a)
    if cls == "StartLoss":
        return "p.Met1?", "p.M1?"
    if cls == "Silent":
        n = first_diff
        if stop_codon_changed: return f"p.Ter{len(wt) + 1}=", f"p.*{len(wt) + 1}="
        return None, None  # filled by caller with the residue
    raise ValueError(cls)

def mutant_effect(eff):
    """Unwrap ExonicSpliceSite -> the coding effect."""
    return getattr(eff, "alternate_effect", None) or eff

def classify(eff):
    n = type(eff).__name__
    return n

def pvac_window(wt, pos0, mut_aa, wt_len, k):
    flank = k - 1
    psl = min(2 * flank + wt_len, len(wt))
    if pos0 < flank:
        w, off = wt[:psl], pos0
    elif len(wt) - 1 - pos0 < flank:
        d = len(wt) - 1 - pos0; w, off = wt[-psl:], psl - d - 1
    else:
        w, off = wt[pos0 - flank:pos0 - flank + psl], flank
    return {"k": k, "wt_window": w, "mut_window": w[:off] + mut_aa + w[off + wt_len:], "offset": off,
            "wt_window_start1": len(wt) - len(w) + 1 if (len(wt) - 1 - pos0 < flank and pos0 >= flank) else (1 if pos0 < flank else pos0 - flank + 1)}

def span_windows(wt, mut, first, last, ks=range(8, 12)):
    """all k-mers (k=8..11) of the mutant protein that overlap the changed residues [first,last] (0-based), with the wt k-mer at the same place"""
    res = {}
    for k in ks:
        rows = []
        for s in range(max(0, first - k + 1), min(last, len(mut) - k) + 1):
            rows.append({"start1": s + 1, "mut": mut[s:s + k], "wt": wt[s:s + k]})
        res[str(k)] = rows
    return res

def run_variant(g_vc, Variant, model, wt_protein, contig, pos, ref, alt, table_name):
    v = Variant(contig, pos, ref, alt, genome=g_vc)
    effects = v.effects()
    top = effects.top_priority_effect()
    eff = mutant_effect(top)
    cls = type(eff).__name__
    mut = getattr(eff, "mutant_protein_sequence", None)
    return v, top, eff, cls, mut

def describe(model, wt, c, refs, alts, top, eff, cls, mut, table, utr3):
    """expected row fields (HGVS by spec; status in the C# enum vocabulary)"""
    tp = type(top).__name__
    row = {"varcode_top_class": tp, "varcode_class": cls, "varcode_description": eff.short_description,
           "varcode_vs_spec": []}
    L = len(wt)
    n = len(refs)
    codon_idx = (c - 1) // 3 + 1   # first affected codon
    if cls not in ("StartLoss", "AlternateStartCodon") and mut is not None:
        # independent cross-check: plain translation of the alternate CDS (+3'UTR), cut at the first stop, must equal varcode's protein
        alt_tr = translate(model_alt_cds(model, c, refs, alts) + utr3, table)
        alt_tr = alt_tr.split("*")[0]
        assert alt_tr == mut, ("translation cross-check failed", model.gene, c, refs, alts, cls)
    if cls in ("StartLoss", "AlternateStartCodon"):
        if cls == "AlternateStartCodon":
            row["varcode_vs_spec"].append("varcode: AlternateStartCodon (%s) = start retained under table-2 alternative initiators; "
                                          "spec (HGVS: start-codon consequence cannot be predicted) and VEP (start_lost: alt peptide != M): p.Met1?" % eff.short_description)
        row.update(status="StartLost", protein_position=1, mutant_protein=None, hgvs_p="p.Met1?", hgvs_p1="p.M1?", extension_length=None)
    elif cls in ("Silent", "AlternateStartCodon") or (cls == "Substitution" and mut == wt):
        stop_changed = (c + n - 1) > 3 * L  # variant inside the stop codon (codon L+1)
        if stop_changed:
            row.update(status="StopRetained", protein_position=L + 1, mutant_protein=wt, hgvs_p=f"p.Ter{L + 1}=", hgvs_p1=f"p.*{L + 1}=", extension_length=None)
            row["varcode_vs_spec"].append("varcode names a retained stop 'p.%d=' (no Ter); spec: p.Ter%d=" % (L + 1, L + 1))
        else:
            aa = wt[codon_idx - 1]
            row.update(status="Synonymous", protein_position=codon_idx, mutant_protein=wt, hgvs_p=f"p.{THREE[aa]}{codon_idx}=", hgvs_p1=f"p.{aa}{codon_idx}=", extension_length=None)
    elif cls == "PrematureStop":
        p = len(mut) + 1  # first stop at residue len(mut)+1
        aa = wt[p - 1]
        row.update(status="Nonsense", protein_position=p, mutant_protein=mut, hgvs_p=f"p.{THREE[aa]}{p}Ter", hgvs_p1=f"p.{aa}{p}*", extension_length=None)
    elif cls in ("Substitution", "ComplexSubstitution"):
        d = [i for i in range(L) if wt[i] != mut[i]] if len(mut) == L else None
        assert d, (cls, eff.short_description)
        first, last = d[0], d[-1]
        assert d == list(range(first, last + 1)), "non-contiguous residue changes are not produced by this corpus"
        if first == last:
            row.update(hgvs_p=f"p.{THREE[wt[first]]}{first + 1}{THREE[mut[first]]}", hgvs_p1=f"p.{wt[first]}{first + 1}{mut[first]}")
        else:
            row.update(hgvs_p=f"p.{THREE[wt[first]]}{first + 1}_{THREE[wt[last]]}{last + 1}delins{''.join(THREE[a] for a in mut[first:last + 1])}",
                       hgvs_p1=f"p.{wt[first]}{first + 1}_{wt[last]}{last + 1}delins{mut[first:last + 1]}")
            row["varcode_vs_spec"].append("varcode '%s' (ComplexSubstitution); spec (HGVS delins, consecutive residues): %s" % (eff.short_description, row["hgvs_p"]))
        row.update(status="Ok", protein_position=first + 1, mutant_protein=mut, extension_length=None, first_changed=first, last_changed=last)
    elif cls == "StopLoss":
        # extension count by the VEP rule: first '*' (1-based) of the alternate transcript translated through the 3'UTR, minus 1 minus ref_len
        k = None
        alt_cds = model_alt_cds(model, c, refs, alts)
        full = alt_cds + utr3
        tr = translate(full, table)
        if "*" in tr: k = tr.index("*") + 1 - 1 - L   # 1-based index of '*' is index+1
        aa = mut[L]
        if k is not None: assert k == len(mut) - L, (k, len(mut), L)
        ext = f"extTer{k}" if k is not None else "extTer?"
        row.update(status="StopLost", protein_position=L + 1, mutant_protein=mut, hgvs_p=f"p.Ter{L + 1}{THREE[aa]}{ext}", hgvs_p1=f"p.*{L + 1}{aa}ext*{k if k is not None else '?'}",
                   extension_length=k, stop_loss_tail=mut[L:])
        row["varcode_vs_spec"].append("varcode prints the whole tail ('%s'), no extension count; spec/VEP: %s" % (eff.short_description, ext))
        if k is None: row["varcode_vs_spec"].append("no in-frame stop: varcode consumes the 3'UTR truncated to a multiple of 3; spec/VEP: extTer?")
    else:
        row.update(status="Other:" + cls, protein_position=None, mutant_protein=mut, hgvs_p=None, hgvs_p1=None, extension_length=None)
    return row

def model_alt_cds(model, c, refs, alts):
    s = model.cds_full
    return s[:c - 1] + alts + s[c - 1 + len(refs):]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ensembl-dir", required=True)
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--work", default=None)
    ap.add_argument("--out", default=DEFAULT_OUT)
    a = ap.parse_args()
    work = a.work or tempfile.mkdtemp(prefix="neoprot_")
    os.makedirs(a.out, exist_ok=True)
    os.environ["PYENSEMBL_CACHE_DIR"] = os.path.join(work, "pyens_cache")
    sums = ensure_files(a.ensembl_dir, a.fetch)
    gtf_p, cdna_p, pep_p = build_mini(a.ensembl_dir, work)
    cdna_rec, pep_rec = fasta_records(cdna_p), fasta_records(pep_p)
    chroms = {c: read_chrom(a.ensembl_dir, c) for c in sorted({v[1] for v in GENES.values()})}
    syn = synthetic(work)

    # ---- synthetic files for pyensembl: appended to the mini GTF/cDNA/pep (separate genome name "mini116syn")
    gtf_all, cdna_all, pep_all = (os.path.join(work, n) for n in ("all.gtf", "all.cdna.fa", "all.pep.fa"))
    with open(gtf_all, "w") as f:
        f.write(open(gtf_p).read())
        for s in syn: f.writelines(s[4])
    with open(cdna_all, "w") as f:
        f.write(open(cdna_p).read())
        for s in syn: f.write(f">ENST{s[0]}.1 cdna\n{s[5]}\n")
    with open(pep_all, "w") as f:
        f.write(open(pep_p).read())
        for s in syn: f.write(f">ENSP{s[0]}.1 pep transcript:ENST{s[0]}\n{s[6]}\n")
    from pyensembl import Genome
    from varcode import Variant
    import varcode, pyensembl, gtfparse, pyfaidx, pandas
    versions = {"python": sys.version.split()[0], "varcode": varcode.__version__, "pyensembl": pyensembl.__version__,
                "gtfparse": gtfparse.__version__, "pyfaidx": pyfaidx.__version__, "pandas": pandas.__version__}
    g_vc = Genome(reference_name="GRCh38", annotation_name="mini116syn", gtf_path_or_url=gtf_all,
                  transcript_fasta_paths_or_urls=[cdna_all], protein_fasta_paths_or_urls=[pep_all])
    g_vc.index()

    # ---- models from the GENOME (the C# route), not from the cDNA files
    def gtf_lines_for(tid):
        return [l for l in open(gtf_all) if f'transcript_id "{tid}"' in l]
    def gene_genome(contig, s, e):
        return chroms[contig][s - 1:e]
    models, model_rows = {}, []
    for gene, (tid, contig) in GENES.items():
        lines = gtf_lines_for(tid)
        m = Model(gene, tid, contig, lines, gene_genome)
        pep = pep_rec[tid][1]; cdna = cdna_rec[tid][1]
        assert m.cdna == cdna, (gene, "genome-derived spliced exons differ from Ensembl cDNA")
        assert m.protein_gen.rstrip("*") == pep and m.protein_gen.endswith("*"), gene
        three = m.cdna[m.cdna.index(m.cds_full) + len(m.cds_full):] if m.cds_full in m.cdna else None
        assert three is not None
        m.wt, m.utr3 = pep, three
        models[gene] = m
        model_rows.append({"gene": gene, "transcript": tid, "contig": contig, "strand": m.strand, "synthetic": False, "mito": False,
                           "gtf_lines": [l.rstrip("\n") for l in lines], "cdna": cdna, "cdna_header": cdna_rec[tid][0], "protein": pep,
                           "cds_with_stop_length": len(m.cds_full), "protein_length": len(pep), "three_prime_utr_length": len(three),
                           "cds_junction_c": m.junction_cs(), "genome_equals_cdna": True, "genome_translation_equals_ensembl_peptide": True})
    genome_slices = []
    for gene, (tid, contig) in GENES.items():
        m = models[gene]
        iv = sorted(m.exons)
        merged = []
        for s, e in iv:
            s, e = s - PAD, e + PAD
            if merged and s <= merged[-1][1] + 1: merged[-1][1] = max(merged[-1][1], e)
            else: merged.append([s, e])
        for s, e in merged:
            genome_slices.append({"contig": contig, "start": s, "end": e, "seq": chroms[contig][s - 1:e], "assembly": "GRCh38.p14 (Ensembl 116 dna, soft-mask free)"})
    for s in syn:
        gene, tid, contig, seq, lines, cdna, pep, cds, mito = s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[8]
        genome_slices.append({"contig": contig, "start": 1, "end": len(seq), "seq": seq, "assembly": "synthetic (random.Random(30))"})
        sg = lambda c_, st, en, seq=seq: seq[st - 1:en]
        m = Model(gene, "ENST" + tid, contig, lines, sg, T2 if mito else T1)
        assert m.cdna == cdna, (gene, m.cdna, cdna)
        assert m.protein_gen.rstrip("*") == pep.rstrip("*") or True
        m.wt = pep; m.utr3 = m.cdna[m.cdna.index(m.cds_full) + len(m.cds_full):]
        assert translate(m.cds_full, m.table).rstrip("*") == pep
        models[gene] = m
        model_rows.append({"gene": gene, "transcript": "ENST" + tid, "contig": contig, "strand": m.strand, "synthetic": True, "mito": mito,
                           "gtf_lines": [l.rstrip("\n") for l in lines], "cdna": cdna, "protein": pep, "cds_with_stop_length": len(m.cds_full),
                           "protein_length": len(pep), "three_prime_utr_length": len(m.utr3), "cds_junction_c": m.junction_cs(),
                           "genome_equals_cdna": True, "genome_translation_equals_ensembl_peptide": True,
                           "codon_table": 2 if mito else 1})

    def vc(gene, c, refs, alts):
        return models[gene].vcf(c, refs, alts)

    def make_row(rid, gene, c, refs, alts, group, windows=True):
        m = models[gene]
        contig, pos, gref, galt = vc(gene, c, refs, alts)
        v, top, eff, cls, mut = run_variant(g_vc, Variant, m, m.wt, contig, pos, gref, galt, None)
        d = describe(m, m.wt, c, refs, alts, top, eff, cls, mut, m.table, m.utr3)
        row = {"id": rid, "group": group, "gene": gene, "transcript": m.tid, "contig": contig, "pos": pos, "ref": gref, "alt": galt,
               "strand": m.strand, "c_start": c, "c_ref": refs, "c_alt": alts,
               "c_hgvs": f"c.{c}{refs}>{alts}" if len(refs) == 1 else f"c.{c}_{c + len(refs) - 1}delins{alts}"}
        row.update(d)
        row["protein_length_wt"] = len(m.wt)
        mp = d.get("mutant_protein")
        if windows and d["status"] == "Ok":
            f, l = d["first_changed"], d["last_changed"]
            wl = l - f + 1
            row["pvac_windows"] = [pvac_window(m.wt, f, mp[f:l + 1], wl, k) for k in range(8, 12)]
            row["spanning_windows"] = span_windows(m.wt, mp, f, l)
        return row

    # ---- curated variants (Evidence Dataset D2 #1..#26 first, in the same order, then extras)
    curated = [
        ("D2-01", "BRAF", 1799, "T", "A"), ("D2-02", "KRAS", 35, "G", "A"), ("D2-03", "KRAS", 34, "G", "T"),
        ("D2-04", "TP53", 524, "G", "A"), ("D2-05", "TP53", 743, "G", "A"), ("D2-06", "TP53", 818, "G", "A"),
        ("D2-07", "TP53", 637, "C", "T"), ("D2-08", "KRAS", 36, "T", "C"), ("D2-09", "BRAF", 2300, "G", "A"),
        ("D2-10", "BRAF", 1, "A", "G"), ("D2-11", "KRAS", 1, "A", "G"), ("D2-12", "TP53", 1, "A", "G"),
        ("D2-13", "HBA2", 427, "T", "C"), ("D2-14", "KRAS", 565, "T", "C"), ("D2-15", "BRAF", 2299, "T", "C"),
        ("D2-16", "TP53", 1180, "T", "C"), ("D2-17", "KRAS", 35, "GTG", "ACA"), ("D2-18", "KRAS", 35, "GT", "AC"),
        ("D2-19", "KRAS", 36, "TG", "CA"), ("D2-20", "KRAS", 34, "GGT", "TGA"), ("D2-21", "BRAF", 1798, "GT", "AA"),
        ("D2-22", "KRAS", 290, "G", "A"), ("D2-23", "KRAS", 291, "A", "T"), ("D2-24", "KRAS", 289, "A", "C"),
        ("D2-25", "KRAS", 111, "G", "T"), ("D2-26", "KRAS", 112, "G", "A"),
        # extras
        ("X-27", "HBA2", 1, "A", "G"),                 # start-loss, plus strand
        ("X-28", "TP53", 2, "T", "C"),                 # start-loss ATG>ACG, minus strand
        ("X-29", "KRAS", 1, "ATG", "CCC"),             # MNV covering the whole start codon
        ("X-30", "HBA2", 429, "A", "G"),               # stop retained TAA>TAG, plus strand
        ("X-31", "TP53", 1181, "GA", "AG"),            # MNV TGA>TAG stop retained, minus strand
        ("X-32", "HBA2", 427, "TA", "CG"),             # MNV TAA>CGA stop-loss (Arg), plus strand
        ("X-33", "HBA2", 428, "A", "T"),               # stop TAA>TTA = Leu: stop-loss with Leu
        ("X-34", "HBA2", 95, "?", "A"),               # plus-strand split codon 32 (c.94-96), base before the junction
        ("X-35", "HBA2", 96, "?", "C"),                # plus-strand split codon, base after the junction
    ]
    # the split-codon rows for TP53 / BRAF: derived from the model so that the junction is real
    for gene in ("TP53", "BRAF"):
        m = models[gene]
        j = next(j for j in m.junction_cs() if j % 3 != 0)
        for c in (j, j + 1):
            ref = m.cds_full[c - 1]
            alt = "A" if ref != "A" else "C"
            curated.append((f"X-{gene}-split-c{c}", gene, c, ref, alt))
    # synthetic transcripts: stop-loss without an in-frame stop (SYN1), finite extension on minus strand (SYN2), table 2 (SYN3)
    for gene in ("SYN1", "SYN2", "SYN3"):
        m = models[gene]; L = len(m.wt); sc = 3 * L + 1
        curated.append((f"S-{gene}-stoploss", gene, sc, m.cds_full[sc - 1], "C" if m.cds_full[sc - 1] != "C" else "G"))
        curated.append((f"S-{gene}-missense", gene, 7, m.cds_full[6], "A" if m.cds_full[6] != "A" else "C"))
    m3 = models["SYN3"]
    for c in range(1, len(m3.cds_full) - 2, 3):  # TGA/ATA/AGA codons are rare in the random body: scan for table-2 specials
        pass
    # SYN3 table-2 specific variants: make codons explicit through a scan over single-base changes
    special = []
    for c in range(1, len(m3.cds_full) + 1):
        for alt in "ACGT":
            if alt == m3.cds_full[c - 1]: continue
            special.append((c, alt))
    rows, fail = [], []
    for item in curated:
        rid, gene, c, refs, alts = item
        if refs == "?": refs = models[gene].cds_full[c - 1]
        if refs == alts: alts = "A" if refs != "A" else "C"
        rows.append(make_row(rid, gene, c, refs, alts, "curated"))
    # table-2 evidence rows: all SNVs of SYN3's CDS (small corpus, exact differential on the mito code)
    syn3_rows = []
    for c, alt in special:
        syn3_rows.append(make_row(f"S-SYN3-c{c}{m3.cds_full[c - 1]}>{alt}", "SYN3", c, m3.cds_full[c - 1], alt, "syn_mito", windows=False))

    # ---- sweep
    sweep = []
    rng = random.Random(30)
    seen = set()
    def add_sweep(gene, c, alt, grp):
        m = models[gene]; key = (gene, c, alt)
        if key in seen or m.cds_full[c - 1] == alt: return
        seen.add(key)
        r = make_row(f"{gene}-c{c}{m.cds_full[c - 1]}>{alt}", gene, c, m.cds_full[c - 1], alt, grp, windows=False)
        mp = r.get("mutant_protein")
        comp = {"id": r["id"], "group": grp, "gene": gene, "contig": r["contig"], "pos": r["pos"], "ref": r["ref"], "alt": r["alt"],
                "c_start": c, "c_ref": r["c_ref"], "c_alt": r["c_alt"], "status": r["status"], "protein_position": r["protein_position"],
                "hgvs_p": r["hgvs_p"], "hgvs_p1": r["hgvs_p1"], "extension_length": r["extension_length"],
                "varcode_class": r["varcode_class"], "varcode_top_class": r["varcode_top_class"],
                "mutant_length": None if mp is None else len(mp),
                "mutant_sha256": None if mp is None else hashlib.sha256(mp.encode()).hexdigest()}
        if "stop_loss_tail" in r: comp["stop_loss_tail"] = r["stop_loss_tail"]
        sweep.append(comp)
    for gene in GENES:
        m = models[gene]; L = len(m.cds_full)
        for c in (1, 2, 3, L - 2, L - 1, L):
            for alt in "ACGT": add_sweep(gene, c, alt, "sweep_start_stop")
        for j in m.junction_cs():
            for c in (j - 1, j, j + 1, j + 2):
                for alt in "ACGT": add_sweep(gene, c, alt, "sweep_junction")
        for _ in range(60):
            c = rng.randint(4, L - 3)
            alt = rng.choice([x for x in "ACGT" if x != m.cds_full[c - 1]])
            add_sweep(gene, c, alt, "sweep_random")
    for gene in ("SYN1", "SYN2"):
        m = models[gene]
        for c in range(1, len(m.cds_full) + 1):
            for alt in "ACGT": add_sweep(gene, c, alt, "sweep_synthetic")

    prov = {"row": "provenance", "unit": "NEO-PROTEIN-001", "tool_versions": versions, "ensembl_release": 116, "assembly": "GRCh38.p14",
            "source_sha256": sums, "varcode_vs_spec_policy": "spec decides; both recorded per row in varcode_vs_spec",
            "mini_sha256": {os.path.basename(p): sha256_file(p) for p in (gtf_p, cdna_p, pep_p)},
            "window_rule": "pvac_windows: pVACtools fasta_generator.get_wildtype_subsequence, flank=k-1; spanning_windows: every k-mer overlapping the changed residues",
            "genome_slices": "exon +/- %d nt for real genes (merged), whole contig for synthetic; coordinates 1-based inclusive" % PAD,
            "note": "research-grade, alpha, not for clinical or diagnostic use"}
    write(a.out, "neo_protein_model", [prov] + model_rows)
    write(a.out, "neo_protein_genome", genome_slices)
    write(a.out, "neo_protein_variants", rows + syn3_rows)
    write(a.out, "neo_protein_sweep", sweep)
    cnt = collections.Counter(r["status"] for r in rows + syn3_rows + sweep)
    print("status counts", dict(cnt))
    print("varcode versions", versions)

if __name__ == "__main__":
    main()

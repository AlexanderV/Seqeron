#!/usr/bin/env python3
"""HLA-DB-001 fixture oracle: writes the SYNTHETIC hand-specified IMGT/HLA-format fixtures and prints their expected values.

Everything here is invented (IDs HLA99xxx, genes with allele numbers 90-92, peptides and introns are fixed strings or seeded
random letters); NOTHING is copied or derived from IPD-IMGT/HLA files (CC BY-ND, no mirroring). Only the FORMAT follows
the IMGT/HLA files as read in docs/Evidence/HLA-DB-001-Evidence.md (EMBL hla.dat, Allelelist.txt, wmda hla_nom*.txt, FASTA,
release_version.txt, md5checksum.txt).
What it computes (from the specification below, independent of the C# code): the CDS join from feature locations, the protein
by the standard genetic code (own table, cross-checked with Biopython), the SQ header counts, FASTA wrapping, md5 sums, and the
37-position pseudosequences of the synthetic proteins by CONSTRUCTION (known edits of a synthetic reference, cross-checked by
a BLOSUM62 pairwise alignment, gap open -10 / extend -1, free end gaps = Evidence "Pseudosequence finding" method).
Usage:  python -I hla_db_fixture_oracle.py <out_dir> [--check]
        (default out_dir: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Hla; --check = do not write, compare bytes and exit 1 on drift)
Optional: pip install biopython==1.89 for the cross-checks (skipped with a notice when absent).
"""
import hashlib, json, os, random, sys

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', 'tests', 'Seqeron', 'Seqeron.Genomics.Tests', 'TestData', 'Hla'))
RND = random.Random(20261223)
RELEASE, DATE = 'IPD-IMGT/HLA 3.99.0', '2099-01-01'
SYN_AUTHOR = 'Seqeron test fixture (SYNTHETIC, not IPD-IMGT/HLA data)'

# ---- own genetic code (NCBI table 1, TCAG order) ----------------------------------------------------------------
B = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
BACK = {}
for cod, aa in CODON.items():
    BACK.setdefault(aa, cod)          # first codon in TCAG order
BACK['*'] = 'TAA'

def translate(nt, to_stop=True):
    out = []
    for i in range(0, len(nt) - 2, 3):
        a = CODON[nt[i:i + 3].upper()]
        if a == '*' and to_stop: break
        out.append(a)
    return ''.join(out)

def backtranslate(p, stop=True): return ''.join(BACK[a] for a in p) + (BACK['*'] if stop else '')
def filler(n, head='', tail=''):
    body = ''.join(RND.choice('acgt') for _ in range(n - len(head) - len(tail)))
    return head + body + tail

# ---- synthetic alleles -------------------------------------------------------------------------------------------
P1 = 'MKTAYIAKQRQISFVKSHFSRQLEEDLGLIEGPAGWHNPDCVTTMSRYLDGIPQLKGAWYRVNEHFSTDP'   # 70 aa
P3 = 'GSHSMRYFVTSVSRPGRGEPRFIAVGYV'                                              # 28 aa (partial CDS)
P5 = 'MRLLPALLCLVLGTAAQVSA'                                                       # 20 aa (MICA-style)
assert (len(P1), len(P3), len(P5)) == (70, 28, 20), (len(P1), len(P3), len(P5))
CDS1 = backtranslate(P1)                                                           # 213 nt incl. stop
EXON_LEN = [33, 45, 36, 39, 30, 30]; assert sum(EXON_LEN) == len(CDS1) == 213
INTRON_LEN = [96, 74, 102, 80, 98]
U5, U3 = filler(12), filler(10)

def build_genomic(cds, exon_len, intron_len, u5, u3):
    parts, locs, pos, off = [u5.lower()], [], len(u5), 0
    for i, L in enumerate(exon_len):
        locs.append((pos + 1, pos + L)); parts.append(cds[off:off + L].lower()); pos += L; off += L
        if i < len(intron_len):
            parts.append(filler(intron_len[i], 'gt', 'ag')); pos += intron_len[i]
    parts.append(u3.lower())
    return ''.join(parts), locs

# deterministic introns: generate once, reuse for the N allele
G1, LOC1 = build_genomic(CDS1, EXON_LEN, INTRON_LEN, U5, U3)
# N allele: codon 20 (CDS 0-based 57..59) -> TAA (premature stop); same coordinates
CDS2 = CDS1[:57] + 'TAA' + CDS1[60:]
G2 = G1[:LOC1[1][0] - 1 + (57 - EXON_LEN[0])] + 'taa' + G1[LOC1[1][0] - 1 + (57 - EXON_LEN[0]) + 3:]
assert len(G2) == len(G1) and translate(CDS2) == P1[:19] and G2 != G1
# (codon 20 lies wholly inside exon 2: cds offsets 33..77)
assert EXON_LEN[0] <= 57 and 60 <= EXON_LEN[0] + EXON_LEN[1]

# partial allele HLA99011: codon_start=2, location join(<1..46,59..>97)
CDS3 = 'G' + backtranslate(P3, stop=False)        # 1 leading nt of a partial codon + 28 codons = 85 nt
assert len(CDS3) == 85
G3 = CDS3[:46].lower() + filler(12, 'gt', 'ag') + CDS3[46:].lower()
LOC3 = [(1, 46), (59, 97)]; assert len(G3) == 97

# pseudo allele HLA99012: frame-broken CDS join(1..60,80..120), /pseudo, no translation
G4 = filler(120); LOC4 = [(1, 60), (80, 120)]

# MICA-style allele HLA99009 (no HLA- prefix in DE and /allele), 2 exons of 30 + 33
CDS5 = backtranslate(P5); assert len(CDS5) == 63
G5 = filler(7).lower() + CDS5[:30].lower() + filler(14, 'gt', 'ag') + CDS5[30:].lower() + filler(9).lower()
LOC5 = [(8, 37), (52, 84)]; assert len(G5) == 93 and (G5[7:37] + G5[51:84]).upper() == CDS5

def join_cds(g, locs):
    return ''.join(g[a - 1:b] for a, b in locs).upper()
assert join_cds(G1, LOC1) == CDS1 and join_cds(G2, LOC1) == CDS2 and join_cds(G5, LOC5) == CDS5
assert join_cds(G3, LOC3) == CDS3

ALLELES = [  # (id, name)
    ('HLA99001', 'A*90:01:01:01'), ('HLA99002', 'A*90:01:01:02N'), ('HLA99003', 'A*90:01:02'),
    ('HLA99004', 'A*90:02:01:01'), ('HLA99005', 'A*90:02:01:02L'), ('HLA99006', 'A*90:03'),
    ('HLA99007', 'B*91:01:01:01'), ('HLA99008', 'B*91:02:01Q'), ('HLA99009', 'MICA*090:01'),
    ('HLA99010', 'A*90:04:01:01'), ('HLA99011', 'A*90:05:01:01'), ('HLA99012', 'A*90:06:01:01'),
    ('HLA99013', 'B*91:03:01'), ('HLA99014', 'HFE*902')]

def hdr(fn, extra=''):
    return (f'# file: {fn}\n# date: {DATE}\n# version: {RELEASE}\n# origin: https://example.invalid/synthetic/{fn}\n'
            f'# repository: https://example.invalid/synthetic/{fn}\n# author: {SYN_AUTHOR}\n')

files = {}
files['release_version.txt'] = ('# file: release_version.txt\n# date: %s\n# version: %s\n# origin: https://example.invalid/synthetic/release_version.txt\n'
                                '# repository: https://example.invalid/synthetic/release_version.txt\n# author: %s' % (DATE, RELEASE, SYN_AUTHOR))  # no final LF, like the real file
files['Allelelist.txt'] = hdr('Allelelist.txt') + 'AlleleID,Allele\n' + ''.join(f'{i},{n}\n' for i, n in ALLELES)
files['hla_nom_g.txt'] = hdr('hla_nom_g.txt') + '\n'.join([
    'A*;90:01:01:01/90:01:01:02N/90:01:02;90:01:01G', 'A*;90:02:01:01/90:02:01:02L;90:02:01G', 'A*;90:03;', 'A*;90:04:01:01;',
    'A*;90:05:01:01;', 'A*;90:06:01:01;', 'B*;91:01:01:01;', 'B*;91:02:01Q/91:03:01;91:01:01G', 'MICA*;090:01;', 'HFE*;902;']) + '\n'
files['hla_nom_p.txt'] = hdr('hla_nom_p.txt') + '\n'.join([
    'A*;90:01:01:01/90:01:02;90:01P', 'A*;90:02:01:01/90:02:01:02L;90:02P', 'A*;90:03;', 'A*;90:04:01:01;', 'A*;90:05:01:01;',
    'A*;90:06:01:01;', 'B*;91:01:01:01/91:03:01;91:01P', 'B*;91:02:01Q;', 'MICA*;090:01;', 'HFE*;902;']) + '\n'
files['hla_nom.txt'] = hdr('hla_nom.txt') + '\n'.join([
    'A;90;19680101;;;', 'A*;90:01:01:01;19890801;;;', 'A*;90:01:01:02N;20050429;;;',
    'A*;9005N;19990216;20010717;90:01:01:02N;Sequence identical', 'Cw;11;19871121;19911114;1;Sequence error']) + '\n'

def wrap_fasta(h, seq): return h + '\n' + ''.join(seq[i:i + 60] + '\n' for i in range(0, len(seq), 60))
def fasta(recs): return ''.join(wrap_fasta(f'>HLA:{i} {n} {len(s)} bp', s.upper()) for i, n, s in recs)
NAME = dict(ALLELES)
files['hla_prot.fasta'] = fasta([('HLA99001', NAME['HLA99001'], P1), ('HLA99002', NAME['HLA99002'], P1[:19]),
                                 ('HLA99009', NAME['HLA99009'], P5), ('HLA99011', NAME['HLA99011'], P3)])
files['hla_nuc.fasta'] = fasta([('HLA99001', NAME['HLA99001'], CDS1), ('HLA99002', NAME['HLA99002'], CDS2), ('HLA99009', NAME['HLA99009'], CDS5)])
files['hla_gen.fasta'] = fasta([('HLA99001', NAME['HLA99001'], G1), ('HLA99002', NAME['HLA99002'], G2),
                                ('HLA99009', NAME['HLA99009'], G5), ('HLA99012', NAME['HLA99012'], G4)])

# ---- hla.dat (EMBL) ----------------------------------------------------------------------------------------------
def ft(key, text):                      # key at column 6, text at column 22 (file reality, Evidence point 9)
    return 'FT   ' + key.ljust(16) + text + '\n'
def ftq(q): return 'FT' + ' ' * 19 + q + '\n'
def wrap_loc(loc):
    lines, cur = [], ''
    for piece in loc.split(','):
        piece = piece + ','
        if cur and len(cur) + len(piece) > 59: lines.append(cur); cur = ''
        cur += piece
    lines.append(cur.rstrip(','))      # drop the trailing comma of the last piece
    return lines
def cds_feature(locs, extra_first, qual, trans, partial5=False, partial3=False):
    s = ['%s%d..%s%d' % ('<' if (partial5 and i == 0) else '', a, '>' if (partial3 and i == len(locs) - 1) else '', b) for i, (a, b) in enumerate(locs)]
    loc = 'join(' + ','.join(s) + ')' if len(s) > 1 else s[0]
    ls = wrap_loc(loc) if len(loc) > 59 else [loc]
    out = ft('CDS', ls[0]) + ''.join(ftq(l) for l in ls[1:])
    out += ''.join(ftq(q) for q in qual)
    if trans:
        chunks = [trans[:45]] + [trans[i:i + 58] for i in range(45, len(trans), 58)]
        for k, c in enumerate(chunks):
            out += ftq(('/translation="' if k == 0 else '') + c + ('"' if k == len(chunks) - 1 else ''))
    return out, ls
def sq_block(seq):
    c = {b: seq.upper().count(b) for b in 'ACGT'}; other = len(seq) - sum(c.values())
    out = f'SQ   Sequence {len(seq)} BP; {c["A"]} A; {c["C"]} C; {c["G"]} G; {c["T"]} T; {other} other;\n'
    if not seq: return out + ' ' * 76 + '0\n', c
    for i in range(0, len(seq), 60):
        ch = seq[i:i + 60]; blocks = ' '.join(ch[j:j + 10] for j in range(0, len(ch), 10))
        out += ('     ' + blocks).ljust(70) + '%10d\n' % (i + len(ch))
    return out, c
CC = ('CC   --------------------------------------------------------------------------\n'
      'CC   IPD-IMGT/HLA Release Version 3.99.0\n'
      'CC   SYNTHETIC TEST FIXTURE written by hand for Seqeron; not IPD-IMGT/HLA data.\n'
      'CC   --------------------------------------------------------------------------\n')
def entry_head(i, sv, n, dt_c, dt_u, de_lines, kw, stub=False):
    s = f'ID   {i}; SV {sv}; standard; DNA; HUM; {n} BP.\nXX\nAC   {i};\nXX\nSV   {i}.{sv}\nXX\n'
    s += f'DT   {dt_c}\nDT   {dt_u}\nXX\n' + ''.join(f'DE   {d}\n' for d in de_lines) + 'XX\n'
    if kw: s += f'KW   {kw}\nXX\n'
    s += 'OS   Homo Sapiens (human)\nOC   Eukaryota; Metazoa.\nXX\n' + CC + 'XX\n'
    return s
EXP = {}                                     # expected values, printed at the end
dat = ''

def live_entry(i, name, g, locs, de, kw, gene, allele_q, trans, exons, introns, extra_qual=(), p5=False, p3=False,
               codon_start=1, extra_ft='', utr=()):
    global dat
    cds_text, ls = cds_feature(locs, None, extra_qual_first(codon_start, extra_qual, gene, allele_q), trans, p5, p3)
    s = entry_head(i, 1 + (len(g) % 3), len(g), '01-JAN-2099 (Rel. 3.99.0, Created, Version 1)', '01-JAN-2099 (Rel. 3.99.0, Last Updated, Version 1)', [de], kw)
    s += 'FH   Key             Location/Qualifiers\nFH\n'
    s += ft('source', f'1..{len(g)}') + ftq('/organism="Homo sapiens"') + ftq('/mol_type="genomic DNA"') + ftq('/cell_line="SYN-1"') + ftq('/cell_line="SYN-2"')
    for a, b, lab in utr: s += ft('UTR', f'{a}..{b}')
    s += cds_text + extra_ft
    for k, (a, b, num) in enumerate(exons): s += ft('exon', f'{a}..{b}') + ftq(f'/number="{num}"')
    for k, (a, b, num) in enumerate(introns): s += ft('intron', f'{a}..{b}') + ftq(f'/number="{num}"')
    sq, comp = sq_block(g)
    dat += s + sq + '//\n'
    EXP[i] = {'name': name, 'bp': len(g), 'sq': comp, 'cds_location_lines': ls, 'cds_len': sum(b - a + 1 for a, b in locs)}

def extra_qual_first(codon_start, extra, gene, allele_q):
    return [f'/codon_start={codon_start}'] + list(extra) + [f'/gene="{gene}"', f'/allele="{allele_q}"', f'/product="MHC SYNTHETIC {allele_q} sequence"']

def exon_intron(locs, glen):
    ex = [(a, b, k + 1) for k, (a, b) in enumerate(locs)]
    it = [(locs[k][1] + 1, locs[k + 1][0] - 1, k + 1) for k in range(len(locs) - 1)]
    return ex, it

# entry 1: complete 6-exon allele (wrapped CDS location, wrapped translation, repeated qualifier, unknown FT key)
ex, it = exon_intron(LOC1, len(G1))
live_entry('HLA99001', NAME['HLA99001'], G1, LOC1, 'HLA-A*90:01:01:01, Human MHC Class I sequence', 'Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*90:01:01:01;',
           'HLA-A', 'HLA-A*90:01:01:01', P1, ex, it, utr=[(1, 12, 0), (LOC1[-1][1] + 1, len(G1), 0)],
           extra_ft=ft('misc_feature', '3..7') + ftq('/note="unknown key, tolerated"'))
ex, it = exon_intron(LOC1, len(G2))
live_entry('HLA99002', NAME['HLA99002'], G2, LOC1, 'HLA-A*90:01:01:02N, Human MHC Class I sequence', 'Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*90:01:01:02N;',
           'HLA-A', 'HLA-A*90:01:01:02N', P1[:19], ex, it)
live_entry('HLA99011', NAME['HLA99011'], G3, LOC3, 'HLA-A*90:05:01:01, Human MHC Class I sequence (partial)', 'Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*90:05:01:01;',
           'HLA-A', 'HLA-A*90:05:01:01', P3, [(1, 46, 2), (59, 97, 3)], [(47, 58, 2)], extra_qual=['/partial'], p5=True, p3=True, codon_start=2)
live_entry('HLA99012', NAME['HLA99012'], G4, LOC4, 'HLA-A*90:06:01:01, Human MHC Class I sequence', 'Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*90:06:01:01;',
           'HLA-A', 'HLA-A*90:06:01:01', None, [(1, 60, 1), (80, 120, 2)], [(61, 79, 1)], extra_qual=['/pseudo'])
live_entry('HLA99009', NAME['HLA99009'], G5, LOC5, 'MICA*090:01, Human MHC Class I chain-related gene', 'Human MHC; MICA; Allele; MICA*090:01;',
           'MICA', 'MICA*090:01', P5, [(8, 37, 1), (52, 84, 2)], [(38, 51, 1)])
# stubs
dat += entry_head('HLA99900', 1, 0, '16-FEB-1999 (Rel. 1.01.2, Created, Version 1)', '16-FEB-1999 (Rel. 1.01.2, Last Updated, Version 1)',
                  ['HLA-A*9005N, Human MHC Class I sequence', 'Sequence shown to be identical to A*90:01:01:02N (July 2001)'], 'Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*9005N;') + sq_block('')[0] + '//\n'
dat += entry_head('HLA99901', 1, 0, '16-FEB-1999 (Rel. 1.01.2, Created, Version 1)', '16-FEB-1999 (Rel. 1.01.2, Last Updated, Version 1)', ['2011)'], None) + sq_block('')[0] + '//\n'
files['hla.dat'] = dat

# ---- pseudosequence fixture --------------------------------------------------------------------------------------
POS37 = [7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199]
SIG = 24
SIGPEP = 'MKTLLLTLVVVTIVCLDLGYTGSA'; assert len(SIGPEP) == SIG
R = random.Random(777)
MATURE = ''.join(R.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(246))
REF = SIGPEP + MATURE; assert len(REF) == 270
def mutate(base, edits):
    """edits: list of ('sub', idx1, aa) | ('del', idx1) | ('ins_after', idx1, aas) | ('trunc', n); idx1 = 1-based PRECURSOR index of REF.
    returns (query, map) with map[ref_idx1] = query_idx0 or None."""
    seq = list(base); mp = {i + 1: i for i in range(len(base))}
    for e in edits:
        if e[0] == 'sub': seq[mp[e[1]]] = e[2]
        elif e[0] == 'del':
            q = mp[e[1]]; del seq[q]; mp = {k: (None if v is None else (None if k == e[1] else (v - 1 if v > q else v))) for k, v in mp.items()}
        elif e[0] == 'ins_after':
            q = mp[e[1]]; seq[q + 1:q + 1] = list(e[2]); mp = {k: (None if v is None else (v + len(e[2]) if v > q else v)) for k, v in mp.items()}
        elif e[0] == 'trunc':
            seq = seq[:e[1]]; mp = {k: (v if v is not None and v < e[1] else None) for k, v in mp.items()}
    return ''.join(seq), mp
def pseudo(q, mp, ref=REF):
    return ''.join(q[mp[p + SIG]] if mp.get(p + SIG) is not None else 'X' for p in POS37)
def other(a): return 'W' if a != 'W' else 'Y'
PSEUDO_VARIANTS = [
    ('HLA99101', 'A*92:01', []),                                                                                  # the reference itself
    ('HLA99102', 'A*92:02', [('sub', p + SIG, other(MATURE[p - 1])) for p in (7, 45, 102, 171, 199)] + [('sub', 30 + SIG, other(MATURE[29]))]),  # 5 position + 1 non-position substitution
    ('HLA99103', 'A*92:03', [('del', 36 + SIG)]),                                                                # deletion upstream of position 45 (36 is not a position)
    ('HLA99104', 'A*92:04', [('del', 59 + SIG)]),                                                                # the residue of position 59 itself is deleted -> X
    ('HLA99105', 'A*92:05', [('trunc', 150 + SIG)]),                                                             # truncated after mature 150 -> positions > 150 are X
    ('HLA99106', 'A*92:06', [('ins_after', 100 + SIG, 'WH')]),                                                   # 2-residue insertion after mature 100
]
pseudo_exp, pf = {}, ''
for i, n, ed in PSEUDO_VARIANTS:
    q, mp = mutate(REF, ed); pseudo_exp[i] = (n, q, pseudo(q, mp)); pf += wrap_fasta(f'>HLA:{i} {n} {len(q)} bp', q)
files['hla_prot_pseudo.fasta'] = pf

files['.gitattributes'] = '* -text\n'
files['README.SYNTHETIC.txt'] = ('All files in this directory are SYNTHETIC test fixtures written by hand (generator: tools/review/oracles/B29/hla_db_fixture_oracle.py).\n'
                                 'They follow the FORMAT of IPD-IMGT/HLA release files (CC BY-ND) but contain invented identifiers, names and sequences;\n'
                                 'no IPD-IMGT/HLA data is copied or derived. Bytes are significant (md5checksum.txt): keep LF line endings.\n')
listed = [f for f in sorted(files) if f not in ('.gitattributes', 'README.SYNTHETIC.txt')]
files['md5checksum.txt'] = ''.join(f'MD5 ({f}) = {hashlib.md5(files[f].encode()).hexdigest()}\n' for f in listed)

# ---- cross-checks and expected-value report ------------------------------------------------------------------------
for i, g, locs, tr in (('HLA99001', G1, LOC1, P1), ('HLA99002', G2, LOC1, P1[:19]), ('HLA99009', G5, LOC5, P5)):
    assert translate(join_cds(g, locs)) == tr
assert translate(CDS3[1:], to_stop=False) == P3
try:
    from Bio.Seq import Seq
    for c, t in ((CDS1, P1), (CDS2, P1[:19]), (CDS5, P5)): assert str(Seq(c).translate(to_stop=True)) == t
    assert str(Seq(CDS3[1:]).translate()) == P3
    from Bio import Align
    al = Align.PairwiseAligner(); al.mode = 'global'; al.end_gap_score = 0; al.open_gap_score = -10; al.extend_gap_score = -1
    al.substitution_matrix = Align.substitution_matrices.load('BLOSUM62')
    for i, n, ed in PSEUDO_VARIANTS:
        q, _ = mutate(REF, ed); m = {}
        a = al.align(REF, q)[0]
        for (rs, re_), (qs, qe) in zip(*a.aligned):
            for k in range(re_ - rs): m[rs + k + 1] = qs + k
        assert pseudo(q, m) == pseudo_exp[i][2], (i, pseudo(q, m), pseudo_exp[i][2])
    print('Biopython cross-checks OK', file=sys.stderr)
except ImportError:
    print('Biopython not installed: cross-checks skipped', file=sys.stderr)

def main():
    out = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('--') else DEFAULT_OUT
    check = '--check' in sys.argv; drift = []
    for f, t in files.items():
        p = os.path.join(out, f); b = t.encode('ascii')
        if check:
            if not os.path.exists(p) or open(p, 'rb').read() != b: drift.append(f)
        else:
            os.makedirs(out, exist_ok=True); open(p, 'wb').write(b)
    rep = {'release': RELEASE, 'date': DATE, 'md5': {f: hashlib.md5(files[f].encode()).hexdigest() for f in listed},
           'entries': EXP, 'cds': {'HLA99001': CDS1, 'HLA99002': CDS2, 'HLA99011_joined': CDS3, 'HLA99009': CDS5},
           'proteins': {'HLA99001': P1, 'HLA99002': P1[:19], 'HLA99011': P3, 'HLA99009': P5},
           'pseudo_positions': POS37, 'pseudo_ref_precursor': REF,
           'pseudo': {i: {'name': n, 'len': len(q), 'pseudoseq': s} for i, (n, q, s) in pseudo_exp.items()}}
    print(json.dumps(rep, indent=1, sort_keys=True))
    if check and drift: print('DRIFT:', drift, file=sys.stderr); sys.exit(1)

if __name__ == '__main__': main()

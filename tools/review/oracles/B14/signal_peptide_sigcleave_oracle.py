#!/usr/bin/env python3
"""Oracle for PROTMOTIF-SP-001 (ProteinMotifFinder.PredictSignalPeptide / FindSignalPeptideCleavageSites).

Reference program: EMBOSS 6.6.0 `sigcleave` (Debian/Ubuntu package `emboss`), with its own data/Esig.euk, Esig.pro.

  signal_peptide_sigcleave_oracle.py verify FASTA          port below == sigcleave binary, both matrices, all hits >= 0
  signal_peptide_sigcleave_oracle.py sites FASTA           TSV of the port: id, matrix, rule, search, minweight, mature start, score
  signal_peptide_sigcleave_oracle.py accuracy SP.tsv NEG.tsv
        SP.tsv / NEG.tsv: UniProt TSV with columns accession, ft_signal, sequence. Queries used (UniProtKB, 2026-12):
          reviewed:true AND organism_id:9606 AND ft_signal_exp:*             (human, 741 with a known end)
          reviewed:true AND organism_id:83333 AND ft_signal_exp:*            (E. coli K-12, 133)
          reviewed:true AND organism_id:9606 AND cc_scl_term_exp:SL-0091 NOT ft_signal:* NOT ft_transmem:*   (cytosol, 488)

Sites with fewer than 13 upstream residues are excluded by default: sigcleave.c starts the column index at 0 even when
the window is cut at the N-terminus, so residue 1 is scored as position -13 whatever the site is. The option
TruncatedWindows (B14 R2-9) reproduces them; `verify` compares sigcleave's complete report with it, for the sequences and
for their first 1..30 residues. `truncated FASTA` prints reports of the binary (minweight 0) for a sample of short sequences:
sequence, matrix, mature start:score in the order printed. Its output is TestData/SignalPeptide/sigcleave_truncated_windows.tsv.
sigcleave rejects sequences with B, Z, U, X or * (and then stops), so `verify` leaves them out; BioPerl's
Bio::Tools::Sigcleave lets such letters contribute 0, as the port does.
"""
import csv
import math
import re
import struct
import subprocess
import sys
import tempfile

DATA = '/usr/share/EMBOSS/data/'


def read_fasta(path):
    name, out = None, {}
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            out[name] = ''
        else:
            out[name] += line.strip()
    return out


def read_counts(name):
    rows = (line.split() for line in open(DATA + name) if not line.startswith('#'))
    return {f[0]: [float(x) for x in f[1:]] for f in rows if len(f) == 17}


def weights(counts, zero):
    return {a: [math.log((v[c] or (zero if c in (10, 12) else 1.0)) / v[15]) for c in range(15)]
            for a, v in counts.items()}


def scan(seq, w, last=None):
    """[(mature start, 1-based; score)]"""
    seq = seq.upper()
    return [(i + 1, sum(w[seq[i - 13 + c]][c] for c in range(15) if i - 13 + c < len(seq) and seq[i - 13 + c] in w))
            for i in range(13, min(len(seq), last or len(seq)))]


def f32(x):
    return struct.unpack('f', struct.pack('f', x))[0]


def weights32(counts, zero):
    """the matrix as sigcleave_readSig computes it: float32 counts, quotient and logarithm"""
    return {a: [f32(math.log(f32(f32(v[c] or (zero if c in (10, 12) else 1.0)) / f32(v[15])))) for c in range(15)]
            for a, v in counts.items()}


def report(seq, w, minweight):
    """sigcleave's list: no truncated window before the best site. The sums are float32 as in sigcleave.c, because the
    windows of a short sequence often hold the same weights and the rounding then decides which site is the best."""
    hits = []
    for i in range(len(seq)):
        score = 0.0
        for c, a in enumerate(seq[max(0, i - 13):i + 2]):
            score = f32(score + (w[a][c] if a in w else 0.0))
        if score > minweight:
            hits.append((i + 1, score))
    hits.sort(key=lambda x: (-x[1], x[0]))
    return [h for h in hits if h[0] >= min(14, hits[0][0])]


EUK, PRO = read_counts('Esig.euk'), read_counts('Esig.pro')
W = {('euk', '1987'): weights(EUK, 1e-10), ('pro', '1987'): weights(PRO, 1e-10),
     ('euk', '1986'): weights(EUK, 1 / 161), ('pro', '1986'): weights(PRO, 1 / 36)}
W32 = {'euk': weights32(EUK, 1e-10), 'pro': weights32(PRO, 1e-10)}


def sigcleave(fasta, prokaryote, truncated=False, minweight=0):
    with tempfile.NamedTemporaryFile('r') as out:
        subprocess.run(['sigcleave', '-sequence', fasta, '-minweight', str(minweight), '-rformat', 'excel', '-outfile', out.name]
                       + (['-prokaryote'] if prokaryote else []), check=True, stderr=subprocess.DEVNULL)
        hits = {}
        for f in csv.reader(open(out.name), delimiter='\t'):
            if f and f[0] != 'SeqName' and (truncated or int(f[2]) >= 13):
                hits.setdefault(f[0], {})[int(f[2]) + 1] = float(f[3])
        return hits


def verify(fasta):
    seqs = {name: seq for name, seq in read_fasta(fasta).items() if not set(seq) - set(EUK)}
    clean = tempfile.NamedTemporaryFile('w', suffix='.fa')
    clean.writelines(f'>{name}\n{seq}\n' for name, seq in seqs.items())
    clean.flush()
    for matrix in ('euk', 'pro'):
        ref, n, bad = sigcleave(clean.name, matrix == 'pro'), 0, 0
        for name, seq in seqs.items():
            ours = {p: s for p, s in scan(seq, W[matrix, '1987']) if s > 5e-4}
            theirs = {p: s for p, s in ref.get(name, {}).items() if s >= 1e-3}
            ours = {p: s for p, s in ours.items() if s >= 1e-3 or p in theirs}
            n += len(theirs)
            if ours.keys() != theirs.keys() or any(abs(ours[p] - theirs[p]) > 6e-4 for p in theirs):
                bad += 1
                print('DIFF', matrix, name, set(ours) ^ set(theirs))
        print(f'{matrix}: {len(seqs)} sequences, {n} sigcleave hits, {bad} sequences differ')
    verify_truncated({**seqs, **{f'{name}_{k}': seq[:k] for name, seq in seqs.items() for k in range(1, 31) if k < len(seq)}})


def verify_truncated(seqs):
    clean = tempfile.NamedTemporaryFile('w', suffix='.fa')
    clean.writelines(f'>{name}\n{seq}\n' for name, seq in seqs.items())
    clean.flush()
    for matrix in ('euk', 'pro'):
        for minweight in (0, 3.5):
            ref, n, cut, bad = sigcleave(clean.name, matrix == 'pro', True, minweight), 0, 0, 0
            for name, seq in seqs.items():
                ours, theirs = report(seq, W32[matrix], minweight), list(ref.get(name, {}).items())
                n, cut = n + len(theirs), cut + sum(p < 14 for p, _ in theirs)
                # same sites, same first (best) site, same scores to the three printed decimals, and the same order of scores
                if (dict(ours).keys() != dict(theirs).keys() or ours[:1] and ours[0][0] != theirs[0][0]
                        or any(abs(a[1] - b[1]) > 6e-4 for a, b in zip(ours, theirs))):
                    bad += 1
                    print('DIFF truncated', matrix, minweight, name, ours, theirs)
            print(f'{matrix}, truncated windows, minweight {minweight}: {len(seqs)} sequences, {n} sigcleave hits, '
                  f'{cut} of them truncated, {bad} sequences differ')


def truncated(fasta):
    seqs = [s for s in read_fasta(fasta).values() if not set(s) - set(EUK)]
    cuts = [s[:k] for s in seqs[::60] for k in (*range(1, 8), 13, 14, 15, 45)]
    # and the short ones in which the best site depends on the rounding of the float32 sum
    for s in {s[:k]: 0 for s in seqs for k in range(1, 8)}:
        for matrix in ('euk', 'pro'):
            double = max(range(len(s)), key=lambda i: (sum(W[matrix, '1987'][a][c] for c, a in enumerate(s[:i + 2])), -i))
            hits = report(s, W32[matrix], 1e-6)
            if hits and hits[0][0] != double + 1:
                cuts.append(s)
    cuts = list(dict.fromkeys(cuts))
    clean = tempfile.NamedTemporaryFile('w', suffix='.fa')
    clean.writelines(f'>s{i}\n{s}\n' for i, s in enumerate(cuts))
    clean.flush()
    for matrix in ('euk', 'pro'):
        ref = sigcleave(clean.name, matrix == 'pro', True)
        for i, s in enumerate(cuts):
            hits = [(p, x) for p, x in ref.get(f's{i}', {}).items() if x > 0]
            print(s, matrix, ' '.join(f'{p}:{x:.3f}' for p, x in hits), sep='\t')


def sites(fasta):
    for name, seq in read_fasta(fasta).items():
        for (matrix, rule), w in W.items():
            for last in (None, 40):
                for pos, score in sorted(scan(seq, w, last), key=lambda x: (-x[1], x[0])):
                    if len(seq) >= 15 and score >= 3.5:
                        print(name, matrix, rule, last or 'all', 3.5, pos, repr(score), sep='\t')


def accuracy(positives, negatives):
    rows = lambda p: list(csv.reader(open(p), delimiter='\t'))[1:]
    pos = [(r[2], int(m.group(1))) for r in rows(positives) if (m := re.search(r'SIGNAL 1\.\.(\d+);', r[1]))]
    neg = [r[2] for r in rows(negatives)]
    top = lambda s, w, last: max(scan(s, w, last), key=lambda x: (x[1], -x[0]))
    for (matrix, rule), w in W.items():
        for last in (None, 40):
            p, q = [top(s, w, last) for s, _ in pos], [top(s, w, last)[1] for s in neg]
            print(matrix, rule, 'first', last or 'all', f'site {sum(a[0] == e + 1 for a, (_, e) in zip(p, pos)) / len(p):.3f}',
                  *(f'>={t}: accepted {sum(a[1] >= t for a in p) / len(p):.3f} false positives {sum(x >= t for x in q) / len(q):.3f}'
                    for t in (3.5, 7.5)))


if __name__ == '__main__':
    {'verify': verify, 'sites': sites, 'truncated': truncated, 'accuracy': accuracy}[sys.argv[1]](*sys.argv[2:])

#!/usr/bin/env python3
"""ALIGN-MULTI-001 (audit A2-14g, B09 WP105 / F396) oracle: ClustalW 2.1 profile files in the other input formats (RSF / EMBL feature tables and gap-penalty masks, MSF, PIR, FASTA).

Seqeron API: ClustalWProgram.Run (-PROFILE1 / -PROFILE2 with -PROFILE or -SEQUENCES; ClustalWInputReader.Read with profileNumber 1 / 2 = the structure of the profile).

Reference (run here): the installed `clustalw` 2.1 (Debian 2.1+lgpl-7).  Every case is run TWICE in two fresh temporary directories; a case whose runs differ is NOT an oracle row.

One group `profile` (>= 300 sets) and one group `align` (-ALIGN of gap-free PIR / Pearson / RSF / EMBL files, all output formats): two aligned profiles (rows of equal length with gaps) written as RSF (`feature s e x n c HELIX|STRAND` lines), EMBL / Swiss-Prot (`FT   HELIX|STRAND s e`, `GM   v s e`), MSF, PIR or FASTA;
-PROFILE | -SEQUENCES, -TYPE, -OUTPUT=CLUSTAL|GDE|FASTA|PIR|NEXUS, -SECSTROUT=STRUCTURE|MASK|BOTH|NONE, -NOSECSTR1/2 and the eight gap / end parameters; the files written (alignment, trees) are compared.

Output: JSON lines (gzip) {"id","group":"profile","mode":"files","args","files","stdout","stderr","rc","out"}.
Usage: python3 scripts/alignment/generate_clustalw_profile_formats_oracle.py OUTFILE.jsonl.gz [sets=300] [seed=15]      (needs `clustalw` on PATH)
"""
import gzip, os, random, sys, json
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import generate_clustalw_tree_oracle as T  # noqa: E402
import generate_clustalw_input_formats_oracle as F  # noqa: E402


def feature_positions(rnd, L):
    s = rnd.randint(1, max(1, L))
    e = min(L + rnd.choice([0, 0, 0, 1, 3, L]), s + rnd.randint(0, 20))
    return s, max(e, 1)


def write_rsf(rnd, kind, names, rows, L):
    lines = F.w_rsf(rnd, kind, names, rows)
    # features before the `sequence` line of one or two entries
    out, entry = [], -1
    featured = set(rnd.sample(range(len(names)), rnd.randint(1, min(2, len(names))))) if rnd.random() < 0.85 else set()
    for line in lines:
        if line == '{':
            entry += 1
        if line == 'sequence' and entry in featured:
            for _ in range(rnd.randint(1, 4)):
                s, e = feature_positions(rnd, L)
                out.append(f'feature  {s} {e} 0 {rnd.choice(["ft", "h1", "x"])} {rnd.choice(["a", "b"])} {rnd.choice(["HELIX", "HELIX", "STRAND", "STRAND", "TURN", "helix"])}')
        out.append(line)
    return out


def write_embl(rnd, kind, names, rows, L):
    lines = F.w_embl(rnd, kind, names, rows)   # the rows with their gaps (a profile)
    out, entry = [], -1
    featured = set(rnd.sample(range(len(names)), rnd.randint(1, min(2, len(names))))) if rnd.random() < 0.85 else set()
    mask = rnd.random() < 0.35
    for line in lines:
        if line.startswith('ID'):
            entry += 1
        if line.startswith('SQ') and entry in featured:
            for _ in range(rnd.randint(1, 4)):
                s, e = feature_positions(rnd, L)
                if mask:
                    out.append(f'GM   {rnd.choice([1, 2, 3, 5, 9, 0, 10])} {s} {e}')
                else:
                    out.append(f'FT   {rnd.choice(["HELIX", "HELIX", "STRAND", "STRAND", "TURN"])}      {s}   {e}   some text')
            out.append('XX')
        out.append(line)
    return out


def case(rnd, idx):
    kind, seqs = T.make_set(rnd, n=rnd.randint(3, 8), minlen=10, maxlen=80, divergence=rnd.choice([0.05, 0.2, 0.4]), gaps=rnd.random() < 0.5)
    rows = F.gappy(rnd, seqs)
    L = len(rows[0])
    names = T.make_names(rnd, len(rows))
    cut = rnd.randint(1, len(rows) - 1)
    fmt = rnd.choices(['rsf', 'embl', 'msf', 'pir', 'pearson'], [9, 9, 4, 4, 4])[0]
    files = {}
    for tag, nn, rr in (('a', names[:cut], rows[:cut]), ('b', names[cut:], rows[cut:])):
        if fmt == 'rsf':
            lines = write_rsf(rnd, kind, nn, rr, L)
        elif fmt == 'embl':
            lines = write_embl(rnd, kind, nn, rr, L)
        else:
            lines = F.WRITERS[fmt](rnd, kind, nn, rr)
            # the program reads a ';' comment line of a Pearson file as sequence letters (COMMENTLINE): letters outside the matrix are undefined behaviour in a profile alignment, so none are written here
            lines = [x for x in lines if not x.startswith(';')]
            # a type statement of the file that disagrees with the residues (protein letters scored with the DNA matrix, or the reverse) is not written: see the Leftovers of WP105
            lines = [('!!NA_MULTIPLE_ALIGNMENT 1.0' if kind == 'dna' else '!!AA_MULTIPLE_ALIGNMENT 1.0') if x.startswith(('!!NA_', '!!AA_')) else x for x in lines]
        files[tag + '.in'] = F.join(rnd, lines)
    command = rnd.choice(['-PROFILE', '-SEQUENCES'])
    args = ['-PROFILE1=a.in', '-PROFILE2=b.in', command, '-TYPE=' + ('DNA' if kind == 'dna' else 'PROTEIN')]
    out_fmt = rnd.choice(['CLUSTAL', 'CLUSTAL', 'GDE', 'FASTA', 'PIR', 'NEXUS'])
    args.append('-OUTPUT=' + out_fmt)
    if rnd.random() < 0.6:
        args.append('-OUTFILE=o.out')
    if rnd.random() < 0.15: args.append('-NOSECSTR1')
    if rnd.random() < 0.15: args.append('-NOSECSTR2')
    if rnd.random() < 0.6: args.append('-SECSTROUT=' + rnd.choice(['STRUCTURE', 'MASK', 'BOTH', 'NONE']))
    for flag, lo, hi in (('HELIXGAP', 1, 9), ('STRANDGAP', 1, 9), ('LOOPGAP', 1, 9), ('TERMINALGAP', 1, 9), ('HELIXENDIN', 0, 3), ('HELIXENDOUT', 0, 3), ('STRANDENDIN', 0, 3), ('STRANDENDOUT', 0, 3)):
        if rnd.random() < 0.2: args.append(f'-{flag}={rnd.randint(lo, hi)}')
    return {'id': f'profile-{idx:04d}', 'group': 'profile', 'mode': 'files', 'args': args, 'files': files, 'fmt': fmt}


def align_case(rnd, idx):
    """-ALIGN of a gap-free file in PIR / Pearson / RSF / EMBL format: the title lines of the PIR entries travel into the PIR output"""
    kind, seqs = T.make_set(rnd, n=rnd.randint(2, 8), minlen=10, maxlen=70, divergence=rnd.choice([0.05, 0.2, 0.4]))
    names = T.make_names(rnd, len(seqs))
    fmt = rnd.choice(['pir', 'pir', 'pearson', 'rsf', 'embl'])
    lines = F.WRITERS[fmt](rnd, kind, names, seqs)
    lines = [x for x in lines if not x.startswith(';')]
    args = ['-INFILE=a.in', '-ALIGN', '-TYPE=' + ('DNA' if kind == 'dna' else 'PROTEIN'), '-OUTPUT=' + rnd.choice(['PIR', 'PIR', 'CLUSTAL', 'FASTA', 'GDE', 'GCG', 'PHYLIP', 'NEXUS'])]
    if rnd.random() < 0.5:
        args.append('-OUTORDER=' + rnd.choice(['INPUT', 'ALIGNED']))
    return {'id': f'align-{idx:04d}', 'group': 'align', 'mode': 'files', 'args': args, 'files': {'a.in': F.join(rnd, lines)}}


def main():
    out = sys.argv[1]
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 300
    seed = sys.argv[3] if len(sys.argv) > 3 else '15'
    rnd = random.Random(f'{seed}/profile')
    cases = [case(rnd, i + 1) for i in range(int(per * 1.15) + 6)]
    cases += [align_case(rnd, i + 1) for i in range(int(per * 0.4))]
    rows, bad = [], []
    with ThreadPoolExecutor(max_workers=os.cpu_count() or 4) as ex:
        for c, problem in ex.map(T.run_case, cases):
            if problem:
                bad.append((c['id'], problem))
            else:
                rows.append(c)
    with open(out, 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
        prof = [r for r in rows if r['group'] == 'profile'][:per]
        align = [r for r in rows if r['group'] == 'align']
        for row in prof + align:
            row.pop('fmt', None)
            gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
    from collections import Counter
    print(len(prof), 'profile +', len(align), 'align oracle rows; rc', Counter(r['rc'] for r in prof + align), '; non-deterministic or hanging:', len(bad), file=sys.stderr)


if __name__ == '__main__':
    main()

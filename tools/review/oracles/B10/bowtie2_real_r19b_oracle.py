#!/usr/bin/env python3
"""Real-binary oracle, round 19b, for the Bowtie 2 reporting / seed options of SequenceAssembler (F1356-F1359, F1600-F1619).

Runs the distro `bowtie2` 2.5.2 (apt: bowtie2 2.5.2-1, single thread `-p 1`, `--reorder`, `--show-rand-seed`) on FASTQ reads against references that
contain diverged repeat families (so that reads have several alignments), and freezes every SAM record of every read:

  {"kind": "ref", "set": S, "ref": ..., "binary": "..."}
  {"kind": "mk",  "set": S, "feature": F, "args": [...], "name", "read", "qual", "recs": [rec, ...]}      recs = [] for an unaligned read

  rec = {flag, pos, mapq, cigar, as, xs, xn, xm, xo, xg, nm, md, zs, yt}      (xs / zs null when the record has no XS:i / ZS:i)

Features (every feature has >= 100 rows in the frozen corpus):
  k      `-k <int>` / `-a`, end-to-end and `--local`, alone and with -N 1, presets, --nofw/--norc, --score-min
  n1     `-N 1` with -L / -i / -D / -R / presets / --ignore-quals / --local
  dpad   `--dpad` 0 .. 30 on reads with gaps of 1-8 bases (end-to-end and local)
  gbar   `--gbar` 1 .. 20
  upfront `--no-exact-upfront`, `--no-1mm-upfront` (F1358)
  base   the option axes already covered in round 2 re-run with the full record (XM/XO/XG/NM/MD/ZS): -L, -i, --ignore-quals, --nofw, --norc

usage:  python3 -I bowtie2_real_r19b_oracle.py OUT.jsonl
Only the `bowtie2` / `bowtie2-build` binaries are used; no Bowtie 2 code is compiled or fetched.  Frozen file:
tests/Seqeron/Seqeron.Genomics.Tests/TestData/Assembly/bowtie2_real_r19b_oracle.jsonl.gz (`gzip_corpora.py`).
"""
import importlib.util, json, os, random, re, subprocess, sys, tempfile

_here = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('r2', os.path.join(_here, 'bowtie2_real_round2_oracle.py'))
r2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(r2)
rnd_seq, mutate, quals, rc, write_fq = r2.rnd_seq, r2.mutate, r2.quals, r2.rc, r2.write_fq


def make_repeat_ref(rng, n, families=3):
    """Random sequence with `families` repeat units (100-260 bp), 3-6 copies each, copies diverged by 0-8 % substitutions plus occasional indels."""
    base = rnd_seq(rng, n)
    units = []
    ref = base
    for f in range(families):
        ulen = rng.choice([100, 140, 180, 260])
        u = rnd_seq(rng, ulen)
        units.append(u)
        for c in range(rng.randint(3, 6)):
            copy = mutate(rng, u, int(ulen * rng.choice([0, 0.01, 0.02, 0.04, 0.08])), rng.choice([0, 0, 1]))
            at = rng.randint(100, len(ref) - 100)
            ref = ref[:at] + copy + ref[at:]
    # a short tandem array (so that a read has overlapping alignments)
    t = rnd_seq(rng, 37)
    at = rng.randint(100, len(ref) - 400)
    ref = ref[:at] + t * 6 + ref[at:]
    return ref, units


def gen_reads(rng, ref, units, n, gappy=False, kinds=None):
    out = []
    for i in range(n):
        kind = rng.choice(kinds) if kinds else rng.choice(['unit', 'unit', 'unit', 'slice', 'slice', 'mut', 'mut', 'indel', 'indel', 'ns', 'junk']) if not gappy else rng.choice(['indel', 'indel', 'big', 'mut'])
        L = rng.choice([40, 50, 60, 75, 100, 120])
        if kind in ('unit', 'indel') and rng.random() < 0.6:
            u = rng.choice(units)
            seg = u if len(u) >= L else u + ref[0:L]
            st = rng.randint(0, max(0, len(seg) - L))
            s = seg[st:st + L]
        else:
            st = rng.randint(0, len(ref) - L)
            s = ref[st:st + L]
        if kind == 'mut': s = mutate(rng, s, rng.choice([1, 2, 3, 4, 5, 7]))
        elif kind == 'unit': s = mutate(rng, s, rng.choice([0, 0, 1, 2]))
        elif kind == 'indel':
            s = mutate(rng, s, rng.choice([0, 1, 2]), rng.choice([1, 1, 2, 3]))
        elif kind == 'big':
            # one indel of 4-8 bases (so that --dpad matters), optional extra mismatch
            p = rng.randrange(15, len(s) - 15)
            g = rng.randint(2, 8)
            s = s[:p] + rnd_seq(rng, g) + s[p:] if rng.random() < .5 else s[:p] + s[p + g:]
            s = mutate(rng, s, rng.choice([0, 0, 1]))
        elif kind == 'ns': s = mutate(rng, s, rng.choice([0, 1, 2]), 0, rng.choice([1, 2, 3]))
        elif kind == 'junk': s = rnd_seq(rng, rng.randint(5, 25)) + s
        if rng.random() < 0.5: s = rc(s)
        out.append((f'Q{i}', s, quals(rng, len(s))))
    return out


def make_tandem_ref(rng, n):
    """Random sequence interspersed with short tandem arrays (period 7-45, 4-9 copies) and diverged duplicates: many overlapping alignments per read."""
    ref = rnd_seq(rng, n)
    units = []
    for _ in range(9):
        per = rng.randint(7, 45)
        u = rnd_seq(rng, per)
        arr = ''.join(mutate(rng, u, rng.choice([0, 0, 1])) for _ in range(rng.randint(4, 9)))
        units.append(arr)
        at = rng.randint(100, len(ref) - 100)
        ref = ref[:at] + arr + ref[at:]
    return ref, units


def parse_rec(line):
    f = line.split('\t')
    flag = int(f[1])
    if flag & 4: return None
    g = lambda tag: (lambda m: int(m.group(1)) if m else None)(re.search(r'\t' + tag + r':i:(-?\d+)', line))
    md = re.search(r'\tMD:Z:(\S+)', line)
    return {'flag': flag, 'pos': int(f[3]), 'mapq': int(f[4]), 'cigar': f[5], 'as': g('AS'), 'xs': g('XS'), 'xn': g('XN'), 'xm': g('XM'), 'xo': g('XO'),
            'xg': g('XG'), 'nm': g('NM'), 'md': md.group(1) if md else None, 'zs': g('ZS'), 'yt': re.search(r'YT:Z:(\w+)', line).group(1)}


def run_set(w, sid, args, reads, p64=False):
    fq = f'{w}/r.fq'
    write_fq(fq, reads, p64)
    cmd = ['bowtie2', '-p', '1', '--reorder', '--show-rand-seed', '--no-hd', '-x', f'{w}/{sid}', *args, '-U', fq]
    lines = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.splitlines()
    by = {}
    for l in lines:
        by.setdefault(l.split('\t')[0], []).append(l)
    return by


K_E2E = [['-k', '1'], ['-k', '2'], ['-k', '3'], ['-k', '5'], ['-k', '10'], ['-a'], ['-k', '3', '--ignore-quals'], ['-k', '4', '-N', '1'], ['-a', '-N', '1'],
         ['-k', '2', '--very-fast'], ['-k', '3', '--very-sensitive'], ['-k', '3', '--score-min', 'L,0,-1.2'], ['-k', '3', '--nofw'], ['-k', '3', '--norc'],
         ['-k', '3', '-L', '16'], ['-k', '6', '-D', '5', '-R', '1'], ['-k', '2', '--mp', '4,2'], ['-k', '3', '--rdg', '3,2', '--rfg', '4,2']]
K_LOC = [['--local', '-k', '1'], ['--local', '-k', '2'], ['--local', '-k', '3'], ['--local', '-k', '5'], ['--local', '-a'], ['--local', '-k', '5', '-N', '1'],
         ['--local', '-k', '2', '--ma', '3'], ['--local', '-k', '3', '--very-sensitive-local'], ['--local', '-k', '3', '--norc']]
N1_E2E = [['-N', '1'], ['-N', '1', '-L', '16'], ['-N', '1', '-L', '28', '-i', 'S,1,0.5'], ['-N', '1', '--very-sensitive'], ['-N', '1', '--very-fast'],
          ['-N', '1', '-D', '3', '-R', '1'], ['-N', '1', '--ignore-quals'], ['-N', '1', '-L', '12', '-i', 'C,4'], ['-N', '1', '--nofw'], ['-N', '1', '--norc'],
          ['-N', '1', '--seed', '9'], ['-N', '1', '-i', 'L,2,0.2'], ['-N', '1', '-L', '32']]
N1_LOC = [['--local', '-N', '1'], ['--local', '-N', '1', '-L', '12'], ['--local', '-N', '1', '--very-sensitive-local'], ['--local', '-N', '1', '--very-fast-local'],
          ['--local', '-N', '1', '-i', 'S,1,2'], ['--local', '-N', '1', '--ma', '3']]
DPAD = [['--dpad', '0'], ['--dpad', '1'], ['--dpad', '2'], ['--dpad', '3'], ['--dpad', '5'], ['--dpad', '8'], ['--dpad', '30'], ['--dpad', '2', '--rdg', '3,2'],
        ['--local', '--dpad', '0'], ['--local', '--dpad', '2'], ['--local', '--dpad', '4'], ['--local', '--dpad', '30']]
GBAR = [['--gbar', '1'], ['--gbar', '2'], ['--gbar', '5'], ['--gbar', '10'], ['--gbar', '20'], ['--local', '--gbar', '1'], ['--local', '--gbar', '3'], ['--local', '--gbar', '12']]
UPFRONT = [['--no-exact-upfront'], ['--no-1mm-upfront'], ['--no-exact-upfront', '--no-1mm-upfront'], ['--local', '--no-exact-upfront'], ['--local', '--no-1mm-upfront'],
           ['--local', '--no-exact-upfront', '--no-1mm-upfront']]
PE_N = [['-N', '1'], ['--local', '-N', '1'], ['--no-exact-upfront'], ['--no-1mm-upfront'], ['--dpad', '2'], ['--gbar', '8'], ['--no-exact-upfront', '--no-1mm-upfront', '--local'], ['-N', '1', '--very-sensitive']]
BASE = [[], ['--local'], ['--ignore-quals'], ['--nofw'], ['--norc'], ['-L', '16'], ['-L', '28', '-i', 'S,1,0.5'], ['-i', 'C,6'], ['--local', '--nofw'], ['--local', '-L', '16']]


def main():
    outp = sys.argv[1]
    ver = subprocess.run(['bowtie2', '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    with open(outp, 'w') as fo, tempfile.TemporaryDirectory() as w:
        plan = [  # set id, ref seed, ref size, read seed, reads, gappy, tandem?, read kinds, [(feature, option sets)]
            ('K1', 19601, 5200, 19611, 110, False, False, None, [('k', K_E2E + K_LOC), ('n1', N1_E2E + N1_LOC), ('upfront', UPFRONT), ('base', BASE)]),
            ('G1', 19602, 4000, 19612, 110, True, False, None, [('dpad', DPAD), ('gbar', GBAR), ('k', [['-k', '3'], ['--local', '-k', '3'], ['-a']])]),
            ('K2', 19603, 9000, 19613, 150, False, False, None, [('k', K_E2E[:11] + K_LOC[:6]), ('n1', N1_E2E[:6] + N1_LOC[:3])]),
            # tandem arrays + N-rich reads: overlapping alignments, N inside / next to seeds (SwDriver::extend passes an N when all rows agree)
            ('T1', 19604, 4000, 19614, 150, False, True, ['unit', 'unit', 'ns', 'ns', 'mut', 'slice', 'indel'], [('k', K_E2E[:9] + K_LOC[:6]), ('n1', N1_E2E[:5] + N1_LOC[:2]), ('upfront', UPFRONT[:3])]),
        ]
        for sid, rseed, rsize, qseed, nreads, gappy, tandem, kinds, feats in plan:
            rng = random.Random(rseed)
            ref, units = make_tandem_ref(rng, rsize) if tandem else make_repeat_ref(rng, rsize)
            reads = gen_reads(random.Random(qseed), ref, units, nreads, gappy, kinds)
            open(f'{w}/{sid}.fa', 'w').write('>ref\n' + ref + '\n')
            subprocess.run(['bowtie2-build', '-q', f'{w}/{sid}.fa', f'{w}/{sid}'], check=True, stdout=subprocess.DEVNULL)
            fo.write(json.dumps({'kind': 'ref', 'set': sid, 'ref': ref, 'binary': ver}) + '\n')
            for feat, option_sets in feats:
                for args in option_sets:
                    by = run_set(w, sid, args, reads)
                    for n, s, q in reads:
                        recs = [parse_rec(l) for l in by[n]]
                        recs = [r for r in recs if r is not None]
                        fo.write(json.dumps({'kind': 'mk', 'set': sid, 'feature': feat, 'args': args, 'name': n, 'read': s, 'qual': q, 'recs': recs}) + '\n')
        # ---- paired-end: -N 1 / up-front flags / --dpad / --gbar through the shared seed search (pairs keep -k / -a unsupported)
        rng = random.Random(19605)
        ref = r2.make_ref(rng, 9000, rep_len=120, copies=3)
        pairs = r2.pe_pairs(rng, ref, 96)
        open(f'{w}/P.fa', 'w').write('>ref\n' + ref + '\n')
        subprocess.run(['bowtie2-build', '-q', f'{w}/P.fa', f'{w}/P'], check=True, stdout=subprocess.DEVNULL)
        fo.write(json.dumps({'kind': 'ref', 'set': 'P', 'ref': ref, 'binary': ver}) + '\n')
        write_fq(f'{w}/1.fq', [(n, a, b) for n, a, b, _, _, _ in pairs])
        write_fq(f'{w}/2.fq', [(n, c, d) for n, _, _, c, d, _ in pairs])
        for args in PE_N:
            lines = r2.run(f'{w}/P.fa', args, f'{w}/1.fq', f'{w}/2.fq')
            by = {}
            for l in lines:
                f = l.split('\t'); by.setdefault(f[0], {})[1 if int(f[1]) & 0x40 else 2] = l
            for n, a, b, c, d, typ in pairs:
                m1, m2 = r2.parse(by[n][1]), r2.parse(by[n][2])
                yt = re.search(r'YT:Z:(\w+)', by[n][1]).group(1)
                fo.write(json.dumps({'kind': 'pe', 'set': 'P', 'feature': 'pe', 'args': args, 'name': n, 'type': typ, 'read1': a, 'qual1': b, 'read2': c, 'qual2': d, 'yt': yt, 'mate1': m1, 'mate2': m2}) + '\n')


if __name__ == '__main__':
    main()

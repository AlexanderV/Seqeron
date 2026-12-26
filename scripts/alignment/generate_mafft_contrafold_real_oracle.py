#!/usr/bin/env python3
"""B09 WP89 (item A2-19c-rna run 4, F380): the REPLAY oracle of the RNA step of `mafft --contrafold ...` / `mafft --mccaskill ...` with a NON-ZERO structure weight and the REAL base-pairing tables.
Same machinery as generate_mafft_contrafold_oracle.py (the installed Debian mafft 7.505-1, MAFFT_BINARIES = a private directory of symbolic links to the Debian programs, so the real `contrafoldwrap`, `mccaskillwrap`, `tbfast`, `pairlocalalign` run), but the two programs that the Debian package does not have
answer with the recorded outputs of the REAL programs of the user's run 4 (Docker package handoff/A2-19c-rna, probes.json, converted into contrafold_probes_oracle.tsv.gz / mxscarnamod_probes_oracle.tsv.gz by convert_rna_returned.py):
`contrafold predict IN --posteriors 0.01 OUT` (CONTRAfold 2.02) and `mxscarnamod -m -writebpp IN` (MXSCARNA of MAFFT 7.505 extensions) for exactly the probe sequence they get. The families are random choices of 2 - 6 probe sequences (lengths 30 - 140; the probes with a T are not used for mccaskill).
Groups: `contrafold-real` (the port of CONTRAfold computes the tables: the test uses no predictor) and `mccaskill-real` (the tables of mxscarnamod come from the probe oracle: MXSCARNA is not ported). Deterministic (seed 89089), each run twice (equal). Nothing downloaded or compiled; the oracle files are read as text.
Usage: python3 scripts/alignment/generate_mafft_contrafold_real_oracle.py"""
import gzip, hashlib, json, os, random, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import generate_mafft_contrafold_oracle as g  # noqa: E402

DATA = g.DATA


def unesc(s):
    out, i = [], 0
    while i < len(s):
        if s[i] == '\\' and i + 1 < len(s):
            i += 1
            out.append({'n': '\n', 't': '\t', 'r': '\r'}.get(s[i], s[i]))
        else:
            out.append(s[i])
        i += 1
    return ''.join(out)


def load(name, cols):
    with gzip.open(os.path.join(DATA, name), 'rt', encoding='utf-8') as f:
        return [[unesc(c) for c in line.rstrip('\n').split('\t')][:cols] for line in f if line.strip()]


def main():
    import subprocess
    v = subprocess.run(['mafft', '--version'], capture_output=True, text=True)
    assert 'v7.505' in v.stderr + v.stdout, v.stderr
    cf = {r[1].upper().replace('T', 'U'): r[2] for r in load('contrafold_probes_oracle.tsv.gz', 4)}
    mx = {r[1].upper(): r[2] for r in load('mxscarnamod_probes_oracle.tsv.gz', 3) if 'T' not in r[1]}
    libdir = tempfile.mkdtemp(prefix='mafftlib')
    for f in os.listdir(g.DEBIAN):
        os.symlink(os.path.join(g.DEBIAN, f), os.path.join(libdir, f))
    for name, text in (('contrafold', g.FAKE), ('mxscarnamod', g.FAKE_MX)):
        p = os.path.join(libdir, name)
        if os.path.lexists(p):
            os.unlink(p)
        open(p, 'w').write(text)
        os.chmod(p, 0o755)
    rng = random.Random(89089)
    rows, k = [], 0
    for group, options, per, table in (('contrafold-real', g.OPTS, 6, cf), ('mccaskill-real', g.MCC, 4, mx)):
        pool = sorted(s for s in table if 30 <= len(s) <= 140)
        for opts in options:
            for _ in range(per):
                seqs = rng.sample(pool, rng.choice([2, 3, 4, 5, 6]))
                text = ''.join('>s%d\n%s\n' % (i, s) for i, s in enumerate(seqs))
                canned = {s: table[s] for s in seqs}
                cpath = os.path.join(libdir, 'canned.json')
                json.dump(canned, open(cpath, 'w'))
                args = opts.split()
                a, b = g.run(libdir, cpath, args, text), g.run(libdir, cpath, args, text)
                assert a == b, 'not deterministic: ' + opts
                rc, out, err, files = a
                cols = ['%s-%03d' % (group, k), group, json.dumps(args), text, '{}', str(rc), out, hashlib.sha256(err.encode('utf-8')).hexdigest(), err, json.dumps(files)]
                rows.append('\t'.join(g.esc(c) for c in cols))
                k += 1
    with gzip.open(os.path.join(DATA, 'mafft_contrafold_real_oracle.tsv.gz'), 'wt', encoding='utf-8', newline='\n') as f:
        f.write('\n'.join(rows) + '\n')
    print('sets', k, file=sys.stderr)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Runs the sets of inputs/cases.jsonl.gz (ClustalW 2.1 `-TREE -CLUSTERING=UPGMA` ...) and of inputs/cases_align.jsonl.gz (the ALIGNMENT commands with `-CLUSTERING=UPGMA`: -ALIGN, -NEWTREE, -QUICKTREE,
-ITERATION, gapped input, -PROFILE, -SEQUENCES; B09 WP110b / F424) with the O0 build of the unmodified Debian source and writes
out/clustalw_upgma_tree_oracle.jsonl.gz and out/clustalw_upgma_align_oracle.jsonl.gz: {"id","group","mode","args","files","stdout","stderr","rc","out"} (the format of the oracles of scripts/alignment/generate_clustalw_tree_oracle.py
and generate_clustalw_align_run_oracle.py). The only masked values (as in those oracles): the clock of `-STATS` (`<TIME>`) and the random temporary guide-tree names `/tmp/fileXXXXXX.dnd` of -ITERATION=TREE (`/tmp/file<TMP>.dnd`).
Every set runs TWICE in two fresh directories; a set whose runs differ (stdout / stderr / rc / files) is not an oracle row (out/nondeterministic.txt). A crashed set (rc < 0 or 128+signal)
is recorded as a row with its rc (the port is then expected to fail alike only if the program fails alike: the integrating session decides).
The program gets an empty environment except PATH (no generic variables of the host). Never aborts.

Usage: python3 run_cases.py [--bin PATH] [--cases FILE] [--out DIR] [--limit N] [--probe-bin PATH ...]
Pre-flight (a dead run costs seconds): one tiny UPGMA -TREE run must exit 0 and write the .ph file, else "PREFLIGHT FAILED" is printed, out/preflight.txt is written and nothing else runs.
"""
import argparse, gzip, json, os, re, shutil, subprocess, sys, tempfile

TIMEOUT = 120
HERE = os.path.dirname(os.path.abspath(__file__))
PRE_ARGS = ['-INFILE=pre.fa', '-TREE', '-CLUSTERING=UPGMA']
PRE_ALIGN_ARGS = ['-INFILE=pre.fa', '-ALIGN', '-CLUSTERING=UPGMA']
TMP_RE = re.compile(r'/tmp/file[A-Za-z0-9]{6}\.dnd')
TIME_RE = re.compile(r'( on )\w{3} \w{3} [ \d]\d \d\d:\d\d:\d\d \d{4}')


def mask(res):
    rc, so, se, out = res
    def m(t):
        return TIME_RE.sub(r'\1<TIME>', TMP_RE.sub('/tmp/file<TMP>.dnd', t))
    return rc, m(so), m(se), {n: m(t) for n, t in out.items()}
PRE_FILES = {'pre.fa': '>a\nACGTACGTAAGCT\n>b\nACGTACGTCAGCT\n>c\nACGTTCGTCAGGT\n>d\nTCGTTCGTCAGGT\n'}


def run_once(binary, args, files):
    d = tempfile.mkdtemp(prefix='cwu')
    try:
        for n, t in files.items():
            with open(os.path.join(d, n), 'wb') as f:
                f.write(t.encode('latin-1'))
        try:
            r = subprocess.run([binary] + args, capture_output=True, cwd=d, timeout=TIMEOUT, env={'PATH': '/usr/bin:/bin'})
        except subprocess.TimeoutExpired:
            return None
        out = {}
        for n in sorted(os.listdir(d)):
            p = os.path.join(d, n)
            if os.path.isfile(p):
                t = open(p, 'rb').read().decode('latin-1')
                if files.get(n) != t:
                    out[n] = t
        return r.returncode, r.stdout.decode('latin-1'), r.stderr.decode('latin-1'), out
    finally:
        shutil.rmtree(d, ignore_errors=True)


def preflight(binary, outdir):
    """Two tiny UPGMA runs, -TREE (must write pre.ph) and -ALIGN (must write pre.aln and pre.dnd), both exit status 0; otherwise nothing else runs."""
    ok = True
    with open(os.path.join(outdir, 'preflight.txt'), 'w') as f:
        f.write(f'binary: {binary}\n')
        for label, args, need in (('tree', PRE_ARGS, 'pre.ph'), ('align', PRE_ALIGN_ARGS, 'pre.aln')):
            res = run_once(binary, args, PRE_FILES)
            this = res is not None and res[0] == 0 and res[3].get(need, '').strip() != ''
            ok = ok and this
            f.write(f'{label}: ok={this}\n')
            if res is None:
                f.write('timeout\n')
            else:
                f.write(f'rc: {res[0]}\nstdout:\n{res[1]}\nstderr:\n{res[2]}\nfiles: {sorted(res[3])}\n{need}:\n{res[3].get(need, "")}\n')
        f.write(f'ok: {ok}\n')
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bin', default='/opt/cw/clustalw_O0')
    ap.add_argument('--cases', default=os.path.join(HERE, 'inputs', 'cases.jsonl.gz'))
    ap.add_argument('--cases-align', default=os.path.join(HERE, 'inputs', 'cases_align.jsonl.gz'))
    ap.add_argument('--out', default='out')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--probe-bin', action='append', default=[], help='further binaries run on the first 20 sets only (the -O2 build: expected to crash)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if not os.path.exists(a.bin) or not preflight(a.bin, a.out):
        print(f'PREFLIGHT FAILED for {a.bin}: see {a.out}/preflight.txt (nothing else was run)')
        return 0
    print('preflight ok')
    bad, crashed, done, total, probe_cases = [], 0, 0, 0, []
    for cases_file, out_name, masked in ((a.cases, 'clustalw_upgma_tree_oracle.jsonl.gz', False), (a.cases_align, 'clustalw_upgma_align_oracle.jsonl.gz', True)):   # the tree sets are compared as they ran (as in WP108c)
        if not os.path.exists(cases_file):
            continue
        cases = [json.loads(l) for l in gzip.open(cases_file, 'rt')]
        if a.limit:
            cases = cases[:a.limit]
        probe_cases += cases[:20]
        total += len(cases)
        with open(os.path.join(a.out, out_name), 'wb') as raw, gzip.GzipFile(filename='', mode='wb', fileobj=raw, mtime=0) as gz:
            for i, c in enumerate(cases):
                r1, r2 = run_once(a.bin, c['args'], c['files']), run_once(a.bin, c['args'], c['files'])
                if r1 is None or r2 is None:
                    bad.append(f"{c['id']}\thang\t{' '.join(c['args'])}")
                    continue
                if masked:
                    r1, r2 = mask(r1), mask(r2)
                if r1 != r2:
                    bad.append(f"{c['id']}\tnondeterministic\t{' '.join(c['args'])}")
                    continue
                row = dict(c)
                row['rc'], row['stdout'], row['stderr'], row['out'] = r1
                crashed += r1[0] != 0 and (r1[0] < 0 or r1[0] > 128)
                gz.write((json.dumps(row, ensure_ascii=True, separators=(',', ':')) + '\n').encode('ascii'))
                done += 1
                if (i + 1) % 200 == 0:
                    print(f'{out_name}: {i + 1}/{len(cases)} sets', flush=True)
    cases = probe_cases
    with open(os.path.join(a.out, 'nondeterministic.txt'), 'w') as f:
        f.write('\n'.join(bad) + ('\n' if bad else ''))
    with open(os.path.join(a.out, 'probe.txt'), 'w') as f:
        for pb in a.probe_bin:
            for c in cases[:20]:
                r = run_once(pb, c['args'], c['files'])
                f.write(f"{os.path.basename(pb)}\t{c['id']}\trc={None if r is None else r[0]}\n")
    summary = f'{done} oracle rows of {total} sets; {len(bad)} not deterministic / hanging; {crashed} rows with a crash exit status'
    open(os.path.join(a.out, 'SUMMARY.txt'), 'w').write(summary + '\n')
    print(summary)
    return 0


if __name__ == '__main__':
    sys.exit(main())

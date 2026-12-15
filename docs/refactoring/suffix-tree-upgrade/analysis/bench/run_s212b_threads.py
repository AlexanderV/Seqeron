#!/usr/bin/env python3
"""The gate of work package S2.12b, item 2 (and the measurement of item 3): one build per thread count through the Bench (`sesa build`, the public builder, PSI on), the container hashed, the RssAnon peak and the number of workers that the build used (`threads_used`) recorded.

  run_s212b_threads.py <bench build directory> <input text> <work directory> <out.tsv> <threads,...> [--scratch DIR] [--expect-prefix HEX]

`--scratch DIR` puts all the scratch of the build in DIR (`sesa build --scratch`: say a directory on /dev/shm) and the container in the work directory; `--expect-prefix` is the start of the SHA-256 that every container must have (`d6717e64` for dna_100m). Each line of the out file is one build:
threads, sha256, total_s, rssanon_peak_mb, threads_used, path, whether the hash starts with the expected prefix; the last line of the output is the verdict (every build succeeded, every container equal, the RssAnon at most 320 MB)."""
import hashlib, os, shutil, subprocess, sys

bench, inp, work, out = sys.argv[1:5]
threads = sys.argv[5].split(',')
scratch = sys.argv[sys.argv.index('--scratch') + 1] if '--scratch' in sys.argv else None
expect = sys.argv[sys.argv.index('--expect-prefix') + 1] if '--expect-prefix' in sys.argv else None
env = dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT='1', DOTNET_NOLOGO='1')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while True:
            b = f.read(1 << 24)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def rows(txt):
    d = {}
    for line in txt.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R':
            d[f[2]] = f[3]
    return d


bad = []
hashes = set()
new = not os.path.exists(out) or os.path.getsize(out) == 0
with open(out, 'a') as fh:
    if new:
        fh.write('threads\tsha256\ttotal_s\trssanon_peak_mb\tthreads_used\tpath\tok\n')
    for t in threads:
        shutil.rmtree(work, ignore_errors=True)
        os.makedirs(work)
        args = ['dotnet', os.path.join(bench, 'SuffixTree.Esa.Bench.dll'), 'sesa', 'build', '--input', inp, '--work', work, '--threads', t, '--keep', 'true', '--label', 'thr' + t]
        if scratch:
            shutil.rmtree(scratch, ignore_errors=True)
            os.makedirs(scratch)
            args += ['--scratch', scratch]
        p = subprocess.run(args, env=env, capture_output=True, text=True)
        d = rows(p.stdout)
        target = os.path.join(work, 'out.sesa')
        h = sha(target) if os.path.exists(target) else 'NO CONTAINER: ' + (p.stdout + p.stderr)[-300:].replace('\n', ' ')
        left = sorted(os.listdir(scratch)) if scratch and os.path.isdir(scratch) else []
        ok = (expect is None or h.startswith(expect)) and 'NO CONTAINER' not in h and float(d.get('rssanon_peak_mb', '1e9')) <= 320 and not left
        hashes.add(h)
        if not ok:
            bad.append(t)
        line = '\t'.join([t, h, d.get('total_s', ''), d.get('rssanon_peak_mb', ''), d.get('threads_used', ''), d.get('path', ''), str(ok) + ('' if not left else ' left in the scratch directory: ' + ','.join(left))])
        fh.write(line + '\n')
        fh.flush()
        print(line, flush=True)
        shutil.rmtree(work, ignore_errors=True)
    verdict = 'RESULT: ' + ('PASS' if not bad and len(hashes) == 1 else 'FAIL ' + ','.join(bad) + ('' if len(hashes) == 1 else ' (the containers differ)')) + f' ({len(threads)} builds, {len(hashes)} distinct container hashes)'
    fh.write('# ' + verdict + '\n')
    print(verdict)

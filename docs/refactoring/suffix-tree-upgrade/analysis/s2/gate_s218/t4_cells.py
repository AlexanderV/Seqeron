#!/usr/bin/env python3
"""Row T4 of S2.18: the 64-bit traversal on the real containers (dna and genome-like, Full) of 10^8, 5x10^8 and 10^9 symbols, against the walk by GetChildren, the header and, where it fits, the 32-bit Traverse; and the memory of the traversal.
For each cell it makes the text and the container with the package's own `s2.sh gen` and `s2.sh build` (the programs of the arm A, the head), compares the container's SHA-256 with reference_hashes_s2.tsv where the table has the cell, then runs TraverseProbe
(the arm B: open, t64, walk, and t32 where n + 1 fits an int) one process per figure under the independent sampler (RssAnon every 100 ms) and its own (10 ms). One TSV row per figure.
usage: python3 -I t4_cells.py --data DIR --bench BENCH.dll --emproto EMPROTO.dll --probe PROBE.dll --out results.tsv --cells dna:100m,genome:100m,... [--keep] [--modes open,t64,walk,t32]
Stdlib only; sends nothing anywhere; the data directory is the caller's (texts and containers are never committed; the cell is deleted unless --keep, from 5x10^8 symbols up)."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(HERE, '..', '..', 's1b-handoff')
sys.path.insert(0, HERE)
import sampled  # noqa: E402

SIZES = {'10m': 10_000_000, '100m': 100_000_000, '500m': 500_000_000, '1000m': 1_000_000_000}


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for block in iter(lambda: fh.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def reference(kind, n):
    with open(os.path.join(PKG, 'reference_hashes_s2.tsv')) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) >= 5 and f[0] == kind and f[1] == str(n) and f[2] == 'full' and f[3] == 'container':
                return f[4]
    return None


def rows(path):
    out = {}
    if os.path.exists(path):
        for line in open(path, errors='replace'):
            f = line.rstrip('\n').split('\t')
            if len(f) >= 4 and f[0] == 'R':
                out[f[2]] = f[3]
    return out


def main(argv):
    opt = {}
    keep = False
    i = 0
    while i < len(argv):
        if argv[i] == '--keep':
            keep = True
            i += 1
        else:
            opt[argv[i]] = argv[i + 1]
            i += 2
    for need in ('--data', '--bench', '--emproto', '--probe', '--out', '--cells'):
        if need not in opt:
            print(__doc__)
            return 2
    data, probe = os.path.abspath(opt['--data']), opt['--probe']
    modes = opt.get('--modes', 'open,t64,walk,t32').split(',')
    env = dict(os.environ, S1B_BENCH=opt['--bench'], S1B_EMPROTO=opt['--emproto'], S1B_HEARTBEAT='0')
    out_path = opt['--out']
    cols = ['kind', 'n', 'mode', 'container_sha256_equals_reference', 'seconds', 'open_s', 'nodes', 'leaves', 'internal', 'depth', 'edge_sum', 'height', 'events_sha256', 'header_nodes', 'rssanon_open_mb', 'rssanon_own_peak_mb',
            'rssanon_indep_peak_mb', 'exit_code', 'result']
    new = not os.path.exists(out_path)
    with open(out_path, 'a') as res:
        if new:
            res.write('\t'.join(cols) + '\n')
        for cell in opt['--cells'].split(','):
            kind, size = cell.split(':')
            n = SIZES[size]
            for step in ('gen', 'build'):
                cmd = [os.path.join(PKG, 's2.sh'), step, '--n', size, '--kind', kind, '--profile', 'full', '--data', data]
                t0 = time.time()
                rc = subprocess.run(cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode
                print(f'{cell} {step} rc={rc} {time.time() - t0:.0f} s', flush=True)
                if rc != 0:
                    return 3
            container = os.path.join(data, 'work', f'{kind}-n{n}', 'out.sesa')
            text = os.path.join(data, 'text', f'{kind}_n{n}.txt')
            ref = reference(kind, n)
            sha = sha256_file(container)
            equal = 'no-reference' if ref is None else ('yes' if sha == ref else 'NO')
            print(f'{cell} container {sha} reference {equal}', flush=True)
            for mode in modes:
                if mode == 't32' and n + 1 > 2_147_483_647:
                    continue
                prefix = os.path.join(data, f't4_{kind}_{size}_{mode}')
                rc = sampled.run(prefix, ['dotnet', probe, container, mode, '--label', f'{kind}_{size}_{mode}'])
                r = rows(prefix + '.out')
                try:
                    indep = json.load(open(prefix + '.sampler.json')).get('rssanon_peak_mb')
                except (OSError, ValueError):
                    indep = None
                row = [kind, n, mode, equal, r.get('traverse_s', ''), r.get('open_s', ''), r.get('nodes', ''), r.get('leaves', ''), r.get('internal', ''), r.get('depth', ''), r.get('edge_sum', ''), r.get('height', ''),
                       r.get('events_sha256', ''), r.get('header_nodes', ''), r.get('rssanon_open_mb', ''), r.get('rssanon_peak_mb', ''), indep if indep is not None else '', rc, r.get('result', '')]
                res.write('\t'.join(str(x) for x in row) + '\n')
                res.flush()
                print(f'{cell} {mode} rc={rc} nodes={r.get("nodes")} depth={r.get("depth")} s={r.get("traverse_s")} own={r.get("rssanon_peak_mb")} indep={indep}', flush=True)
            if not keep and n >= 500_000_000:
                shutil.rmtree(os.path.dirname(container), ignore_errors=True)
                try:
                    os.remove(text)
                except OSError:
                    pass
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

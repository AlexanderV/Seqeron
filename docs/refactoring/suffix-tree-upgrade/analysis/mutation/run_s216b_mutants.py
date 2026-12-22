#!/usr/bin/env python3
"""S2.16b, row B12: single-site mutants of the production lines that the package changed (GarbageBound.Abandon, ForceLocked, the limit, the shared bound, the call of ExternalDcs.BaseCase), each run against the tests of the package.
The method of S2.14b (analysis/mutation/run_s214b_mutants.sh) in one script: a worktree of the commit under test (made by the caller: `git worktree add --detach DIR COMMIT`), built once; for every mutant the text of one source file is replaced
(the old text must occur exactly once), the test project is built (a build error is NOT a kill: the mutant is reported APPLY-FAIL / BUILD-FAIL and fixed), the tests run (`dotnet test --no-build --filter`), the file is restored.
A mutant is KILLED when a test fails (or the run hangs past the timeout); it SURVIVES when every test passes. The equivalent mutants are argued in EQUIVALENT below (the reason is printed); a survivor that is not argued is NOT MET.
usage: python3 -I run_s216b_mutants.py --worktree DIR --out table.tsv [--only G02,E01] [--repeat 1] [--timeout 600]
the table: id, what, file, result (killed / SURVIVED / equivalent-survived / BUILD-FAIL / APPLY-FAIL), the first failing test, seconds."""
import os
import re
import subprocess
import sys
import time

ESA = 'src/SuffixTree/Algorithms/SuffixTree.Esa/External/'
GB = ESA + 'GarbageBound.cs'
DCS = ESA + 'Dcs/ExternalDcs.cs'
PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
FILTER = 'FullyQualifiedName~GarbageBoundTests|FullyQualifiedName~DistScratchTests|FullyQualifiedName~ExternalDcsTests'

MUTANTS = [
    ('G01', 'Abandon: zero bytes are ignored (< 0 instead of <= 0)', GB, '        if (bytes <= 0) return;', '        if (bytes < 0) return;'),
    ('G02', 'Abandon: the bytes of several calls are added up', GB, '            _abandoned += bytes;', '            _abandoned = bytes;'),
    ('G03', 'Abandon: the collection is at exactly the limit', GB, '            if (_abandoned < CollectAfterAbandonedBytes) return;', '            if (_abandoned <= CollectAfterAbandonedBytes) return;'),
    ('G04', 'ForceLocked: the abandoned count goes back to zero with the collection', GB, '        _abandoned = 0;\n', '        _abandoned += 0;\n'),
    ('G05', 'ForceLocked: the collection is counted', GB, '        _collect();\n        Forced++;\n', '        _collect();\n'),
    ('G06', 'ForceLocked: the poll counts from the collection that abandon made', GB, '        _abandoned = 0;\n        _baseline = _allocated();\n', '        _abandoned = 0;\n'),
    ('G07', 'ForceLocked: the runtime counter is read again after the collection', GB, '        _baseline = _allocated();\n        _seen = _collections();\n    }', '        _baseline = _allocated();\n    }'),
    ('G08', 'the limit is 8 MB (4 MB)', GB, 'CollectAfterAbandonedBytes = 8L << 20;', 'CollectAfterAbandonedBytes = 4L << 20;'),
    ('G09', 'the limit is 8 MB (16 MB)', GB, 'CollectAfterAbandonedBytes = 8L << 20;', 'CollectAfterAbandonedBytes = 16L << 20;'),
    ('G10', 'Abandon: under the lock', GB, '        if (bytes <= 0) return;\n        lock (_gate)\n        {\n            _abandoned += bytes;', '        if (bytes <= 0) return;\n        if (true)\n        {\n            _abandoned += bytes;'),
    ('G11', 'the shared bound collects the whole heap and decommits', GB, 'GC.CollectionCount(0), CollectAndDecommit);', 'GC.CollectionCount(0), () => { });'),
    ('G12', 'the poll still collects at its limit (ForceLocked is its tail)', GB, '            if (allocated - _baseline < CollectEveryBytes) return;\n            ForceLocked();', '            if (allocated - _baseline < CollectEveryBytes) return;'),
    ('E01', 'PH1 base case: the kernel arrays are abandoned', DCS, '        GarbageBound.Shared.Abandon(GC.GetAllocatedBytesForCurrentThread() - managed);', '        _ = managed;'),
    ('E02', 'PH1 base case: what is abandoned is what the call allocated', DCS, 'Abandon(GC.GetAllocatedBytesForCurrentThread() - managed);', 'Abandon(GC.GetAllocatedBytesForCurrentThread());'),
    ('E03', 'PH1 base case: the sign of the difference', DCS, 'Abandon(GC.GetAllocatedBytesForCurrentThread() - managed);', 'Abandon(GC.GetAllocatedBytesForCurrentThread() + managed);'),
    ('E04', 'PH1 base case: the arrays are abandoned after the kernel returned, not before it', DCS,
     '        long managed = GC.GetAllocatedBytesForCurrentThread();\n        SaisReference.Build(new IntSymbols(red.AsSpan(n)), checked((int)sigma), sa.AsSpan(n + 1));\n        GarbageBound.Shared.Abandon(GC.GetAllocatedBytesForCurrentThread() - managed);',
     '        long managed = GC.GetAllocatedBytesForCurrentThread();\n        GarbageBound.Shared.Abandon(GC.GetAllocatedBytesForCurrentThread() - managed);\n        SaisReference.Build(new IntSymbols(red.AsSpan(n)), checked((int)sigma), sa.AsSpan(n + 1));'),
]

EQUIVALENT = {
    'G01': 'zero bytes add nothing to the count: `_abandoned += 0` leaves it where it was, and the count is below the limit at every entry of the lock (it is reset when it reaches it), so no path reaches the collection that the early return of zero avoided; the line only saves a lock',
}


def sh(cmd, cwd, timeout):
    try:
        p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired as e:
        return -9, (e.stdout or b'').decode() if isinstance(e.stdout, bytes) else (e.stdout or '')


def main(argv):
    opt = dict(zip(argv[::2], argv[1::2]))
    if '--worktree' not in opt or '--out' not in opt:
        print(__doc__)
        return 2
    wt, out = opt['--worktree'], opt['--out']
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    timeout = int(opt.get('--timeout', '600'))
    env_build = ['dotnet', 'build', PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    rc, text = sh(env_build, wt, 1800)
    if rc != 0:
        print('the unmutated worktree does not build:\n' + text[-1500:])
        return 2
    rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER], wt, 1800)
    if rc != 0:
        print('the unmutated worktree does not pass its tests:\n' + text[-1500:])
        return 2
    print('baseline passes', flush=True)
    rows = []
    for mid, what, rel, old, new in MUTANTS:
        if only and mid not in only:
            continue
        path = os.path.join(wt, rel)
        original = open(path).read()
        if original.count(old) != 1 or old == new:
            rows.append((mid, what, rel, 'APPLY-FAIL', f'old text occurs {original.count(old)} time(s)', 0.0))
            print(rows[-1], flush=True)
            continue
        t0 = time.time()
        try:
            open(path, 'w').write(original.replace(old, new))
            rc, text = sh(env_build, wt, 1800)
            if rc != 0:
                rows.append((mid, what, rel, 'BUILD-FAIL', (re.findall(r'error [A-Z]+\d+: [^\[]*', text) or [''])[0][:120], time.time() - t0))
            else:
                rc, text = sh(['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', FILTER], wt, timeout)
                first = (re.findall(r'^\s*Failed (\S+)', text, re.M) or [''])[0]
                if rc == 0:
                    rows.append((mid, what, rel, 'equivalent-survived' if mid in EQUIVALENT else 'SURVIVED', EQUIVALENT.get(mid, ''), time.time() - t0))
                else:
                    rows.append((mid, what, rel, 'killed', first or ('timeout' if rc == -9 else f'exit code {rc}'), time.time() - t0))
        finally:
            open(path, 'w').write(original)
        print(rows[-1], flush=True)
    with open(out, 'w') as fh:
        fh.write('id\twhat\tfile\tresult\tfirst failing test / reason\tseconds\n')
        for r in rows:
            fh.write('\t'.join(str(x) if not isinstance(x, float) else f'{x:.1f}' for x in r) + '\n')
    bad = [r for r in rows if r[3] in ('SURVIVED', 'BUILD-FAIL', 'APPLY-FAIL')]
    print(f'{len(rows)} mutants: {sum(r[3] == "killed" for r in rows)} killed, {sum(r[3] == "equivalent-survived" for r in rows)} equivalent, {len(bad)} to look at')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

#!/usr/bin/env python3
"""S2.17, row F10(2): the mutant G10 of analysis/mutation/run_s216b_mutants.py (GarbageBound.Abandon without its lock) against ONE named test, N times.
The worktree (made by the caller: `git worktree add --detach DIR COMMIT`) is built once with the mutant applied; the test is then run N times (a fresh `dotnet test --no-build` each), and the table says how many runs failed. The file is restored at the end.
usage: python3 -I run_g10.py --worktree DIR --test <fully qualified name filter, e.g. GarbageBoundTests.ASecondAbandon_WaitsForTheCollectionThatTheFirstOneForces_AndItsBytesAreCountedAfterIt> [--runs 10] [--out table.tsv] [--unmutated]
`--unmutated` runs the same N times without the mutant (the test must pass every time). Exit code 0 when every run of the mutant failed (or, with --unmutated, passed)."""
import importlib.util
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.normpath(os.path.join(HERE, '..', '..', 'mutation', 'run_s216b_mutants.py'))


def sh(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr


def main(argv):
    opt = {}
    flags = set()
    i = 0
    while i < len(argv):
        if argv[i] == '--unmutated':
            flags.add('unmutated')
            i += 1
        else:
            opt[argv[i]] = argv[i + 1]
            i += 2
    if '--worktree' not in opt or '--test' not in opt:
        print(__doc__)
        return 2
    wt, test, runs = opt['--worktree'], opt['--test'], int(opt.get('--runs', '10'))
    spec = importlib.util.spec_from_file_location('mut', SRC)
    mut = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mut)
    g10 = next(m for m in mut.MUTANTS if m[0] == 'G10')
    _, what, rel, old, new = g10
    path = os.path.join(wt, rel)
    original = open(path).read()
    if original.count(old) != 1:
        print('G10 does not apply: the old text occurs', original.count(old), 'time(s)')
        return 2
    build = ['dotnet', 'build', mut.PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    results = []
    try:
        if 'unmutated' not in flags:
            open(path, 'w').write(original.replace(old, new))
        rc, text = sh(build, wt)
        if rc != 0:
            print('build failed:\n' + text[-1500:])
            return 2
        for k in range(runs):
            rc, text = sh(['dotnet', 'test', mut.PROJECT, '-c', 'Release', '--no-build', '--nologo', '--filter', f'FullyQualifiedName~{test}'], wt)
            ran = 'Total:     1' in text or 'Total: 1' in text
            results.append((k + 1, rc, ran))
            print(f'run {k + 1}: exit {rc} ({"failed" if rc != 0 else "passed"}), one test run: {ran}', flush=True)
    finally:
        open(path, 'w').write(original)
    failed = sum(1 for _, rc, _ in results if rc != 0)
    mode = 'unmutated' if 'unmutated' in flags else 'G10 (Abandon without its lock)'
    print(f'{mode}: {failed} of {len(results)} runs failed, {len(results) - failed} passed; test {test}')
    if '--out' in opt:
        with open(opt['--out'], 'w') as fh:
            fh.write('mode\ttest\trun\texit_code\tone_test_ran\n')
            for k, rc, ran in results:
                fh.write(f'{mode}\t{test}\t{k}\t{rc}\t{ran}\n')
    ok = (failed == 0) if 'unmutated' in flags else (failed == len(results) and all(r[2] for r in results))
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

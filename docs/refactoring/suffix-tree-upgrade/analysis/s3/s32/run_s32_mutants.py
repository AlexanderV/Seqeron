#!/usr/bin/env python3
"""S3.2, row R7: hand-made single-site mutants of the new code of the strand layer (the alphabet, the search, the page, the matches), each run against the tests of the package.
The method of S2.17 (analysis/mutation/run_s217_mutants.py): a worktree of the commit under test (made by the caller: `git worktree add --detach DIR COMMIT`), built once; for every mutant the text of one
source file is replaced (the old text must occur exactly once), the test project is built (a build error is NOT a kill: the mutant is reported BUILD-FAIL and repaired), the tests run
(`dotnet test --no-build --filter`), the file is restored. A mutant is KILLED when a test fails (or the run hangs past the timeout); it SURVIVES when every test passes. The equivalent mutants are argued in
EQUIVALENT of mutants_s32.py; a survivor that is not argued is NOT MET. A mutant that survives the default stage is run again against the Exhaustive fixture of the package (stage 2) before it is called a survivor.
usage: python3 -I run_s32_mutants.py --worktree DIR --out table.tsv [--only D01,T02] [--timeout 900] [--check]
  --check   only verifies that every old text occurs exactly once in the worktree (no build)
the table: id, what, file, result (killed / SURVIVED / equivalent-survived / BUILD-FAIL / APPLY-FAIL), stage, whether a twin comparison test is among the failing tests, the failing tests, seconds."""
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s32 import EQUIVALENT, MUTANTS  # noqa: E402

PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
STAGE1 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Strands'
STAGE2 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Strands.StrandExhaustiveTests'


def sh(cmd, cwd, timeout):
    try:
        p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
        return p.returncode, p.stdout + p.stderr
    except subprocess.TimeoutExpired as e:
        out = e.stdout.decode() if isinstance(e.stdout, bytes) else (e.stdout or '')
        return -9, out


def failures(text):
    seen = []
    for name in re.findall(r'^\s*Failed (\S+)', text, re.M):
        if name not in seen:
            seen.append(name)
    return seen


def by_twin(names):
    # a test that compares the product with the S3.1 oracle or with the recorded corpus: its name says Oracle, Equal, Corpus or Recorded
    return 'yes' if any(re.search(r'Oracle|Equal|Corpus|Recorded|Agree', n) for n in names) else 'no'


def main(argv):
    flags = [a for a in argv if a == '--check']
    opt = dict(zip([a for a in argv if a != '--check'][::2], [a for a in argv if a != '--check'][1::2]))
    if '--worktree' not in opt:
        print(__doc__)
        return 2
    wt = opt['--worktree']
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    timeout = int(opt.get('--timeout', '900'))
    bad = 0
    for mid, what, path, old, new in MUTANTS:
        text = open(os.path.join(wt, path), encoding='utf-8', newline='').read()
        n = text.count(old)
        if n != 1:
            print(f'APPLY-FAIL {mid}: the old text occurs {n} times in {path}')
            bad += 1
    if bad or flags:
        print(f'{len(MUTANTS)} mutants, {bad} that do not apply')
        return 1 if bad else 0
    out = opt.get('--out', 'mutants_s32_table.tsv')
    build = ['dotnet', 'build', PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    rc, text = sh(build, wt, 1800)
    if rc != 0:
        print('the clean worktree does not build:\n' + text[-2000:])
        return 2
    test = ['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--logger', 'console;verbosity=normal', '--filter']
    rc, text = sh(test + [STAGE1], wt, timeout)
    if rc != 0:
        print('the tests of the clean worktree are not green:\n' + text[-3000:])
        return 2
    rows = []
    for mid, what, path, old, new in MUTANTS:
        if only and mid not in only:
            continue
        full = os.path.join(wt, path)
        original = open(full, encoding='utf-8', newline='').read()
        t0 = time.time()
        result, stage, failing, twin = 'SURVIVED', '1', '', '-'
        try:
            open(full, 'w', encoding='utf-8', newline='').write(original.replace(old, new, 1))
            rc, log = sh(build, wt, 1800)
            if rc != 0:
                result, stage, failing = 'BUILD-FAIL', '-', (re.findall(r'error (CS\d+|[A-Z]+\d+)', log) or [''])[0]
            else:
                rc, log = sh(test + [STAGE1], wt, timeout)
                if rc != 0:
                    names = failures(log)
                    result, failing, twin = 'killed', ';'.join(names[:3]) + (f' (+{len(names) - 3})' if len(names) > 3 else '') or ('timeout' if rc == -9 else 'run failed'), by_twin(names)
                else:
                    stage = '2'
                    rc, log = sh(test + [STAGE2], wt, 3600)
                    if rc != 0:
                        names = failures(log)
                        result, failing, twin = 'killed', ';'.join(names[:3]) + (f' (+{len(names) - 3})' if len(names) > 3 else '') or ('timeout' if rc == -9 else 'run failed'), by_twin(names)
        finally:
            open(full, 'w', encoding='utf-8', newline='').write(original)
        if result == 'SURVIVED' and mid in EQUIVALENT:
            result = 'equivalent-survived'
        rows.append((mid, what, path.split('/')[-1], result, stage, twin, failing, f'{time.time() - t0:.0f}'))
        print('\t'.join(rows[-1]), flush=True)
        with open(out, 'w', encoding='utf-8') as f:
            f.write('id\twhat\tfile\tresult\tstage\tkilled by an oracle comparison\tfailing tests (first three)\tseconds\n')
            for r in rows:
                f.write('\t'.join(r) + '\n')
    judged = [r for r in rows if r[3] != 'BUILD-FAIL']
    print(f'judged {len(judged)}: killed {sum(r[3] == "killed" for r in judged)}, equivalent {sum(r[3] == "equivalent-survived" for r in judged)}, '
          f'SURVIVED {sum(r[3] == "SURVIVED" for r in judged)}, BUILD-FAIL {sum(r[3] == "BUILD-FAIL" for r in rows)}')
    return 0 if all(r[3] != 'SURVIVED' and r[3] != 'BUILD-FAIL' for r in rows) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

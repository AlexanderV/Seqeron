#!/usr/bin/env python3
"""S3.6, row R9: runs the hand-made single-site mutants of mutants_s36.py against the tests of the package (the method of analysis/s3/s35/run_s35_mutants.py: a worktree of the commit under test, built once; for every
mutant the text of one source file is changed, the product is built WITH the repository's analyzers (a mutant that they reject is BUILD-FAIL and is repaired, never counted), the test project is built without them, the tests
run, the file is restored).
Stages: 1 the default tests of the namespace SuffixTree.Esa.Tests.S3.Collections; 2 the fast existing tests of the edited members (FastaReaderTests, FastaBuildTests, IngestOptionsTests, DocMapSectionTests, SesaFormatTests, SesaLayoutTests; the whole of Ingest, SesaFormat... is 2,044 tests and 8.5 minutes,
too long for a mutant: the package-end stages run the existing tests of the edited code on the final head); 3 the Exhaustive fixture (CollectionExhaustiveTests), run only for a survivor of the earlier stages. A mutant is KILLED when a test fails or a run hangs past its timeout (`--blame-hang-timeout`: a hang is a kill); it SURVIVES when every stage passes.
usage: python3 -I run_s36_mutants.py --worktree DIR --out table.tsv [--only A,B] [--worker K --workers N] [--stages 1,2,3] [--check]"""
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s36 import MUTANTS  # noqa: E402

PRODUCT = 'src/SuffixTree/Algorithms/SuffixTree.Esa/SuffixTree.Esa.csproj'
PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
STAGE1 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Collections&Category!=Exhaustive&Category!=Large&Category!=Measurement'
STAGE2 = 'FullyQualifiedName~FastaReaderTests|FullyQualifiedName~FastaBuildTests|FullyQualifiedName~IngestOptionsTests|FullyQualifiedName~DocMapSectionTests|FullyQualifiedName~SesaFormatTests|FullyQualifiedName~SesaLayoutTests'
STAGE3 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Collections.CollectionExhaustiveTests'
BLAME = {'1': '120s', '2': '600s', '3': '900s'}   # a test that runs longer than this is a hang (a mutant that loops for ever): the test host is stopped and the run counts as failed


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


def by_oracle(names):
    return 'yes' if any(re.search(r'Equal|Oracle|Vector|Definition|Identity|ByteForByte|Bytes|RoundTrip|Python|Golden|Frozen|Opens|Refused|Damaged', n) for n in names) else 'no'


def apply(text, old, new, nth):
    at = -1
    for _ in range(nth):
        at = text.find(old, at + 1)
    return text[:at] + new + text[at + len(old):]


def main(argv):
    flags = [a for a in argv if a == '--check']
    rest = [a for a in argv if a != '--check']
    opt = dict(zip(rest[::2], rest[1::2]))
    if '--worktree' not in opt:
        print(__doc__)
        return 2
    wt = opt['--worktree']
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    worker, workers = int(opt.get('--worker', '0')), int(opt.get('--workers', '1'))
    stages = set(opt.get('--stages', '1,2,3').split(','))
    bad = 0
    for mid, what, path, old, new, nth, count, cells in MUTANTS:
        text = open(os.path.join(wt, path), encoding='utf-8', newline='').read()
        n = text.count(old)
        if n != count or nth > n or old == new:
            print(f'APPLY-FAIL {mid}: the old text occurs {n} times in {path} (expected {count}, nth {nth})')
            bad += 1
    if bad or flags:
        print(f'{len(MUTANTS)} mutants, {bad} that do not apply')
        return 1 if bad else 0
    out = opt.get('--out', 'mutants_s36_table.tsv')
    build_product = ['dotnet', 'build', PRODUCT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false']
    build = ['dotnet', 'build', PROJECT, '-c', 'Release', '--nologo', '-p:NuGetAudit=false', '-p:RunAnalyzers=false', '-p:EnforceCodeStyleInBuild=false']
    rc, text = sh(build_product, wt, 1800)
    if rc != 0:
        print('the clean worktree does not build with the analyzers:\n' + text[-2000:])
        return 2
    rc, text = sh(build, wt, 1800)
    if rc != 0:
        print('the clean worktree does not build:\n' + text[-2000:])
        return 2
    test = ['dotnet', 'test', PROJECT, '-c', 'Release', '--no-build', '--nologo', '--logger', 'console;verbosity=normal', '--filter']
    rc, text = sh(test + [STAGE1], wt, 900)
    if rc != 0:
        print('the tests of the clean worktree are not green:\n' + text[-3000:])
        return 2
    rows = []
    mine = [mu for i, mu in enumerate(MUTANTS) if i % workers == worker and (only is None or mu[0] in only)]
    for mid, what, path, old, new, nth, count, cells in mine:
        full = os.path.join(wt, path)
        original = open(full, encoding='utf-8', newline='').read()
        t0 = time.time()
        result, stage, failing, oracle = 'SURVIVED', '-', '', '-'
        try:
            open(full, 'w', encoding='utf-8', newline='').write(apply(original, old, new, nth))
            rc, log = sh(build_product, wt, 1800)
            if rc == 0:
                rc, log = sh(build, wt, 1800)
            if rc != 0:
                result, failing = 'BUILD-FAIL', (re.findall(r'error (CS\d+|[A-Z]+\d+)', log) or [''])[0]
            else:
                plan = []
                if '1' in stages:
                    plan.append(('1', STAGE1, 900))
                if '2' in stages:
                    plan.append(('2', STAGE2, 1800))
                if '3' in stages:
                    plan.append(('3', STAGE3, 3600))
                for st, flt, to in plan:
                    stage = st
                    rc, log = sh(test[:-1] + ['--blame-hang-timeout', BLAME[st], '--blame-hang-dump-type', 'none', '--filter', flt], wt, to)
                    if rc != 0:
                        names = failures(log)
                        result, oracle = 'killed', by_oracle(names)
                        failing = ';'.join(names[:3]) + (f' (+{len(names) - 3})' if len(names) > 3 else '') or ('timeout' if rc == -9 else 'hang' if 'hang' in log.lower() else 'run failed')
                        break
        finally:
            open(full, 'w', encoding='utf-8', newline='').write(original)
        rows.append((mid, what, path.split('/')[-1], result, stage, oracle, failing, f'{time.time() - t0:.0f}'))
        print('\t'.join(rows[-1]), flush=True)
        with open(out, 'w', encoding='utf-8') as f:
            f.write('id\twhat\tfile\tresult\tstage\tkilled by an oracle comparison\tfailing tests (first three)\tseconds\n')
            for r in rows:
                f.write('\t'.join(r) + '\n')
    judged = [r for r in rows if r[3] != 'BUILD-FAIL']
    print(f'judged {len(judged)}: killed {sum(r[3] == "killed" for r in judged)}, SURVIVED {sum(r[3] == "SURVIVED" for r in judged)}, BUILD-FAIL {sum(r[3] == "BUILD-FAIL" for r in rows)}')
    return 0 if all(r[3] not in ('SURVIVED', 'BUILD-FAIL') for r in rows) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

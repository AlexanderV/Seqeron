#!/usr/bin/env python3
"""S3.3, row R7: runs the hand-made single-site mutants of mutants_s33.py against the tests of the package (the method of analysis/s3/s32/run_s32_mutants.py: a worktree of the commit under test, built once;
for every mutant the text of one source file is changed, the test project is built (a build error is NOT a kill: BUILD-FAIL, repaired), the tests run, the file is restored).
Stages: 1 the default tests of the namespace SuffixTree.Esa.Tests.S3.Wide; 2 the Exhaustive fixture (WideExhaustiveTests; skipped for a mutant that only narrows a number, whose values in that fixture are all below 2^31, so a cast is the
identity there: argued); 3 the `Large` cells over the chain navigator at 2^31 + 10 symbols that the mutant names (`cells`), run only for a survivor of the earlier stages; `limit`: WideLimitTests.
A mutant is KILLED when a test fails (or a run hangs past its timeout); it SURVIVES when every stage passes; an equivalent one is argued in EQUIVALENT of mutants_s33.py.
usage: python3 -I run_s33_mutants.py --worktree DIR --out table.tsv [--only A,B] [--worker K --workers N] [--timeout 900] [--check]"""
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mutants_s33 import EQUIVALENT, MUTANTS  # noqa: E402

PROJECT = 'tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj'
STAGE1 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Wide&Category!=Exhaustive&Category!=Large&Category!=Measurement&Category!=Wide'
STAGE2 = 'FullyQualifiedName~SuffixTree.Esa.Tests.S3.Wide.WideExhaustiveTests'
BLAME = {'1': '120s', '2': '300s', '3': '600s'}   # a test that runs longer than this is a hang (a mutant that loops for ever): the test host is stopped and the run counts as failed
CELLS = {
    'mem': ['Mem_OneCallOverAGeneratedQueryOfMoreThanTwoToThe31Symbols', 'Mem_Stream'],
    'mum': ['MumReference_Stream', 'MumBoth_Stream', 'MumBoth_OneCallOverAGeneratedQuery'],
    'anchors': ['Anchors_OneCallAndStream'],
    'lcs': ['Lcs_TwoPasses', 'LcsKind_Stream'],
    'stream': ['Mem_Stream', 'MumBoth_Stream'],
    'all': ['Mem_Stream', 'MumBoth_Stream', 'Anchors_OneCallAndStream', 'Lcs_TwoPasses'],
}


EDGE = {'edge-mem': ['Mem'], 'edge-mem32': ['Mem_AtTwoToThe32_TheOffsetInsideTheLongEdgeThatA32BitNarrowingTurnsIntoAnotherSymbol'], 'edge-mum': ['Mum'], 'edge-anchors': ['Anchors'], 'edge-lcs': ['Lcs'], 'edge': ['Mem', 'Mum', 'Anchors', 'Lcs']}
FAR = {'far-mem': ['Mem'], 'far-mum': ['Mum'], 'far-al': ['AnchorsAndLcs'], 'far-stream': ['Stream_EveryKind'], 'far': ['Mem', 'Mum', 'AnchorsAndLcs', 'Stream_EveryKind']}   # a tiny real index and a query of 2^31 + 11 symbols whose one match is far from the start
GEN = ['APowKB&FullyQualifiedName~_Lcs', 'APowKB&FullyQualifiedName~_Mem', 'APowKB&FullyQualifiedName~_Anchors']   # the generated readers of (a^1000 b)*: the cells of seconds, over the long navigator of the index itself


def stage3(cells):
    """The list of filters of the stage-3 cells of a mutant, one `dotnet test` each, in the order of `cells` (parts joined with +); the first cell that fails kills the mutant."""
    out = []
    for part in cells.split('+'):
        if part == 'limit':
            out.append('FullyQualifiedName~SuffixTree.Esa.Tests.S3.Wide.WideLimitTests')
        elif part in EDGE:
            out.extend('FullyQualifiedName~WideLongEdgeLargeTests&Name=' + n for n in EDGE[part])
        elif part in FAR:
            out.extend('FullyQualifiedName~WideFarQueryLargeTests&Name=' + n for n in FAR[part])
        elif part == 'gen':
            out.extend('FullyQualifiedName~WideLargeTests&FullyQualifiedName~' + g for g in GEN)
        else:
            out.extend('FullyQualifiedName~WideChainLargeTests&Name=' + n for n in CELLS[part])
    return out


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
    return 'yes' if any(re.search(r'Oracle|Equal|Corpus|Recorded|Agree|Definition|IntCode|Chunk|Closed|Shifted|Chain', n) for n in names) else 'no'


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
    timeout = int(opt.get('--timeout', '900'))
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
    out = opt.get('--out', 'mutants_s33_table.tsv')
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
    mine = [mu for i, mu in enumerate(MUTANTS) if i % workers == worker and (only is None or mu[0] in only)]
    for mid, what, path, old, new, nth, count, cells in mine:
        full = os.path.join(wt, path)
        original = open(full, encoding='utf-8', newline='').read()
        t0 = time.time()
        result, stage, failing, oracle = 'SURVIVED', '1', '', '-'
        narrowing = mid.startswith('N')
        try:
            open(full, 'w', encoding='utf-8', newline='').write(apply(original, old, new, nth))
            rc, log = sh(build, wt, 1800)
            if rc != 0:
                result, stage, failing = 'BUILD-FAIL', '-', (re.findall(r'error (CS\d+|[A-Z]+\d+)', log) or [''])[0]
            else:
                plan = [('1', STAGE1, timeout)]
                if not narrowing and cells != 'limit':
                    plan.append(('2', STAGE2, 3600))
                if cells:
                    plan.extend(('3', flt, 3600) for flt in stage3(cells))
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
        if result == 'SURVIVED' and mid in EQUIVALENT:
            result = 'equivalent-survived'
        rows.append((mid, what, path.split('/')[-1], result, stage, oracle, failing, f'{time.time() - t0:.0f}'))
        print('\t'.join(rows[-1]), flush=True)
        with open(out, 'w', encoding='utf-8') as f:
            f.write('id\twhat\tfile\tresult\tstage\tkilled by an oracle comparison\tfailing tests (first three)\tseconds\n')
            for r in rows:
                f.write('\t'.join(r) + '\n')
    judged = [r for r in rows if r[3] != 'BUILD-FAIL']
    print(f'judged {len(judged)}: killed {sum(r[3] == "killed" for r in judged)}, equivalent {sum(r[3] == "equivalent-survived" for r in judged)}, '
          f'SURVIVED {sum(r[3] == "SURVIVED" for r in judged)}, BUILD-FAIL {sum(r[3] == "BUILD-FAIL" for r in rows)}')
    return 0 if all(r[3] not in ('SURVIVED', 'BUILD-FAIL') for r in rows) else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

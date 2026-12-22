#!/usr/bin/env python3
"""Runs the hand-made mutants of mutants.py against the unit tests of the checker (work package S2.16, row H2c): a copy of the checker and of its tests goes to a scratch directory, the unmutated copy must pass, then for every mutant the
checker is replaced by its mutated text, the tests run (test_s2_check.py and test_s1b_check.py, 120 s each at most; a hang counts as killed), and the original text is put back. Output: a table (id, what, line, result, the first test that
failed, seconds) and the diffs of all mutants.
usage: python3 -I run_mutants.py --out kill_table.tsv [--diffs mutants.diff] [--only M01,M05] [--attempt N]"""
import difflib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from mutants import M  # noqa: E402

FILES = ('s1b_check.py', 'test_s1b_check.py', 'test_s2_check.py')


def run_tests(work):
    """-> (killed, first failure, seconds)"""
    t0 = time.time()
    for name in ('test_s2_check.py', 'test_s1b_check.py'):
        try:
            p = subprocess.run([sys.executable, '-I', os.path.join(work, name)], capture_output=True, text=True, timeout=120, cwd=work)
        except subprocess.TimeoutExpired:
            return True, f'{name}: timeout', time.time() - t0
        if p.returncode != 0:
            m = re.search(r'^(?:FAIL|ERROR): (\S+)', p.stderr + p.stdout, re.M)
            return True, f'{name}: {m.group(1) if m else "exit code %d" % p.returncode}', time.time() - t0
    return False, '', time.time() - t0


def main(argv):
    opt = dict(zip(argv[::2], argv[1::2]))
    if '--out' not in opt:
        print(__doc__)
        return 2
    only = set(opt['--only'].split(',')) if '--only' in opt else None
    with open(os.path.join(PKG, 's1b_check.py')) as fh:
        original = fh.read()
    work = tempfile.mkdtemp(prefix='mut_s2_')
    try:
        for name in FILES:
            shutil.copy(os.path.join(PKG, name), os.path.join(work, name))
        killed, first, secs = run_tests(work)
        if killed:
            print(f'the unmutated checker does not pass its tests ({first}): no table')
            return 2
        print(f'baseline passes in {secs:.1f} s')
        rows, diffs, survivors = [], [], 0
        for mid, what, old, new in M:
            if only and mid not in only:
                continue
            if original.count(old) != 1 or old == new:
                rows.append((mid, what, '', 'APPLY-FAIL', f'old text occurs {original.count(old)} time(s)' if old != new else 'old == new', 0))
                survivors += 1
                continue
            line = original[:original.index(old)].count('\n') + 1
            mutated = original.replace(old, new)
            compile(mutated, 's1b_check.py', 'exec')
            diffs.append(''.join(difflib.unified_diff(original.splitlines(True), mutated.splitlines(True), f'a/s1b_check.py', f'b/s1b_check.py ({mid})', n=0)))
            with open(os.path.join(work, 's1b_check.py'), 'w') as fh:
                fh.write(mutated)
            killed, first, secs = run_tests(work)
            with open(os.path.join(work, 's1b_check.py'), 'w') as fh:
                fh.write(original)
            rows.append((mid, what, str(line), 'killed' if killed else 'SURVIVED', first, round(secs, 1)))
            survivors += not killed
            print(f'{mid} line {line}: {"killed" if killed else "SURVIVED"} {first} ({secs:.1f} s)', flush=True)
        with open(opt['--out'], 'w') as fh:
            fh.write('# attempt %s of the %d mutants of the S2 branches of s1b_check.py (run_mutants.py); killed = a unit test of test_s2_check.py or test_s1b_check.py failed, errored or timed out\n' % (opt.get('--attempt', '1'), len(rows)))
            fh.write('id\twhat\tline\tresult\tfirst failing test\tseconds\n')
            for r in rows:
                fh.write('\t'.join(str(x) for x in r) + '\n')
            fh.write(f'# {len(rows)} mutants, {len(rows) - survivors} killed, {survivors} survived\n')
        if '--diffs' in opt:
            with open(opt['--diffs'], 'w') as fh:
                fh.write('\n'.join(diffs))
        print(f'{len(rows)} mutants, {len(rows) - survivors} killed, {survivors} survived')
        return 0 if survivors == 0 else 1
    finally:
        shutil.rmtree(work, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

#!/usr/bin/env python3
"""Line coverage of the S2 code of the hand-off package (work package S2.16, row H2b), with the standard library only (no package is installed): the unit tests run in ONE process under a line tracer; every call of a Python script of the
package through `subprocess.run([python, '-I', script, ...])` is replaced by an in-process run of that script (runpy, with sys.argv set and stdout / stderr captured), so that the lines that the tests reach through the command line count.
Calls of anything else (bash, git, dotnet) are left alone. Reported per file: the executable lines of the S2 code (the region between the markers `S2.16 begin` and `S2.16 end` of s1b_check.py, s1b_form.py and s1b_refs.py, and the whole of the
new modules), the lines executed, the lines not executed (with their text). Lines that cannot run in a test (the `if __name__ == '__main__'` guard of a module that the tests run through runpy IS run; a line marked `# pragma: no cover` is not counted).
usage: python3 -I coverage_s2.py [--list-uncovered] [--out FILE]      exit code 0 = every executable line of the S2 code was executed"""
import contextlib
import io
import os
import runpy
import subprocess
import sys
import threading
import traceback
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
REGION_FILES = {'s1b_check.py': True, 's1b_form.py': True, 's1b_refs.py': True}
WHOLE_FILES = ['s2_sections.py', 's2_fasta.py', 's2_perfcell.py', 's2_pins.py', 's2_filelist.py']
TESTS = ['test_s2_check', 'test_s2_form', 'test_s2_fasta', 'test_s2_pins', 'test_s2_perfcell', 'test_s2_filelist', 'test_s1b_check']

hits = {}


def tracer(frame, event, arg):
    name = os.path.basename(frame.f_code.co_filename)
    if name not in REGION_FILES and name not in WHOLE_FILES:
        return None
    if os.path.dirname(os.path.abspath(frame.f_code.co_filename)) != HERE:
        return None
    s = hits.setdefault(name, set())

    def local(f, e, a):
        if e == 'line':
            s.add(f.f_lineno)
        return local
    s.add(frame.f_lineno)
    return local


real_run = subprocess.run


def fake_run(cmd, *args, **kw):
    """a call of one of this package's Python scripts runs in this process"""
    if isinstance(cmd, (list, tuple)) and len(cmd) >= 3 and cmd[0] == sys.executable and cmd[1] == '-I' and str(cmd[2]).startswith(HERE) and str(cmd[2]).endswith('.py'):
        script, argv = cmd[2], [str(x) for x in cmd[3:]]
        out, err = io.StringIO(), io.StringIO()
        old = sys.argv
        sys.argv = [script, *argv]
        code = 0
        try:
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                runpy.run_path(script, run_name='__main__')
        except SystemExit as e:
            code = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
        except Exception:                      # a crash of the script is what a process would show: a traceback and exit code 1
            err.write(traceback.format_exc())
            code = 1
        finally:
            sys.argv = old
        return subprocess.CompletedProcess(cmd, code, out.getvalue(), err.getvalue())
    return real_run(cmd, *args, **kw)


def region_lines(path):
    """the line numbers inside the S2.16 regions of a file (or all of it when there is no marker)"""
    with open(path) as fh:
        text = fh.read().splitlines()
    inside, out = False, set()
    for i, line in enumerate(text, 1):
        if 'S2.16 begin' in line:
            inside = True
        if inside:
            out.add(i)
        if 'S2.16 end' in line:
            inside = False
    return out


def executable(path):
    import trace
    return set(trace._find_executable_linenos(path))   # noqa: SLF001


def main(argv):
    subprocess.run = fake_run
    suite = unittest.TestSuite()
    loader = unittest.TestLoader()
    for name in TESTS:
        suite.addTests(loader.loadTestsFromName(name))
    threading.settrace(tracer)
    sys.settrace(tracer)
    result = unittest.TextTestRunner(stream=io.StringIO(), verbosity=0).run(suite)
    sys.settrace(None)
    threading.settrace(None)
    print(f'tests: {result.testsRun} run, {len(result.failures)} failed, {len(result.errors)} errors, {len(result.skipped)} skipped')
    for t, tb in (result.failures + result.errors)[:5]:
        print('  ', t, tb.splitlines()[-1][:200])
    total_exec = total_hit = 0
    report = []
    for name in list(REGION_FILES) + WHOLE_FILES:
        path = os.path.join(HERE, name)
        ex = executable(path)
        if name in REGION_FILES:
            ex &= region_lines(path)
        with open(path) as fh:
            text = fh.read().splitlines()
        ex = {n for n in ex if 'pragma: no cover' not in text[n - 1] and text[n - 1].strip() not in ('', 'pass')}
        got = hits.get(name, set()) & ex
        missing = sorted(ex - got)
        total_exec += len(ex)
        total_hit += len(got)
        report.append((name, len(ex), len(got), missing, text))
        print(f'{name:<18} {len(got):>5} of {len(ex):>5} executable lines of the S2 code executed ({100.0 * len(got) / max(1, len(ex)):.1f} %)')
        if '--list-uncovered' in argv:
            for n in missing:
                print(f'    not executed: {name}:{n}: {text[n - 1].strip()[:150]}')
    print(f'TOTAL {total_hit} of {total_exec} ({100.0 * total_hit / max(1, total_exec):.2f} %)')
    if '--out' in argv:
        with open(argv[argv.index('--out') + 1], 'w') as fh:
            for name, ex, got, missing, text in report:
                fh.write(f'{name}\t{ex}\t{got}\t{",".join(map(str, missing))}\n')
    return 0 if total_hit == total_exec and result.wasSuccessful() else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

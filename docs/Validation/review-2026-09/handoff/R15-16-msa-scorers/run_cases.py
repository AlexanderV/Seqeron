#!/usr/bin/env python3
"""run_cases.py CASES.jsonl RESULTS.jsonl [--bin DIR]: runs every case in an empty directory and records return code, standard output and standard error.

The programs are DIR/bali_score301, DIR/bali_score4, DIR/bali_score4_reliable, DIR/bali_score4_block and `java -jar DIR/FastSP.jar` (DIR: /opt/bin). The environment given to them holds PATH and LANG only.
"""
import json
import os
import subprocess
import sys
import tempfile

ENV = {'PATH': '/usr/local/bin:/usr/bin:/bin', 'LANG': 'C'}


def command(case, bindir):
    if case['program'] == 'fastsp':
        return ['java', '-jar', os.path.join(bindir, 'FastSP.jar')] + case['args']
    return [os.path.join(bindir, case['program'])] + case['args']


def run(case, bindir):
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in case['files'].items():
            with open(os.path.join(tmp, name), 'w', newline='') as f:
                f.write(text)
        try:
            p = subprocess.run(command(case, bindir), cwd=tmp, env=ENV, capture_output=True, timeout=120)
            rc, out, err = p.returncode, p.stdout.decode('latin-1'), p.stderr.decode('latin-1')
        except subprocess.TimeoutExpired:
            rc, out, err = 'timeout', '', ''
    return dict(case, rc=rc, stdout=out, stderr=err)


def main():
    bindir = sys.argv[sys.argv.index('--bin') + 1] if '--bin' in sys.argv else '/opt/bin'
    count, failed = 0, 0
    with open(sys.argv[1]) as cases, open(sys.argv[2], 'w', newline='\n') as results:
        for line in cases:
            result = run(json.loads(line), bindir)
            results.write(json.dumps(result, sort_keys=True) + '\n')
            count += 1
            failed += result['rc'] != 0
            if count % 100 == 0:
                print('%d cases run, %d with a non-zero exit' % (count, failed), flush=True)
    print('done: %d cases, %d with a non-zero exit' % (count, failed))


if __name__ == '__main__':
    main()

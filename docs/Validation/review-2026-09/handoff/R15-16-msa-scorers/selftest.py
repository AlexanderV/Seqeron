#!/usr/bin/env python3
"""Network-free self-test of the package, without Docker: the inputs are deterministic and well formed, and the runner records what a program does (a stand-in script replaces the scorers)."""
import json
import os
import stat
import subprocess
import sys
import tempfile
from xml.dom import minidom

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    with tempfile.TemporaryDirectory() as tmp:
        first, second = os.path.join(tmp, 'a.jsonl'), os.path.join(tmp, 'b.jsonl')
        for path in (first, second):
            subprocess.run([sys.executable, os.path.join(HERE, 'make_inputs.py'), path], check=True)
        with open(first) as a, open(second) as b:
            text = a.read()
            assert text == b.read(), 'the inputs differ between two runs'
        cases = [json.loads(line) for line in text.split('\n') if line]
        assert len(cases) == 1050 and len({c['id'] for c in cases}) == len(cases), 'unexpected number of cases'
        for case in cases:
            for name, content in case['files'].items():
                if name.endswith('.xml'):
                    minidom.parseString(content)

        stand_in = os.path.join(tmp, 'bin')
        os.makedirs(stand_in)
        for name in ('bali_score301', 'bali_score4', 'bali_score4_reliable', 'bali_score4_block'):
            path = os.path.join(stand_in, name)
            with open(path, 'w') as f:
                f.write('#!/bin/sh\necho "$0 $*"\nexit 3\n')
            os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
        few = os.path.join(tmp, 'few.jsonl')
        with open(few, 'w') as f:
            f.write(''.join(json.dumps(c) + '\n' for c in cases if c['program'] != 'fastsp' and c['id'].startswith(('S00', 'C00'))))
        out = os.path.join(tmp, 'results.jsonl')
        subprocess.run([sys.executable, os.path.join(HERE, 'run_cases.py'), few, out, '--bin', stand_in], check=True, stdout=subprocess.DEVNULL)
        with open(out) as f:
            results = [json.loads(line) for line in f]
        assert results and all(r['rc'] == 3 and r['stdout'].rstrip().endswith(' '.join(r['args'])) for r in results), 'the runner does not record the program'
    print('self-test passed: %d cases' % len(cases))


if __name__ == '__main__':
    main()

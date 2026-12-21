#!/usr/bin/env python3
"""Runs a command under the independent sampler of the hand-off package (s1b_sampler.py: RssAnon of the process every 100 ms from /proc) and writes <prefix>.out, <prefix>.err, <prefix>.rc and <prefix>.sampler.json.
usage: python3 -I sampled.py <prefix> -- <command> [args...]      (work package S2.18; stdlib only; sends nothing anywhere)"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLER = os.path.join(HERE, '..', '..', 's1b-handoff', 's1b_sampler.py')


def run(prefix, command, interval_ms=100):
    with open(prefix + '.out', 'wb') as out, open(prefix + '.err', 'wb') as err:
        proc = subprocess.Popen(command, stdout=out, stderr=err)
        sampler = subprocess.Popen([sys.executable, '-I', SAMPLER, '--pid', str(proc.pid), '--out', prefix + '.series.tsv', '--summary', prefix + '.sampler.json', '--interval-ms', str(interval_ms), '--disk-interval-ms', '60000'])
        rc = proc.wait()
        sampler.wait()
    with open(prefix + '.rc', 'w') as fh:
        fh.write(f'{rc}\n')
    return rc


if __name__ == '__main__':
    if len(sys.argv) < 4 or sys.argv[2] != '--':
        print(__doc__)
        sys.exit(2)
    sys.exit(run(sys.argv[1], sys.argv[3:]))

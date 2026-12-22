#!/usr/bin/env python3
"""The pins of the S2.15 gate against the S2 reference table (work package S2.16, rows H3 and H4): reference_pins_s215.tsv holds the hashes that the accepted S2.15 gate measured (the container SHA-256 of dna 10^8 Full and Core and of
dna 5x10^8 Full, the SHA-256 and length of every section of the containers of 10^8 and 5x10^8, the SA hash of libsais at 5x10^8), written by `s2_pins.py make` from the committed result files of S2.15 (analysis/bench/results_s215_*), not typed.
`s2_pins.py check <reference_hashes_s2.tsv>` compares the table that THIS package's scripts wrote with the pins: every pin whose key is in the table must be equal; a pin whose key is missing is `not measured`; exit 0 = no pin differs (and, with
--require, none is missing). A hash that differs is a finding to explain, never a reason to edit the pins or the table.
  s2_pins.py make <analysis/bench directory> > reference_pins_s215.tsv
  s2_pins.py check <reference_hashes_s2.tsv> [--pins reference_pins_s215.tsv] [--require]"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
HEAD = ['kind', 'n', 'profile', 'item', 'sha256', 'bytes', 'source']


def lines(path):
    with open(path) as fh:
        return fh.read().splitlines()


def make(bench):
    rows = []
    pins = os.path.join(bench, 'results_s215_g0_pins.txt')
    text = lines(pins)
    section = None
    for line in text:
        f = line.split('\t')
        if f[0] == 'dna_100m' and f[1] in ('full', 'core') and len(f) >= 4:
            profile = f[1]
            rows.append(('dna', '100000000', profile, 'container', f[3], f[2], 'results_s215_g0_pins.txt (G0.1)'))
        m = re.match(r'sections of the (Full|Core) container of dna_100m', line)
        if m:
            section = m.group(1).lower()
            continue
        g = line.split()
        if section and len(g) == 5 and g[0].isdigit():
            rows.append(('dna', '100000000', section, f'section:{g[1]}', g[4], g[3], 'results_s215_g0_pins.txt (sections)'))
        elif section and g and g[0] == 'header':
            m2 = re.search(r'textsha=(\w+)', line)
            section = None if not m2 else section
    for profile, name in (('full', 'results_s215_g2_sections.txt'), ('core', 'results_s215_g2_sections_core.txt')):
        for line in lines(os.path.join(bench, name)):
            g = line.split()
            if len(g) >= 5 and g[0].isdigit():
                rows.append(('dna', '500000000', profile, f'section:{g[1]}', g[4], g[3], f'{name}'))
    for line in lines(os.path.join(bench, 'results_s215_g2_chain.txt')):
        m = re.search(r'G2\.3 container sha256 (\w+) length (\d+)', line)
        if m:
            rows.append(('dna', '500000000', 'full', 'container', m.group(1), m.group(2), 'results_s215_g2_chain.txt (G2.3)'))
        m = re.search(r'text bytes (\d+) sha256 (\w+)', line)
        if m:
            rows.append(('dna', '500000000', 'full', 'input', m.group(2), m.group(1), 'results_s215_g2_chain.txt (step 1)'))
        m = re.search(r'core build rc=0: .*file_size=(\d+)', line)
        if m:
            rows.append(('dna', '500000000', 'core', 'container_bytes', '-', m.group(1), 'results_s215_g2_chain.txt (step 9)'))
    sa = [r for r in rows if r[0] == 'dna' and r[1] == '500000000' and r[3] == 'section:SA' and r[2] == 'full']
    print('\t'.join(HEAD))
    for r in rows:
        print('\t'.join(r))
    return 0 if sa else 1


def load_table(path):
    rows = {}
    with open(path) as fh:
        for raw in fh:
            f = raw.rstrip('\n').split('\t')
            if raw.startswith('#') or f[0] in ('kind', '') or len(f) < 6:
                continue
            rows[(f[0], f[1], f[2], f[3])] = (f[4], f[5])
    return rows


def check(table_path, pins_path, require):
    table = load_table(table_path)
    equal = differ = missing = 0
    for raw in lines(pins_path)[1:]:
        f = raw.split('\t')
        kind, n, profile, item, sha, size = f[:6]
        if item == 'container_bytes':
            got = table.get((kind, n, profile, 'container'))
            if got is None:
                missing += 1
                print(f'  not measured {kind} {n} {profile} container (pin: {size} bytes)')
            elif got[1] == size:
                equal += 1
            else:
                differ += 1
                print(f'  DIFFERS {kind} {n} {profile} container bytes: table {got[1]}, pin {size} ({f[6]})')
            continue
        got = table.get((kind, n, profile, item))
        if got is None:
            missing += 1
            print(f'  not measured {kind} {n} {profile} {item}')
        elif got[0] == sha and got[1] == size:
            equal += 1
        else:
            differ += 1
            print(f'  DIFFERS {kind} {n} {profile} {item}: table {got[0][:16]}... {got[1]} bytes, pin {sha[:16]}... {size} bytes ({f[6]})')
    print(f'pins of the S2.15 gate: {equal} equal, {differ} differ, {missing} not measured by this table')
    return 0 if differ == 0 and (missing == 0 or not require) else 1


def main(argv):
    if len(argv) >= 2 and argv[0] == 'make':
        return make(argv[1])
    if len(argv) >= 2 and argv[0] == 'check':
        pins = argv[argv.index('--pins') + 1] if '--pins' in argv else os.path.join(HERE, 'reference_pins_s215.tsv')
        return check(argv[1], pins, '--require' in argv)
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

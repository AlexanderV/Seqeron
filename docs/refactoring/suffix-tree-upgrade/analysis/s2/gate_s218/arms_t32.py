#!/usr/bin/env python3
"""Rows T5 (c) and T6 of S2.18: the time of the 32-bit `Traverse` of the arm A (the head) against the arm B (the change), with the null A / A beside it, and the time of the 64-bit traversal relative to the 32-bit one.
One cell = one container. A round runs the arms A, B and A' (the head again: the null) and, with --t64, the arm T (the change's 64-bit traversal), each one fresh process of TraverseProbe (`<probe> <container> t32|t64 --hash no`: the counting
visitor without the hash, so that what is timed is the traversal), in an order that is rotated by one place a round. Every run is appended to the TSV of the cell (round, arm, mode, seconds, exit code, nodes, own RssAnon peak), so that
a cell can be extended with more rounds (the pooled rounds are what the summary reads). The summary: the figure A / B = the median of A's seconds over the median of B's (the per-round ratios, their range, the null A / A' the same way), and with T the ratio
of the medians T / B (the 64-bit traversal over the 32-bit one of the change). The protocol of the row: 5 rounds per cell first; a cell whose null lies outside 0.97 - 1.03 gets 5 more rounds, pooled; the cell with the lowest A / B (the one that decides)
is extended to 12 rounds.
usage: python3 -I arms_t32.py run --container FILE --probe-a DLL --probe-b DLL --out CELL.tsv --rounds N [--t64]      (adds N rounds to the file)
       python3 -I arms_t32.py summary CELL.tsv                                                           (prints the JSON summary)
Stdlib only; sends nothing anywhere."""
import json
import os
import statistics
import subprocess
import sys

COLS = ['round', 'arm', 'mode', 'seconds', 'exit_code', 'nodes', 'rssanon_own_peak_mb', 'cpu_s']


def probe_rows(text):
    out = {}
    for line in text.splitlines():
        f = line.split('\t')
        if len(f) >= 4 and f[0] == 'R':
            out[f[2]] = f[3]
    return out


def read(path):
    rows = []
    if os.path.exists(path):
        for line in open(path).read().splitlines()[1:]:
            f = line.split('\t')
            rows.append(dict(zip(COLS, f)))
    return rows


def run(container, a, b, out, rounds, with_t64):
    arms = [('A', a, 't32'), ('B', b, 't32'), ('N', a, 't32')] + ([('T', b, 't64')] if with_t64 else [])
    have = read(out)
    first = (max(int(r['round']) for r in have) + 1) if have else 0
    new = not os.path.exists(out)
    with open(out, 'a') as fh:
        if new:
            fh.write('\t'.join(COLS) + '\n')
        for rnd in range(first, first + rounds):
            k = rnd % len(arms)
            order = arms[k:] + arms[:k]
            for name, dll, mode in order:
                # S2.18, added after the run (the first attempt of T5 had only the wall-clock seconds of the traversal): the CPU time of the process (user + system, from wait4: the time that the guest charged to it, which a neighbour's steal does not
                # lengthen) is recorded beside the wall-clock one; the row's figure stays the wall-clock one
                proc = subprocess.Popen(['dotnet', dll, container, mode, '--hash', 'no', '--label', f'{name}{rnd}'], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
                text = proc.stdout.read()
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                r = probe_rows(text)
                cpu = usage.ru_utime + usage.ru_stime
                fh.write('\t'.join(str(x) for x in [rnd, name, mode, r.get('traverse_s', ''), proc.returncode, r.get('nodes', ''), r.get('rssanon_peak_mb', ''), f'{cpu:.3f}']) + '\n')
                fh.flush()
                print(f'round {rnd} arm {name} {mode}: {r.get("traverse_s")} s wall, {cpu:.2f} s cpu (rc {proc.returncode})', flush=True)


def summary(path):
    rows = [r for r in read(path) if r['exit_code'] == '0' and r['seconds']]
    by = {}
    for r in rows:
        by.setdefault(r['arm'], {})[int(r['round'])] = float(r['seconds'])
    rounds = sorted(set(by.get('A', {})) & set(by.get('B', {})) & set(by.get('N', {})))
    out = {'rounds': len(rounds)}
    if not rounds:
        return out
    # the arm T runs in the first rounds only (the extension rounds of the protocol leave it out): its median is over the rounds that have it, the others over the rounds that have A, B and A'
    med = {k: statistics.median(by[k][i] for i in rounds if i in by[k]) for k in by if any(i in by[k] for i in rounds)}
    out['median_seconds'] = {k: round(v, 3) for k, v in med.items()}
    out['A_over_B'] = round(med['A'] / med['B'], 4)
    cpu = {}
    for r in rows:
        if r.get('cpu_s'):
            cpu.setdefault(r['arm'], {})[int(r['round'])] = float(r['cpu_s'])
    if all(k in cpu for k in ('A', 'B', 'N')):
        cr = sorted(set(cpu['A']) & set(cpu['B']) & set(cpu['N']))
        if cr:
            cm = {k: statistics.median(cpu[k][i] for i in cr) for k in ('A', 'B', 'N')}
            out['cpu_median_seconds'] = {k: round(v, 3) for k, v in cm.items()}
            out['cpu_A_over_B'] = round(cm['A'] / cm['B'], 4)
            out['cpu_null_A_over_Aprime'] = round(cm['A'] / cm['N'], 4)
    out['null_A_over_Aprime'] = round(med['A'] / med['N'], 4)
    ratios = [by['A'][i] / by['B'][i] for i in rounds]
    nulls = [by['A'][i] / by['N'][i] for i in rounds]
    out['per_round_A_over_B'] = [round(x, 4) for x in ratios]
    out['range_A_over_B'] = [round(min(ratios), 4), round(max(ratios), 4)]
    out['per_round_null'] = [round(x, 4) for x in nulls]
    out['null_in_band'] = 0.97 <= out['null_A_over_Aprime'] <= 1.03
    out['A_over_B_at_least_0.97'] = out['A_over_B'] >= 0.97
    if 'T' in by:
        both = [i for i in rounds if i in by['T']]
        if both:
            out['T64_over_B32'] = round(statistics.median(by['T'][i] for i in both) / statistics.median(by['B'][i] for i in both), 4)
            out['per_round_T64_over_B32'] = [round(by['T'][i] / by['B'][i], 4) for i in both]
    return out


if __name__ == '__main__':
    argv = sys.argv[1:]
    if argv and argv[0] == 'summary' and len(argv) == 2:
        print(json.dumps(summary(argv[1]), indent=1))
    elif argv and argv[0] == 'run':
        opt, flags = {}, set()
        i = 1
        while i < len(argv):
            if argv[i] == '--t64':
                flags.add('t64')
                i += 1
            else:
                opt[argv[i]] = argv[i + 1]
                i += 2
        if not all(k in opt for k in ('--container', '--probe-a', '--probe-b', '--out', '--rounds')):
            print(__doc__)
            sys.exit(2)
        run(opt['--container'], opt['--probe-a'], opt['--probe-b'], opt['--out'], int(opt['--rounds']), 't64' in flags)
    else:
        print(__doc__)
        sys.exit(2)

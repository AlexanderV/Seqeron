#!/usr/bin/env python3
"""The summary of the step `perf-cell` of s2.sh (work package S2.16, carried from the orchestrator's verification of S2.15b, item (c)): the cell `prot_1m` in memory, 4 threads, `locate` alone, this head (B) against the
S1 head (A), read by the 60-process probe (analysis/s2/gate_s215b/LocateProbe). One process prints `PROBE locate threads 4 B/A median-of-paired <ratio> ...` (the median of its 9 block ratios B / A of the throughput); the
figure of the cell is the MEDIAN OVER THE PROCESSES of those numbers, with q25 - q75, min - max and n, and the null (A = B = the S1 head, the same number of processes) beside it. The host line says where the figure was read
(CPU model name, model, stepping, L3, kernel, runtime): the sessions of S2.15 and S2.15b read this cell at 0.967 - 0.970 and at 1.00 - 1.02 on different days, the cause was never found, so the figure is only meaningful with its host.
  s2_perfcell.py summarize --ab FILE --null FILE --head COMMIT --s1-head COMMIT --out perf_cell.json [--procs N] [--host-json FILE]
  s2_perfcell.py host                      prints the host line as JSON (lscpu, uname, the .NET runtime of `dotnet --list-runtimes`)
The file perf_cell.json is what s1b_form.py puts into the form (key perf_cell) and s1b_check.py judges (gate PC1: a figure is printed, a figure below 0.97 over 30 or more processes is a WARN, never a FAIL)."""
import json
import re
import statistics
import subprocess
import sys

PROBE = re.compile(r'^PROBE (\S+) threads (\d+) B/A median-of-paired ([\d.]+)')


def figures(path):
    """the per-process figures of a probe file ('# proc i' blocks with their PROBE lines), in order"""
    out = []
    with open(path) as fh:
        for line in fh:
            m = PROBE.match(line)
            if m and m.group(1) == 'locate':
                out.append(float(m.group(3)))
    return out


def quantile(sorted_values, f):
    return sorted_values[min(len(sorted_values) - 1, int(f * len(sorted_values)))]


def describe(values):
    """median, q25, q75, min, max, n of the per-process figures (None for an empty list)"""
    if not values:
        return None
    s = sorted(values)
    return {'median': round(statistics.median(s), 4), 'q25': round(quantile(s, 0.25), 4), 'q75': round(quantile(s, 0.75), 4), 'min': s[0], 'max': s[-1], 'n': len(s)}


def host():
    """CPU model name, model, stepping, L3, cores, kernel, runtime (lscpu is Linux: inside the image it is the VM's view; a value that is not there is 'unknown')"""
    info = {'cpu_name': 'unknown', 'cpu_model': 'unknown', 'stepping': 'unknown', 'l3': 'unknown', 'cores': 'unknown', 'kernel': 'unknown', 'runtime': 'unknown', 'arch': 'unknown'}
    try:
        text = subprocess.run(['lscpu'], capture_output=True, text=True, timeout=10).stdout
        for line in text.splitlines():
            key, _, val = line.partition(':')
            key, val = key.strip(), val.strip()
            if key == 'Model name':
                info['cpu_name'] = val
            elif key == 'Model':
                info['cpu_model'] = val
            elif key == 'Stepping':
                info['stepping'] = val
            elif key in ('L3 cache', 'L3'):
                info['l3'] = val
            elif key == 'CPU(s)':
                info['cores'] = val
            elif key == 'Architecture':
                info['arch'] = val
    except (OSError, subprocess.SubprocessError):
        pass
    try:
        info['kernel'] = subprocess.run(['uname', '-r'], capture_output=True, text=True, timeout=10).stdout.strip() or 'unknown'
        rt = subprocess.run(['dotnet', '--list-runtimes'], capture_output=True, text=True, timeout=30).stdout
        info['runtime'] = next((l.split()[1] for l in rt.splitlines() if l.startswith('Microsoft.NETCore.App')), 'unknown')
    except (OSError, subprocess.SubprocessError):
        pass
    return info


def summarize(ab_path, null_path, head, s1_head, procs, host_info):
    ab, nu = figures(ab_path), figures(null_path)
    return {'cell': 'prot_1m:mem:4', 'operation': 'locate', 'head': head, 's1_head': s1_head, 'procs_requested': procs, 'ab': describe(ab), 'null': describe(nu), 'host': host_info}


def main(argv):
    if not argv or argv[0] not in ('summarize', 'host'):
        print(__doc__)
        return 2
    if argv[0] == 'host':
        print(json.dumps(host(), indent=1))
        return 0
    opt = dict(zip(argv[1::2], argv[2::2]))
    for key in ('--ab', '--null', '--head', '--s1-head', '--out'):
        if key not in opt:
            print(__doc__)
            return 2
    hostinfo = json.load(open(opt['--host-json'])) if '--host-json' in opt else host()
    result = summarize(opt['--ab'], opt['--null'], opt['--head'], opt['--s1-head'], int(opt.get('--procs', 0)), hostinfo)
    with open(opt['--out'], 'w') as fh:
        json.dump(result, fh, indent=1)
    ab, nu = result['ab'], result['null']
    print(f"perf-cell prot_1m:mem:4 locate, B / A against the S1 head: {ab['median'] if ab else 'no figure'} [q25 - q75 {ab['q25'] if ab else '-'} - {ab['q75'] if ab else '-'}, min - max {ab['min'] if ab else '-'} - {ab['max'] if ab else '-'}] over {ab['n'] if ab else 0} process(es); "
          f"null {nu['median'] if nu else 'no figure'} over {nu['n'] if nu else 0}; host {result['host']['cpu_name']} model {result['host']['cpu_model']} stepping {result['host']['stepping']} L3 {result['host']['l3']}")
    return 0 if ab else 1


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))

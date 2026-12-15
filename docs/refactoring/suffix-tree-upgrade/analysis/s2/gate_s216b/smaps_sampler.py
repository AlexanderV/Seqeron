#!/usr/bin/env python3
"""S2.16b measurement script (rows B1 and B7), outside src/ and apps/: reads /proc/<pid>/smaps of a process from OUTSIDE it every --interval-ms and splits the anonymous resident bytes into
  gc      the managed heap: the run of adjacent mappings that contains the address in --anchor-file (GcProbe writes the address of a pinned array inside the GC reservation; the run is the reservation, about 50 GiB here)
  heap    [heap], the main arena of the C library (brk)
  arena   the thread-arena heaps of the C library (a read-write mapping of at most 64 MiB that starts at a 64 MiB boundary)
  other   every other anonymous mapping (mapped blocks of the arenas, thread stacks, the runtime's own memory)
and writes one row a sample: wall clock (unix ms, the clock of GcProbe's series and markers), RssAnon of /proc/<pid>/status, and the four parts in kB. It reads, it never signals the process, and it ends when the process ends
or when --stop-file appears. Nothing here is shipped; nothing is sent anywhere.
usage: smaps_sampler.py --pid PID --anchor-file FILE --out series.tsv [--interval-ms 100] [--stop-file FILE]
"""
import argparse
import os
import time

MIB64 = 64 << 20


def read_status_rssanon(pid):
    try:
        with open(f'/proc/{pid}/status') as fh:
            for line in fh:
                if line.startswith('RssAnon:'):
                    return int(line.split()[1])
    except OSError:
        return None
    return None


def parse_smaps(pid):
    """[(start, end, perms, name, anon_kb)] of every mapping, or None when the process is gone"""
    try:
        with open(f'/proc/{pid}/smaps') as fh:
            text = fh.read()
    except OSError:
        return None
    vmas = []
    cur = None
    for line in text.splitlines():
        first = line.split(' ', 1)[0]
        if '-' in first and ':' not in first:
            parts = line.split(None, 5)
            a, b = parts[0].split('-')
            cur = [int(a, 16), int(b, 16), parts[1], parts[5].strip() if len(parts) > 5 else '', 0]
            vmas.append(cur)
        elif cur is not None and line.startswith('Anonymous:'):
            cur[4] = int(line.split()[1])
    return vmas


def split(vmas, anchor):
    """(total, gc, heap, arena, other, run_gib) in kB (run_gib: the size of the run that was taken for the GC reservation)"""
    at = next((k for k, v in enumerate(vmas) if v[0] <= anchor < v[1]), None)
    gc = 0
    lo = hi = -1
    run_gib = 0.0
    if at is not None:
        lo = hi = at
        while lo > 0 and vmas[lo - 1][1] == vmas[lo][0] and not vmas[lo - 1][3]:
            lo -= 1
        while hi < len(vmas) - 1 and vmas[hi][1] == vmas[hi + 1][0] and not vmas[hi + 1][3]:
            hi += 1
        gc = sum(v[4] for v in vmas[lo:hi + 1])
        run_gib = (vmas[hi][1] - vmas[lo][0]) / (1 << 30)
    total = heap = arena = 0
    for k, v in enumerate(vmas):
        total += v[4]
        if lo <= k <= hi and lo >= 0:
            continue
        if v[3] == '[heap]':
            heap += v[4]
        elif not v[3] and v[2] == 'rw-p' and v[0] % MIB64 == 0 and v[1] - v[0] <= MIB64:
            arena += v[4]
    other = total - gc - heap - arena
    return total, gc, heap, arena, other, run_gib


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pid', type=int, required=True)
    ap.add_argument('--anchor-file', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--interval-ms', type=int, default=100)
    ap.add_argument('--stop-file')
    a = ap.parse_args()
    anchor = None
    with open(a.out, 'w') as out:
        out.write('t_unix_ms\trssanon_kb\tanon_smaps_kb\tgc_kb\theap_kb\tarena_kb\tother_kb\tgc_run_gib\n')
        while True:
            if a.stop_file and os.path.exists(a.stop_file):
                break
            if anchor is None and os.path.exists(a.anchor_file):
                try:
                    anchor = int(open(a.anchor_file).read().strip(), 16)
                except ValueError:
                    anchor = None
            vmas = parse_smaps(a.pid)
            if vmas is None:
                break
            now = int(time.time() * 1000)
            rss = read_status_rssanon(a.pid)
            total, gc, heap, arena, other, run = split(vmas, anchor if anchor is not None else -1)
            out.write(f'{now}\t{rss if rss is not None else -1}\t{total}\t{gc}\t{heap}\t{arena}\t{other}\t{run:.1f}\n')
            out.flush()
            time.sleep(a.interval_ms / 1000.0)


if __name__ == '__main__':
    main()

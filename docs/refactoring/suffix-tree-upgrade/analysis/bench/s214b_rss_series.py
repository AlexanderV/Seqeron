#!/usr/bin/env python3
"""S2.14b: the time series of a running build (managed code of the measurement, a script, no change to the process): every <interval> seconds it reads /proc/<pid>/status (RssAnon, RssFile, Threads)
and classifies the anonymous resident pages of /proc/<pid>/smaps: [heap] (the brk heap of the C library), glibc thread-arena heaps (a 64 MiB aligned region split into an rw part and a ---p part),
anonymous mappings of 33 MiB and more, smaller anonymous mappings (the managed heap and the mmap'ed blocks below that size; neighbours merge into one mapping), and file-backed private pages.
Every <detail_every> seconds the anonymous mappings of 1 MiB and more are written to <detail_file>, one line each, to tell the blocks of a phase from the retained heap.
Usage: s214b_rss_series.py <pid> <out.tsv> [interval_s] [detail_every_s] [detail_file]
The driver run_s214b_series.sh starts a Bench build and this poller together."""
import os, sys, time, re

pid = int(sys.argv[1]); out = sys.argv[2]
iv = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
detail_every = float(sys.argv[4]) if len(sys.argv) > 4 else 0
detail_file = sys.argv[5] if len(sys.argv) > 5 else None
MB = 1024 * 1024
hdr = re.compile(r'^([0-9a-f]+)-([0-9a-f]+) (\S+) ([0-9a-f]+) (\S+) (\d+)\s*(.*)$')

def status():
    a = f = th = 0
    with open(f'/proc/{pid}/status') as fh:
        for l in fh:
            if l.startswith('RssAnon:'): a = int(l.split()[1])
            elif l.startswith('RssFile:'): f = int(l.split()[1])
            elif l.startswith('Threads:'): th = int(l.split()[1])
    return a, f, th

def smaps():
    maps = []
    cur = None
    with open(f'/proc/{pid}/smaps') as fh:
        for l in fh:
            m = hdr.match(l)
            if m:
                cur = {'s': int(m.group(1), 16), 'e': int(m.group(2), 16), 'perm': m.group(3), 'name': m.group(7).strip(), 'rss': 0, 'anon': 0}
                maps.append(cur)
            elif cur is not None:
                if l.startswith('Rss:'): cur['rss'] = int(l.split()[1])
                elif l.startswith('Anonymous:'): cur['anon'] = int(l.split()[1])
    return maps

def classify(maps):
    c = dict(heap=0, arena=0, big=0, small=0, filep=0)
    n = dict(heap=0, arena=0, big=0, small=0, filep=0)
    arena_regions = []
    for i, m in enumerate(maps):
        if m['anon'] == 0: continue
        size = m['e'] - m['s']
        if m['name'] == '[heap]': k = 'heap'
        elif m['name'] == '' :
            # glibc non-main arena heap: starts 64 MiB aligned, rw-p part followed by ---p part that ends on the 64 MiB boundary
            nxt = maps[i + 1] if i + 1 < len(maps) else None
            aligned = (m['s'] % (64 * MB)) == 0
            if aligned and m['perm'] == 'rw-p' and ((m['e'] % (64 * MB)) == 0 or (nxt is not None and nxt['perm'] == '---p' and nxt['s'] == m['e'] and nxt['e'] % (64 * MB) == 0)):
                k = 'arena'
                arena_regions.append((m['s'], size // 1024, m['anon']))
            elif size >= 33 * MB: k = 'big'
            else: k = 'small'
        else: k = 'filep'
        c[k] += m['anon']; n[k] += 1
    return c, n, arena_regions

t0 = time.time()
with open(out, 'w') as fo:
    fo.write('t_s\trssanon_mb\trssfile_mb\tthreads\theap_mb\tarena_mb\tn_arena\tbig_mb\tn_big\tsmall_mb\tn_small\tfile_anon_mb\n')
    nextdetail = detail_every
    while True:
        try:
            a, f, th = status()
            maps = smaps()
        except (FileNotFoundError, ProcessLookupError):
            break
        c, n, ar = classify(maps)
        t = time.time() - t0
        fo.write('%.1f\t%.1f\t%.1f\t%d\t%.1f\t%.1f\t%d\t%.1f\t%d\t%.1f\t%d\t%.1f\n' % (t, a / 1024, f / 1024, th, c['heap'] / 1024, c['arena'] / 1024, n['arena'], c['big'] / 1024, n['big'], c['small'] / 1024, n['small'], c['filep'] / 1024))
        fo.flush()
        if detail_file and detail_every and t >= nextdetail:
            nextdetail = t + detail_every
            with open(detail_file, 'a') as fd:
                fd.write('## t=%.1f rssanon=%.1f MB\n' % (t, a / 1024))
                for m in maps:
                    if m['anon'] >= 1024:
                        fd.write('%x-%x %s %d KB size, anon %d KB %s\n' % (m['s'], m['e'], m['perm'], (m['e'] - m['s']) // 1024, m['anon'], m['name']))
        time.sleep(iv)

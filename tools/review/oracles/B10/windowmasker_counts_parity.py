#!/usr/bin/env python3
"""R4-WP4 (A21-2 remainder, A21-31): parity of the WindowMasker counts pipeline (GenerateWindowMaskerCounts,
ParseWindowMaskerCounts / ConvertWindowMaskerCounts, FindRepetitiveRegions(counts: ...)) with the installed NCBI
windowmasker binary (BLAST+ 2.12.0, /usr/bin/windowmasker; run as an oracle, no third-party source is built or run).

  windowmasker -mk_counts -in g.fa -out c.<fmt> -sformat <fmt> [-unit U] [-genome_size N] [-t_low L] [-t_high H] [-smem S] [-meta M] [-checkdup T]
  windowmasker -convert   -in c.<fmt> -out d.<fmt2> -sformat <fmt2> [-smem S]
  windowmasker -ustat c.ascii -in q.fa -out q.int [-window W] [-t_thres T] [-t_extend E] [-t_low L] [-t_high H] [-set_t_low a] [-set_t_high b]

Usage: windowmasker_counts_parity.py <harness.dll> <out.jsonl> [workdir]
  (the harness is a console project built from windowmasker_counts_harness.cs.txt). Verifies our files are byte-identical to the
  binary's for gen / convert, our reader reads every format back to the same (unit, count) set, and our masking equals the
  binary's intervals; writes the locked cases (counts records + mask records) used by the unit tests.
"""
import hashlib, json, os, random, subprocess, sys, tempfile

def rnd_seq(rnd, n): return ''.join(rnd.choice('ACGT') for _ in range(n))

def mutate(rnd, s, p=0.04): return ''.join(rnd.choice('ACGT') if rnd.random() < p else c for c in s)

def corpus(seed):
    rnd = random.Random(seed)
    fams = [rnd_seq(rnd, rnd.randint(120, 260)) for _ in range(3)]
    micro = ['CA', 'AAT', 'GGC', 'ACGT']
    def build(n, lo, hi):
        out = []
        for i in range(n):
            parts = [rnd_seq(rnd, rnd.randint(lo, hi))]
            for _ in range(rnd.randint(0, 3)):
                parts += [mutate(rnd, rnd.choice(fams)), rnd_seq(rnd, rnd.randint(40, 200))]
            if rnd.random() < 0.3:
                parts += [rnd.choice(micro) * rnd.randint(8, 30), rnd_seq(rnd, 60)]
            s = ''.join(parts)
            if rnd.random() < 0.2:                      # ambiguity codes / lower case
                p = rnd.randint(0, len(s) - 10)
                s = s[:p] + 'N' + s[p + 1:p + 3].lower() + 'R' + s[p + 4:]
            out.append((f's{i}', s))
        return out
    return build(4, 400, 900), build(8, 300, 700)

def write_fa(path, seqs):
    with open(path, 'w') as f:
        for n, s in seqs:
            f.write('>%s\n' % n)
            for j in range(0, len(s), 70): f.write(s[j:j + 70] + '\n')

def read_int(path):
    res, cur = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'): cur = line[1:].split()[0]
        elif ' - ' in line:
            a, b = line.split(' - '); res.append([cur, int(a), int(b)])
    return res

def run(cmd): return subprocess.run(cmd, capture_output=True)

def main():
    dll, out_path = sys.argv[1], sys.argv[2]
    work = sys.argv[3] if len(sys.argv) > 3 else tempfile.mkdtemp()
    os.makedirs(work, exist_ok=True)
    H = lambda *a: subprocess.run(['dotnet', dll] + [str(x) for x in a], check=True)
    plans = [  # (seed, unit, genome_size, t_low, t_high, smem, meta, checkdup)
        (11, 6, 0, 0, 0, 512, '', False), (12, 7, 0, 0, 0, 512, 'demo genome', True), (13, 8, 0, 0, 0, 512, '', False),
        (14, 5, 0, 0, 0, 512, '', False), (15, 0, 0, 0, 0, 512, '', False), (16, 0, 20000000, 0, 0, 512, '', False),
        (17, 7, 0, 3, 0, 512, '', False), (18, 7, 0, 0, 40, 512, '', False), (19, 7, 0, 3, 40, 512, '', False),
        (20, 6, 0, 0, 0, 1, '', False), (21, 8, 0, 0, 0, 2, '', False), (22, 9, 0, 0, 0, 512, '', False),
        (23, 4, 0, 0, 0, 512, '', False), (24, 10, 0, 0, 0, 16, '', False),
    ]
    out, counts_ok, mask_total, mask_same, mask_skipped = [], 0, 0, 0, 0
    for seed, unit, gsz, tl, th, smem, meta, cdup in plans:
        genome, queries = corpus(seed)
        g, q = (os.path.join(work, f'{seed}_{x}.fa') for x in 'gq')
        write_fa(g, genome); write_fa(q, queries)
        opts = ['-unit', str(unit)] if unit else []
        if gsz: opts += ['-genome_size', str(gsz)]
        if tl: opts += ['-t_low', str(tl)]
        if th: opts += ['-t_high', str(th)]
        if meta: opts += ['-meta', meta]
        if cdup: opts += ['-checkdup', 'true']
        files = {}
        for fmt in ('ascii', 'binary', 'oascii', 'obinary'):
            p = os.path.join(work, f'{seed}.{fmt}')
            r = run(['windowmasker', '-mk_counts', '-in', g, '-out', p, '-sformat', fmt, '-smem', str(smem)] + opts)
            assert r.returncode == 0, r.stderr[-300:]
            files[fmt] = p
        H('gen', g, unit, gsz, tl, th, smem, os.path.join(work, f'{seed}_ours'), meta)
        sha, same = {}, True
        for fmt in files:
            a, b = open(files[fmt], 'rb').read(), open(os.path.join(work, f'{seed}_ours.{fmt}'), 'rb').read()
            sha[fmt] = hashlib.sha256(a).hexdigest(); same &= (a == b)
        hdr = [l for l in open(files['ascii']) if l.startswith('##parameters')][0].split()
        asc = open(files['ascii']).read().split('\n')
        params = {l.split()[0][1:]: int(l.split()[1]) for l in asc if l.startswith('>t_')}
        unit_eff = int(hdr[0].split('unit=')[1])
        # convert + reader parity (binary -convert from ascii to every format; ours reads every format)
        conv = {}
        for fmt in ('binary', 'oascii', 'obinary', 'ascii'):
            cp, op = os.path.join(work, f'{seed}.conv.{fmt}'), os.path.join(work, f'{seed}.ours.conv.{fmt}')
            src = files['obinary'] if fmt == 'ascii' else files['ascii']
            r = run(['windowmasker', '-convert', '-in', src, '-out', cp, '-sformat', fmt, '-smem', str(smem)])
            if r.returncode != 0: conv[fmt] = 'binary-failed'; continue
            H('convert', src, fmt, smem, op)
            conv[fmt] = open(cp, 'rb').read() == open(op, 'rb').read()
        entries = {}
        for fmt, p in files.items():
            js = os.path.join(work, f'{seed}.dump.{fmt}')
            H('dump', p, js)
            d = json.load(open(js)); entries[fmt] = (d['unit'], d['tLow'], d['tExtend'], d['tThreshold'], d['tHigh'], tuple(map(tuple, d['entries'])))
        readers_ok = len(set(entries.values())) == 1 and entries['ascii'][0] == unit_eff and entries['ascii'][4] == params['t_high']
        counts_ok += int(same and readers_ok)
        print(f'seed {seed}: unit {unit_eff} header {hdr[1:]} files byte-identical {same} readers agree {readers_ok} convert {conv}')
        rec = dict(type='counts', id=seed, unit=unit, genomeSize=gsz, tLow=tl, tHigh=th, smem=smem, meta=meta, checkdup=cdup,
                   genome=genome, queries=queries, sha256=sha, unitEffective=unit_eff,
                   params=dict(tLow=params['t_low'], tExtend=params['t_extend'], tThreshold=params['t_threshold'], tHigh=params['t_high']))
        out.append(rec)
        # masking: binary -ustat vs ours (several readers)
        rnd = random.Random(seed * 7)
        for case in range(10):
            o = {}
            if rnd.random() < 0.6: o['window'] = unit_eff + rnd.choice([0, 1, 2, 4, 8, 16])
            if rnd.random() < 0.6: o['tThres'] = rnd.choice([params['t_threshold'] - 3, params['t_threshold'], params['t_threshold'] + 5, 10, 20, 40])
            if rnd.random() < 0.5: o['tExtend'] = rnd.choice([params['t_extend'], params['t_extend'] - 2, 5, 8, 12])
            if rnd.random() < 0.3: o['tLow'] = rnd.choice([2, params['t_low'], params['t_low'] + 4])
            if rnd.random() < 0.3: o['tHigh'] = rnd.choice([params['t_high'] - 2, params['t_high'] + 10, 30, 60])
            if rnd.random() < 0.3: o['setLow'] = rnd.choice([1, 3, 6])
            if rnd.random() < 0.3: o['setHigh'] = rnd.choice([20, 35, 60])
            for k in ('tThres', 'tExtend', 'tLow', 'tHigh', 'setLow', 'setHigh'):
                if k in o: o[k] = max(1, o[k])
            if 'tExtend' in o and o['tExtend'] > o.get('tThres', params['t_threshold']): o['tExtend'] = o.get('tThres', params['t_threshold'])
            cli = ['-window', 'window', '-t_thres', 'tThres', '-t_extend', 'tExtend', '-t_low', 'tLow', '-t_high', 'tHigh', '-set_t_low', 'setLow', '-set_t_high', 'setHigh']
            args = []
            for flag, key in zip(cli[0::2], cli[1::2]):
                if key in o: args += [flag, str(o[key])]
            expected, res, bad, exp_diff, exp_ob = None, [], False, [], None
            for fmt in ('ascii', 'binary', 'oascii', 'obinary'):
                oi = os.path.join(work, f'{seed}.{case}.{fmt}.int')
                r = run(['windowmasker', '-ustat', files[fmt], '-in', q, '-out', oi] + args)
                if r.returncode != 0: bad = True; break
                exp_f = read_int(oi)
                if expected is None: expected = exp_f
                if fmt == 'obinary': exp_ob = exp_f
                js = os.path.join(work, f'{seed}.{case}.{fmt}.json')
                H('mask', q, files[fmt], o.get('window', 0), o.get('tThres', 0), o.get('tExtend', 0), o.get('tLow', 0), o.get('tHigh', 0), o.get('setLow', 0), o.get('setHigh', 0), js)
                ours = [[a, int(b), int(c)] for a, b, c in json.load(open(js))['regions']]
                res.append(ours == exp_f)
                if exp_f != expected: exp_diff.append(fmt)
            if bad: mask_skipped += 1; continue
            mask_total += 1; mask_same += int(all(res))
            if not all(res): print('  MISMATCH', seed, case, o, res, len(expected))
            if exp_diff: print('   (binary reader differs by format:', exp_diff, ')')
            out.append(dict(type='mask', counts=seed, options=o, intervals=expected, intervalsObinary=exp_ob))
    with open(out_path, 'w') as f:
        for r in out: f.write(json.dumps(r) + '\n')
    print(f'counts corpora fully identical {counts_ok}/{len(plans)}; mask cases identical {mask_same}/{mask_total} (binary refused {mask_skipped}); intervals total {sum(len(r["intervals"]) for r in out if r["type"]=="mask")}')

main()

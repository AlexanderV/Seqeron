import random, subprocess, os, gzip, json, sys
random.seed(11)
OUT = 'bdg'
methods = ['ppois','qpois','subtract','logFE','FE','logLR','slogLR','max']

def track(chroms, nseg, vmax, zero_ok, integer, start_gap=False):
    rows = []
    for ch in chroms:
        pos = random.choice([0, 0, 30]) if start_gap else 0
        for i in range(nseg):
            ln = random.randint(5, 60)
            if integer:
                v = random.randint(0 if zero_ok else 1, vmax)
            else:
                v = round(random.uniform(0 if zero_ok else 0.2, vmax), 4)
            rows.append((ch, pos, pos+ln, v)); pos += ln
    return rows

def write(path, rows, header=False):
    with open(path, 'w') as f:
        if header: f.write('track type=bedGraph name="x"\n# c\n')
        for r in rows: f.write('%s\t%d\t%d\t%s\n' % r)

cases = []
def case(name, t, c, pc, sf, ms, header=False):
    cases.append((name, t, c, pc, sf, ms, header))

# float-valued, no zeros: every method
t = track(['chr1','chr2'], 40, 12.0, False, False)
c = track(['chr1','chr2'], 33, 9.0, False, False)
case('float_pc0', t, c, 0.0, 1.0, methods)
case('float_pc1', t, c, 1.0, 1.0, methods, True)
case('float_pc05_sf', t, c, 0.5, 0.5, methods)
# integer pileups with zeros, pseudocount 1
t = track(['chr1','chrX','chr10'], 50, 25, True, True)
c = track(['chr1','chrX','chrZ'], 44, 10, True, True)
case('int_zero_pc1', t, c, 1.0, 1.0, methods)
# start gap on first row, identical neighbours
t = track(['chr1'], 30, 3, False, True, True)
c = track(['chr1'], 30, 3, False, True, True)
case('start_gap_dup', t, c, 1.0, 1.0, methods)
# large values: p-values large
t = track(['chr1'], 20, 400, False, True)
c = track(['chr1'], 20, 6, False, False)
case('large_counts', t, c, 1.0, 1.0, ['ppois','qpois','logLR','slogLR','logFE'])
# zero control without pseudocount for non-poisson methods
t = track(['chr1'], 25, 8, True, True)
c = track(['chr1'], 25, 8, True, True)
case('zero_pc0_nonpoisson', t, c, 0.0, 1.0, ['subtract','max'])

res = []
for (name, t, c, pc, sf, ms, header) in cases:
    d = os.path.join(OUT, name); os.makedirs(d, exist_ok=True)
    write(d+'/t.bdg', t, header); write(d+'/c.bdg', c)
    outs = {}
    for m in ms:
        o = d+'/o_%s.bdg' % m
        r = subprocess.run(['macs3','bdgcmp','-t',d+'/t.bdg','-c',d+'/c.bdg','-m',m,'-p',str(pc),'-S',str(sf),'-o',o], capture_output=True, text=True)
        if r.returncode != 0:
            print('FAIL', name, m, r.stderr[-300:]); continue
        outs[m] = open(o).read()
    res.append({'name': name, 'pseudocount': pc, 'scale': sf, 'treatment': open(d+'/t.bdg').read(), 'control': open(d+'/c.bdg').read(), 'outputs': outs})
with gzip.open('bdgcmp.jsonl.gz','wt') as f:
    for r in res: f.write(json.dumps(r)+'\n')
print(len(res))

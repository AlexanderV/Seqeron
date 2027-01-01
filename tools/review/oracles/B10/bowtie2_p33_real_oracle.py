#!/usr/bin/env python3
"""Real-binary oracle for B10 P33 (bowtie2 2.5.2, apt): RedundantAlns after a soft clip, StackedAln::leftAlign, one redAnchor_ per pair, -D 0 / -R 0, the mate loop after
doneConcordant, per-pair effort counters, mate streaks, the opposite mate's tightened minimum score.  Every row is one read or pair run alone (its random stream depends on
the read only).  The cases are drawn from random generators (local and tandem-repeat single reads; tandem-repeat pairs; the option-sampling pairs of the B10 audit)
among those on which the library of 1b58df9f5 differed.
Row: name, ref, args, read, qual, rname[, read2, qual2, rname2], recs = "FLAG POS MAPQ CIGAR AS XS MD TLEN PNEXT XO" of the aligned records in output order.
Usage: python3 -I bowtie2_p33_real_oracle.py <work dir> <out.jsonl.gz>"""
import gzip, json, os, random, subprocess, sys

work, outp = sys.argv[1], sys.argv[2]
COMP = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s[::-1].translate(COMP)
R = lambda rng, n: ''.join(rng.choice('ACGT') for _ in range(n))

SINGLE = [(4, '--local --ma 3 -a', 'Q208'), (1, '--local --ma 3 -a', 'Q251'), (4, '--local --ma 3 -a', 'Q233'), (2, '--local --ma 3 -a', 'Q24'), (2, '--local --ma 3 -a', 'Q38'), (4, '--local --ma 3 -k 5', 'Q253'), (1, '--local --ma 3 -k 5', 'Q255'), (2, '--local --ma 3 -k 5', 'Q204'), (2, '--local --ma 3 -k 5', 'Q22'), (4, '--local --ma 3 -k 5', 'Q10'), (2, '--local --ma 4 -a', 'Q148'), (4, '--local --ma 4 -a', 'Q210'), (4, '--local --ma 4 -a', 'Q208'), (4, '--local --ma 4 -a', 'Q184'), (2, '--local --ma 4 -a', 'Q118'), (4, '--local --ma 4 -k 20 --rdg 2,1 --rfg 2,1 --dpad 30', 'Q269'), (4, '--local --ma 4 -k 20 --rdg 2,1 --rfg 2,1 --dpad 30', 'Q233'), (1, '--local --ma 4 -k 20 --rdg 2,1 --rfg 2,1 --dpad 30', 'Q117'), (2, '--local --ma 4 -k 20 --rdg 2,1 --rfg 2,1 --dpad 30', 'Q92'), (2, '--local --ma 4 -k 20 --rdg 2,1 --rfg 2,1 --dpad 30', 'Q224'), (1, '--local --ma 4 -k 5', 'Q298'), (2, '--local --ma 4 -k 5', 'Q22'), (2, '--local --ma 4 -k 5', 'Q0'), (1, '--local --ma 4 -k 5', 'Q38'), (2, '--local --ma 4 -k 5', 'Q50'), (4, '--local --ma 5 -a', 'Q130'), (4, '--local --ma 5 -a', 'Q253'), (4, '--local --ma 5 -a', 'Q227'), (4, '--local --ma 5 -a', 'Q210'), (2, '--local --ma 5 -a', 'Q132'), (2, '--local --ma 5 -k 5', 'Q43'), (2, '--local --ma 5 -k 5', 'Q45'), (2, '--local --ma 5 -k 5', 'Q38'), (1, '--local --ma 5 -k 5', 'Q38'), (2, '--local --ma 5 -k 5', 'Q132'), (2, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'Q43'), (4, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'Q253'), (2, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'Q38'), (1, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'Q181'), (1, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'Q140'), (4, '--local -a --rdg 2,1 --rfg 2,1', 'Q233'), (2, '--local -a --rdg 2,1 --rfg 2,1', 'Q252'), (1, '--local -a --rdg 2,1 --rfg 2,1', 'Q181'), (4, '--local -a --rdg 2,1 --rfg 2,1', 'Q184'), (2, '--local -a --rdg 2,1 --rfg 2,1', 'Q101')]
PAIRS = [(3, '--rdg 2,1 --rfg 2,1', 'P113'), (5, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P89'), (4, '--local', 'P88'), (4, '--local --ma 4 -a', 'P67'), (1, '--local', 'P18'), (4, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P20'), (5, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P111'), (4, '--local --ma 4 -a', 'P48'), (5, '--rdg 2,1 --rfg 2,1', 'P37'), (4, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P61'), (4, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P52'), (3, '--local', 'P113'), (2, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P93'), (1, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P104'), (4, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P48'), (5, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P113'), (6, '--local --ma 4 -a', 'P2'), (2, '--local --ma 4 -a', 'P0'), (5, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P22'), (1, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P149'), (5, '--rdg 2,1 --rfg 2,1', 'P134'), (2, '-k 10', 'P64'), (6, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P82'), (1, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P55'), (3, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P77'), (2, '--rdg 2,1 --rfg 2,1', 'P59'), (5, '--rdg 2,1 --rfg 2,1', 'P141'), (2, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P63'), (6, '--local -k 5', 'P82'), (3, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P74'), (3, '--rdg 2,1 --rfg 2,1', 'P18'), (6, '--rdg 2,1 --rfg 2,1', 'P144'), (6, '--rdg 2,1 --rfg 2,1', 'P79'), (2, '--local -a --gbar 1 --rdg 1,1 --rfg 1,1', 'P32'), (2, '--rdg 2,1 --rfg 2,1', 'P107'), (4, '--local --ma 4 -a', 'P103')]
# F6210-F6212: pairs that still differed after F6201-F6212
PAIRS += [(1, '--rdg 2,1 --rfg 2,1', 'P74'), (3, '--rdg 2,1 --rfg 2,1', 'P13'), (4, '--rdg 2,1 --rfg 2,1', 'P88'), (5, '--local', 'P61'),
          (5, '--rdg 2,1 --rfg 2,1', 'P61'), (5, '--rdg 2,1 --rfg 2,1', 'P81'), (11, '-a --rdg 1,1 --rfg 1,1 --gbar 1', 'P84')]
AUDIT = [('p', 1090, 4), ('p', 1090, 14), ('p', 1090, 18), ('p', 1097, 2), ('p', 1103, 9), ('p', 1103, 13), ('p', 1131, 15), ('p', 1154, 18), ('p', 1171, 15), ('p', 1175, 8), ('p', 1175, 19), ('p', 1175, 23), ('p', 1185, 20), ('p', 1245, 7), ('p', 1249, 0), ('p', 1249, 5), ('p', 1249, 8), ('p', 1249, 10), ('p', 1252, 7), ('p', 1252, 18), ('p', 1288, 22), ('p', 1392, 17), ('k', 1090, 4), ('k', 1090, 14), ('k', 1090, 18), ('k', 1103, 9), ('k', 1103, 13), ('k', 1131, 15), ('k', 1154, 18), ('k', 1175, 8), ('k', 1175, 19), ('k', 1175, 23), ('k', 1185, 20), ('k', 1245, 7), ('k', 1252, 7), ('k', 1252, 18), ('k', 1373, 20), ('k', 1392, 17)]
AUDIT += [('p', 1371, 4)]


def rnd(r,n): return ''.join(r.choice('ACGT') for _ in range(n))
C=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s[::-1].translate(C)
def mut(r,s,mm,ind):
    s=list(s)
    for _ in range(mm):
        i=r.randrange(len(s)); s[i]=r.choice('ACGTN')
    for _ in range(ind):
        i=r.randrange(1,len(s)-1)
        if r.random()<.5: del s[i:i+r.randint(1,3)]
        else: s[i:i]=rnd(r,r.randint(1,3))
    return ''.join(s)

def audit_mut(rng,s,rate):
    o=[]
    for c in s:
        x=rng.random()
        if x<rate: o.append(rng.choice('ACGT'))
        elif x<rate*1.2: pass
        elif x<rate*1.4: o.append(c+R(rng,rng.randint(1,3)))
        elif x<rate*1.45: o.append('N')
        else: o.append(c)
    return ''.join(o) or 'A'

def single_case(seed):
    r=random.Random(seed)
    parts=[]
    for i in range(40):
        parts.append(rnd(r,r.randint(5,60)))
        u=rnd(r,r.choice([1,2,2,3,4,6,11]))
        n=r.randint(10,120)
        t=(u*(n//len(u)+1))[:n]
        parts.append(mut(r,t,r.choice([0,0,1,3]),r.choice([0,0,1,2])).replace('N','A'))
    parts.append('AC'*60); parts.append('A'*80)
    ref=''.join(parts)
    reads=[]
    for i in range(300):
        L=r.choice([8,12,18,22,25,33,50,75,120,200])
        st=r.randrange(0,len(ref)-L-5); s=ref[st:st+L]
        s=mut(r,s,r.choice([0,0,1,2,4,8]),r.choice([0,0,1,2]))
        if r.random()<.1: s=rnd(r,L//2)+s[L//2:]
        if r.random()<.5: s=rc(s)
        q=''.join(chr(33+r.choice([2,10,20,30,40])) for _ in s)
        reads.append((f'Q{i}',s,q))
    return ref, {n: (s, q) for n, s, q in reads}


def pair_case(seed):
    r=random.Random(seed)
    parts=[]
    for i in range(40):
        parts.append(rnd(r,r.randint(20,200)))
        u=rnd(r,r.choice([1,2,3,6,11,30,60]))
        n=r.randint(20,150)
        t=(u*(n//len(u)+1))[:n]
        parts.append(mut(r,t,r.choice([0,0,1,3]),r.choice([0,0,1,2])).replace('N','A'))
    ref=''.join(parts)
    reads=[]
    for i in range(150):
        F=r.randint(80,420); st=r.randrange(0,len(ref)-F-5); frag=ref[st:st+F]
        L1=r.choice([33,50,75,120]); L2=r.choice([33,50,75,120])
        L1=min(L1,F); L2=min(L2,F)
        a=mut(r,frag[:L1],r.choice([0,0,1,2,4]),r.choice([0,0,1,2])); b=mut(r,rc(frag[-L2:]),r.choice([0,0,1,2,4]),r.choice([0,0,1,2]))
        if r.random()<.08: b=rnd(r,L2)
        if r.random()<.5: a,b=b,a
        q=lambda s:''.join(chr(33+r.choice([2,10,20,30,40])) for _ in s)
        reads.append((f'P{i}',a,q(a),b,q(b)))
    return ref, {x[0]: x[1:] for x in reads}


def audit_case(s, km):
    rng=random.Random(s)
    unit=R(rng,rng.choice((40,150,400)))
    G=R(rng,rng.randint(300,1500))
    for _ in range(rng.choice((0,1,2,4))):
        G+=audit_mut(rng,unit,rng.choice((0,0.01,0.05)))+R(rng,rng.randint(0,500))
    if rng.random()<.15: p=rng.randrange(len(G));G=G[:p]+'N'*rng.randint(1,60)+G[p:]
    if rng.random()<.15: G+=rng.choice(('A','AT','ACG'))*rng.randint(20,80)+R(rng,200)
    rl=rng.choice((20,36,50,75,100,150,250))
    local=rng.random()<.4
    o={};cmd=[]
    def flag(p,name,sw,val=None,always=False):
        if always or rng.random()<p:
            o[name]=val if val is not None else True;cmd.extend([sw] if val is None else [sw,str(val)])
    flag(.25,'minFragment','-I',rng.choice((100,200,300)));flag(.3,'maxFragment','-X',rng.choice((200,300,800,2000)))
    if o.get('minFragment',0)>o.get('maxFragment',500): del o['minFragment'];i=cmd.index('-I');del cmd[i:i+2]
    ori=rng.choice(('fr','fr','fr','rf','ff','rr'))
    if ori!='rr': o['orientation']=ori;cmd.append('--'+ori)
    else: o['orientation']='fr';cmd.append('--fr');ori='fr'
    flag(.2,'dovetail','--dovetail')
    if rng.random()<.15:o['contain']=False;cmd.append('--no-contain')
    if rng.random()<.15:o['overlap']=False;cmd.append('--no-overlap')
    if rng.random()<.12:o['mixed']=False;cmd.append('--no-mixed')
    if rng.random()<.12:o['discordant']=False;cmd.append('--no-discordant')
    flag(.08,'seedLength','-L',rng.choice((10,16,28)));flag(.08,'failStreak','-D',rng.choice((1,3,40)));flag(.08,'reseeds','-R',rng.choice((1,1,5)))
    flag(.08,'seedMismatches','-N',1);flag(.1,'globalSeed','--seed',rng.randint(1,10**6))
    flag(.08,'ignoreQuals','--ignore-quals')
    if rng.random()<.08:o['noForward']=True;cmd.append('--nofw')
    elif rng.random()<.08:o['noReverse']=True;cmd.append('--norc')
    preset=None
    if rng.random()<.2:
        preset=rng.choice(('very-fast','fast','sensitive','very-sensitive'))+('-local' if local else '');o['preset']=preset;cmd.append('--'+preset)
    if local: o['placementMode']='local';cmd.append('--local')
    if km:
        kr=random.Random(s*7919+1)
        if kr.random()<.5: cmd.append('-a')
        else: cmd+=['-k',str(kr.choice((1,2,5,20)))]
    pairs=[]
    for i in range(25):
        ins=max(10,int(rng.gauss(rng.choice((150,300,450,600)),40)))
        p=rng.randrange(max(1,len(G)-10));f=G[p:p+ins]
        if len(f)<5: f=R(rng,50)
        r1=f[:rl];r2=f[-rl:]
        if rng.random()<.5: r1,r2=rc(r2),rc(r1); swapped=True
        if ori=='fr': r2=rc(r2)
        elif ori=='rf': r1=rc(r1)
        rate=rng.choice((0,0,0.01,0.03,0.08))
        r1=audit_mut(rng,r1,rate);r2=audit_mut(rng,r2,rng.choice((0,0.01,0.05,0.2)))
        if rng.random()<.04: r2=R(rng,rl)
        if rng.random()<.04: r1=R(rng,rng.randint(1,30))+r1[:rl//2]
        q1=''.join(chr(33+rng.choice((2,10,20,30,40))) for _ in r1);q2='I'*len(r2)
        pairs.append((r1,r2,q1,q2))
    return G, cmd, pairs


def run(name, ref, args, reads):
    os.makedirs(work, exist_ok=True)
    open(f'{work}/g.fa', 'w').write('>g\n' + ref + '\n')
    subprocess.run(['bowtie2-build', '-q', f'{work}/g.fa', f'{work}/g'], check=True, capture_output=True)
    for k, (rname, seq, qual) in enumerate(reads):
        open(f'{work}/{k}.fq', 'w').write(f'@{rname}\n{seq}\n+\n{qual}\n')
    inputs = ['-U', f'{work}/0.fq'] if len(reads) == 1 else ['-1', f'{work}/0.fq', '-2', f'{work}/1.fq']
    out = subprocess.run(['bowtie2', '-p', '1', '--no-hd', '-x', f'{work}/g', *args, *inputs], check=True, capture_output=True, text=True).stdout
    recs = []
    for f in (line.split('\t') for line in out.splitlines()):
        if int(f[1]) & 4:
            continue
        t = dict(x.split(':', 2)[::2] for x in f[11:])
        recs.append(f"{f[1]} {f[3]} {f[4]} {f[5]} {t.get('AS')} {t.get('XS', '')} {t.get('MD')} {f[8]} {f[7]} {t.get('XO')}")
    row = dict(name=name, ref=ref, args=args, rname=reads[0][0], read=reads[0][1], qual=reads[0][2], recs=recs)
    if len(reads) == 2:
        row.update(rname2=reads[1][0], read2=reads[1][1], qual2=reads[1][2])
    return row


def main():
    rows = []
    # the reported repros
    ref = 'AC' * 26 + 'A' * 9
    read = 'GT' * 31 + 'GA' + 'GT' * 17 + 'TCCCGTAATACTAC'
    for i, extra in enumerate((['-a'], ['-k', '30'], [])):
        rows.append(run(f'clip_redundancy_{i}', ref, ['--local', '--ma', '5', *extra], [('Q15', read, 'I' * len(read))]))
    rng = random.Random(1)
    g = R(rng, 2000)
    mate = g[500:550]
    for i, extra in enumerate((['--ff'], ['--ff', '-I', '100'], ['--fr'], ['--fr', '-I', '100'], ['--rf', '-I', '100'])):
        rows.append(run(f'identical_mates_{i}', g, extra, [('p', mate, 'I' * 50), ('p', mate, 'I' * 50)]))
    # -D 0 / -R 0 on a diverged repeat family
    rng = random.Random(3)
    unit = R(rng, 150)
    g = ''.join(R(rng, 50) + ''.join(c if rng.random() > .03 else rng.choice('ACGT') for c in unit) for _ in range(40))
    picks = []
    for _ in range(12):
        n = rng.choice([36, 50, 75, 100])
        p = rng.randrange(len(g) - n)
        picks.append(''.join(c if rng.random() > .06 else rng.choice('ACGT') for c in g[p:p + n]))
    for a, extra in enumerate((['-R', '0'], ['-R', '1'], ['-D', '0'], ['--very-fast', '-D', '0'], ['--very-fast'], ['--local', '-R', '0'])):
        for i, s in enumerate(picks):
            rows.append(run(f'effort_{a}_{i}', g, extra, [(f'E{i}', s, 'I' * len(s))]))
    for a, extra in enumerate((['-R', '0'], ['-D', '0'])):
        for i in range(6):
            p = i * 900 + 100
            rows.append(run(f'effort_pair_{a}_{i}', g, extra, [(f'F{i}', g[p:p + 60], 'I' * 60), (f'F{i}', rc(g[p + 150:p + 210]), 'I' * 60)]))
    # -N 1: an exact seed hit whose only occurrence ends the joined text is lost (searchSeedBi; trailing Ns are not part of the joined text)
    rng = random.Random(33)
    for t in range(6):
        g = R(rng, 250) + ('NNNN' if t % 3 == 2 else '')
        core = g.rstrip('N')
        if t % 3 == 1:
            g = core = R(rng, 60) + core[-60:][:-1] + ('A' if core[-1] != 'A' else 'C') + core  # the last 59 bases occur twice
        tail = core[-rng.choice([22, 30, 50]):]
        for a, extra in enumerate((['-N', '1'], ['-N', '1', '-k', '3'], ['-N', '1', '-a'], ['-N', '1', '--local', '-k', '5'], ['-k', '3'])):
            for b, seq in enumerate((tail, rc(tail), core[:len(tail)])):
                rows.append(run(f'text_end_{t}_{a}_{b}', g, extra, [('T', seq, 'I' * len(seq))]))
        rows.append(run(f'text_end_pair_{t}', g, ['-N', '1', '-k', '5'], [('T', core[-150:-100], 'I' * 50), ('T', rc(tail), 'I' * len(tail))]))
    cache = {}
    for seed, key, name in SINGLE:
        if ('s', seed) not in cache:
            cache['s', seed] = single_case(seed)
        ref, reads = cache['s', seed]
        rows.append(run(f'local_{seed}_{name}_{len(rows)}', ref, key.split(), [(name, *reads[name])]))
    for seed, key, name in PAIRS:
        if ('p', seed) not in cache:
            cache['p', seed] = pair_case(seed)
        ref, reads = cache['p', seed]
        a, qa, b, qb = reads[name]
        rows.append(run(f'tandem_{seed}_{name}_{len(rows)}', ref, key.split(), [(name, a, qa), (name, b, qb)]))
    for mode, seed, i in AUDIT:
        if (mode, seed) not in cache:
            cache[mode, seed] = audit_case(seed, mode == 'k')
        ref, cmd, pairs = cache[mode, seed]
        r1, r2, q1, q2 = pairs[i]
        rows.append(run(f'audit_{mode}_{seed}_{i}', ref, cmd, [(f'r{i}/1', r1, q1), (f'r{i}/2', r2, q2)]))
    with gzip.GzipFile(outp, 'wb', mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row, separators=(',', ':')) + '\n').encode())
    print(len(rows), sum(len(r['recs']) for r in rows))


main()

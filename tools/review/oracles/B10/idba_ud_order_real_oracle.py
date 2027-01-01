#!/usr/bin/env python3
"""Corpus of real idba_ud runs (apt idba 1.1.3-8, --num_threads 1): contig.fa and every scaffold*.fa exactly, i.e. record order and strand.

Two generators: `plain` (random genomes with repeats and SNP haplotypes, libraries, long reads, all options) and `stress`
(circular genomes, inverted / tandem repeats, low complexity, even k, N in short and long reads), which reach the paths where
HashGraph::Assemble depends on the hash-table order (cycles, hairpins, palindromes, discarded contigs).
Runs where idba_ud itself crashes are skipped. Seeds 15 and 115 of `plain` are the cases that differed before R49.
Usage: idba_ud_order_real_oracle.py <out.jsonl>"""
import collections, json, os, random, shutil, subprocess, sys, tempfile

rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
R = lambda rng, n: ''.join(rng.choice('ACGT') for _ in range(n))


def plain(seed):
    rng=random.Random(seed)
    G=R(rng,rng.randint(800,4000))
    for _ in range(rng.choice((0,0,1,2,4))):
        n=rng.choice((25,45,90,200,400));a=rng.randrange(len(G)-n);b=rng.randrange(len(G));G=G[:b]+G[a:a+n]+G[b:]
    if rng.random()<.2: G=G[:len(G)//2]+rng.choice('ACGT')*rng.randint(15,60)+G[len(G)//2:]
    alt=G
    if rng.random()<.25:
        g=list(G)
        for _ in range(rng.randint(1,6)): p=rng.randrange(len(g));g[p]=rng.choice('ACGT')
        alt=''.join(g)
    rl=rng.choice((50,75,100))
    err=rng.choice((0,0,0.003,0.01,0.02))
    def lib(mean,sd,cov):
        out=[]
        for _ in range(int(len(G)*cov/(2*rl))):
            src=G if rng.random()<.7 else alt
            ins=max(rl,int(rng.gauss(mean,sd)));
            if ins>=len(src): continue
            p=rng.randint(0,len(src)-ins);f=src[p:p+ins]
            if rng.random()<.5: f=rc(f)
            for s in (f[:rl],rc(f[-rl:])):
                s=''.join(rng.choice('ACGT') if rng.random()<err else c for c in s)
                if rng.random()<.003: s=s[:10]+'N'+s[11:]
                out.append(s)
        return out
    mean=rng.choice((200,300,400));reads=lib(mean,rng.choice((5,20,40)),rng.choice((8,20,40,80)))
    o={}
    mink=rng.choice((16,20,21,30));step=rng.choice((10,20,7,30));maxk=rng.choice((30,40,50,60))
    maxk=max(maxk,mink)
    o.update(mink=mink,maxk=maxk,step=step)
    if rng.random()<.2: o['min_contig']=rng.choice((50,100,300))
    if rng.random()<.2: o['min_count']=rng.choice((1,3))
    if rng.random()<.2: o['min_support']=rng.choice((2,3))
    if rng.random()<.1: o['no_bubble']=1
    if rng.random()<.1: o['no_local']=1
    if rng.random()<.1: o['no_coverage']=1
    if rng.random()<.1: o['no_correct']=1
    if rng.random()<.2: o['pre_correction']=1
    if rng.random()<.2: o['min_pairs']=rng.choice((1,6))
    if rng.random()<.15: o['inner_mink']=rng.choice((15,20));
    if rng.random()<.15: o['inner_step']=rng.choice((3,10))
    if rng.random()<.15: o['similar']=rng.choice((0.9,0.98))
    if rng.random()<.15: o['max_mismatch']=rng.choice((1,5))
    if rng.random()<.15: o['seed_kmer']=rng.choice((20,25,40))
    lib2=lib(rng.choice((600,900)),30,rng.choice((5,15))) if rng.random()<.2 else None
    longs=None
    if rng.random()<.15:
        longs=[]
        for _ in range(rng.randint(1,6)):
            n=rng.randint(150,600);p=rng.randrange(max(1,len(G)-n));longs.append(G[p:p+n])
    return reads,lib2,longs,o
def stress(seed):
    rng=random.Random(100000+seed)
    kind=rng.choice(('circular','inverted','tandem','lowc','multi','plain'))
    n=rng.randint(300,2500); G=R(rng,n)
    if kind=='inverted':
        for _ in range(rng.randint(1,5)):
            L=rng.choice((20,31,45,80,150));a=rng.randrange(len(G)-L);b=rng.randrange(len(G));G=G[:b]+rc(G[a:a+L])+G[b:]
        if rng.random()<.5: h=R(rng,rng.randint(10,60));p=rng.randrange(len(G));G=G[:p]+h+rc(h)+G[p:]
    if kind=='tandem':
        u=R(rng,rng.choice((1,2,3,7,19,33,60)));p=rng.randrange(len(G));G=G[:p]+u*rng.randint(3,max(4,200//len(u)))+G[p:]
    if kind=='lowc':
        G=''.join(rng.choice('AT' if rng.random()<.8 else 'ACGT') for _ in range(rng.randint(150,700)))
    if kind=='multi':
        G=R(rng,rng.randint(200,600)); 
        G=G+R(rng,300)+G+R(rng,300)+rc(G)
    circular=kind=='circular' or rng.random()<.15
    if kind=='circular' and rng.random()<.6: G=R(rng,rng.randint(80,700))
    rl=rng.choice((36,50,75,100))
    err=rng.choice((0,0,0,0.003,0.01))
    nrate=rng.choice((0,0,0.02,0.1))
    def noisy(s):
        s=''.join(rng.choice('ACGT') if rng.random()<err else c for c in s)
        if rng.random()<nrate:
            p=rng.choice((len(s)-1,len(s)-3,0,rng.randrange(len(s))));s=s[:p]+'N'*(len(s)-p if rng.random()<.3 else 1)+s[p+1:]
        return s[:rl]
    def lib(mean,sd,cov):
        out=[]
        src=G+G[:1200] if circular else G
        for _ in range(int(len(G)*cov/(2*rl))):
            ins=max(rl,int(rng.gauss(mean,sd)))
            if ins>=len(src): continue
            p=rng.randint(0,min(len(src)-ins,len(G)-1) if circular else len(src)-ins);f=src[p:p+ins]
            if rng.random()<.5: f=rc(f)
            out+= [noisy(f[:rl]),noisy(rc(f[-rl:]))]
        return out
    mean=rng.choice((120,200,300));reads=lib(mean,rng.choice((1,10,30)),rng.choice((6,20,50,100)))
    o={}
    mink=rng.choice((12,14,16,18,20,21,22,24,31,32));step=rng.choice((1,2,4,10,16,20));maxk=max(mink,rng.choice((20,24,32,40,50,64,80,100)))
    while (maxk-mink)/step>8: step*=2
    o.update(mink=mink,maxk=maxk,step=step)
    if rng.random()<.5: o['min_contig']=rng.choice((1,20,50,100))
    if rng.random()<.3: o['min_count']=rng.choice((1,3))
    if rng.random()<.2: o['min_support']=rng.choice((2,3))
    if rng.random()<.15: o['no_bubble']=1
    if rng.random()<.15: o['no_local']=1
    if rng.random()<.15: o['no_coverage']=1
    if rng.random()<.15: o['no_correct']=1
    if rng.random()<.2: o['pre_correction']=1
    if rng.random()<.2: o['min_pairs']=1
    if rng.random()<.3: o['inner_mink']=rng.choice((10,12,14));
    if rng.random()<.3: o['inner_step']=rng.choice((2,4,10))
    if rng.random()<.3: o['seed_kmer']=rng.choice((16,20,30))
    lib2=lib(rng.choice((400,700)),30,rng.choice((5,15))) if rng.random()<.2 else None
    longs=None
    if rng.random()<.25:
        longs=[]
        for _ in range(rng.randint(1,8)):
            n=rng.randint(100,600);p=rng.randrange(max(1,len(G)-50));x=G[p:p+n]
            if rng.random()<.5: x=rc(x)
            for _ in range(rng.choice((0,0,1,3))):
                q=rng.randrange(len(x));x=x[:q]+'N'+x[q+1:]
            longs.append(x)
    return reads,lib2,longs,o
NAMES = (('min_contig', 'minContigLength'), ('min_count', 'minCount'), ('min_support', 'minSupport'), ('min_pairs', 'minPairs'),
         ('inner_mink', 'innerMinK'), ('inner_step', 'innerStep'), ('similar', 'similar'), ('max_mismatch', 'maxMismatch'), ('seed_kmer', 'seedKmerSize'))
FLAGS = (('no_bubble', 'bubble'), ('no_local', 'localAssembly'), ('no_coverage', 'coverage'), ('no_correct', 'correctReads'))


def fasta(path):
    out = []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            out.append('')
        elif line:
            out[-1] += line
    return out


def run(generator, seed):
    reads, lib2, longs, o = generator(seed)
    d = tempfile.mkdtemp()
    try:
        def write(name, seqs):
            with open(os.path.join(d, name), 'w') as f:
                for i, s in enumerate(seqs):
                    f.write(f'>r{i}\n{s}\n')
        write('p.fa', reads)
        cmd = ['idba_ud', '-r', 'p.fa', '-o', 'out', '--num_threads', '1']
        if lib2:
            write('l2.fa', lib2)
            cmd += ['--read_level_2', 'l2.fa']
        if longs:
            write('lo.fa', longs)
            cmd += ['-l', 'lo.fa']
        for k, v in o.items():
            cmd += ['--' + k] if k in ('no_bubble', 'no_local', 'no_coverage', 'no_correct', 'pre_correction') else ['--' + k, str(v)]
        if subprocess.run(cmd, cwd=d, capture_output=True, timeout=300).returncode != 0:
            return None
        ks = [o['mink']]
        while ks[-1] < o['maxk']:
            ks.append(min(ks[-1] + o['step'], o['maxk']))
        case = dict(name=f'{generator.__name__}-{seed}', reads=reads, kSizes=ks)
        for x, y in NAMES:
            if x in o:
                case[y] = o[x]
        for x, y in FLAGS:
            if x in o:
                case[y] = False
        if 'pre_correction' in o:
            case['preCorrection'] = True
        if lib2:
            case['extraLibraries'] = [lib2]
        if longs:
            case['longReads'] = longs
        case['contigs'] = fasta(os.path.join(d, 'out/contig.fa'))
        scaffolds = []
        for level in range(1 + (1 if lib2 else 0)):
            path = os.path.join(d, 'out/scaffold.fa' if level == 0 else f'out/scaffold-level-{level + 1}.fa')
            if os.path.exists(path):
                scaffolds.append(fasta(path))
        case['scaffolds'] = scaffolds
        return case
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    picked = [run(plain, 15), run(plain, 115)]
    # the smallest inputs of a fixed seed range keep the corpus compact
    for generator, seeds, count in ((plain, range(200, 320), 22), (stress, range(0, 400), 70)):
        candidates = sorted(seeds, key=lambda s: sum(map(len, generator(s)[0])))
        candidates = [s for s in candidates if sum(map(len, generator(s)[0])) >= 2000]
        taken = 0
        for s in candidates:
            case = run(generator, s)
            if case and case['contigs']:
                picked.append(case)
                taken += 1
            if taken == count:
                break
    with open(sys.argv[1], 'w') as f:
        for case in picked:
            if case:
                f.write(json.dumps(case, separators=(',', ':')) + '\n')
    print(len(picked), 'cases', collections.Counter(c['name'].split('-')[0] for c in picked if c))


if __name__ == '__main__':
    main()

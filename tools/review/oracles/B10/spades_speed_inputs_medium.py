"""Medium inputs (15-60 kb, repeats, plasmids, a strain, 0-3 % errors) for spades_speed_driver.cs (F4900): python3 -I spades_speed_inputs_medium.py <out dir> writes med1..med8.json."""
import json,random,sys
def rc(s): return s[::-1].translate(str.maketrans('ACGT','TGCA'))
def mk(out,name,glen,cov,seed,err,L=150,ins=400,plas=0,strain=0):
    r=random.Random(seed); R=lambda n:''.join(r.choice('ACGT') for _ in range(n))
    reps=[R(r.randint(60,2000)) for _ in range(6)]
    parts=[];n=0
    while n<glen:
        p=R(r.randint(300,4000)); parts.append(p); n+=len(p)
        x=r.random()
        if x<.5: q=r.choice(reps); parts.append(q if r.random()<.7 else rc(q))
        elif x<.6: parts.append(R(r.randint(2,6))*r.randint(10,60))
        elif x<.7: parts.append(r.choice('ACGT')*r.randint(15,80))
        elif x<.75: s=R(r.randint(30,150)); parts.append(s+rc(s))
    g=''.join(parts)[:glen]
    gs=[(g,cov)]
    for _ in range(plas):
        c=R(r.randint(800,4000)); gs.append((c+c[:L],cov*r.choice([2,5])))
    if strain:
        gs.append((''.join(c if r.random()>.005 else r.choice('ACGT') for c in g),cov/3))
    p1=[];p2=[]
    for gg,cv in gs:
        for _ in range(int(len(gg)*cv/(2*L))):
            l=max(L,int(r.gauss(ins,30)));
            if l>=len(gg): continue
            s=r.randint(0,len(gg)-l);f=gg[s:s+l]
            if r.random()<.5:f=rc(f)
            m=lambda x:''.join(r.choice([c for c in 'ACGT' if c!=b]) if r.random()<err else b for b in x)
            p1.append(m(f[:L]));p2.append(m(rc(f)[:L]))
    o=list(range(len(p1)));r.shuffle(o);p1=[p1[i] for i in o];p2=[p2[i] for i in o]
    q=lambda p:[''.join(chr(33+r.choice([2,12,30,35,37,38,40,40,40])) for _ in s) for s in p]
    json.dump(dict(name=name,r1=p1,r2=p2,q1=q(p1),q2=q(p2)),open('%s/%s.json'%(out,name),'w'))
o=sys.argv[1]
mk(o,'med1',30000,30,101,0.01)
mk(o,'med2',60000,20,102,0.005,plas=2)
mk(o,'med3',20000,100,103,0.01,L=100,ins=300)
mk(o,'med4',40000,8,104,0.01,strain=1)
mk(o,'med5',30000,40,105,0.02,L=75,ins=250)
mk(o,'med6',50000,25,106,0.0)
mk(o,'med7',15000,200,107,0.005,plas=3,strain=1)
mk(o,'med8',25000,12,108,0.03)

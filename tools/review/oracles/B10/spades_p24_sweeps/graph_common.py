import random
def perturb(rnd, gfa):
    lines=open(gfa).read().split('\n'); out=[]
    for l in lines:
        if l.startswith('L') and rnd.random()<0.08: continue
        if l.startswith('S') and rnd.random()<0.2:
            f=l.split('\t'); f=[x if not x.startswith('KC:') else 'KC:i:%d'%int(int(x[5:])*rnd.choice([0.02,0.3,3])) for x in f]; l='\t'.join(f)
        out.append(l)
    return '\n'.join(out)

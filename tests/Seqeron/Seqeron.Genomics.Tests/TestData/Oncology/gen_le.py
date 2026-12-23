"""Random read fragments for the low_entropy oracle.  usage: gen_le.py > cases.txt"""
import random
rng=random.Random(5); out=[]
def seq(n,style):
    if style==0: return "".join(rng.choice("ACGT") for _ in range(n))
    if style==1: return ("A"*n)
    if style==2: u=rng.choice(["CAG","CA","GGA","ACGT","TTAGG","ATG"]); return (u*(n//len(u)+2))[:n]
    if style==3:
        a=n//2; return "".join(rng.choice("ACGT") for _ in range(a))+(rng.choice(["A","T","CAG"])*(n))[:n-a]
    if style==4: return "".join(rng.choice("ACGTN") for _ in range(n))
    if style==5:
        s=list("".join(rng.choice("ACGT") for _ in range(n)))
        if n>=25:
            p=rng.randrange(n-20); s[p:p+15]=list("AAAAAAAAAAAAAAA")
        return "".join(s)
for i in range(1500):
    n=rng.choice([2,3,3]); content=rng.choice([0.6,0.6,0.6,0.3,0.45,0.9])
    lines=[f"R {n} {content}"]
    for j in range(n):
        L=rng.randint(3,150) if rng.random()<0.1 else rng.randint(30,150)
        s=seq(L,rng.choice([0,0,0,1,2,2,3,4,5]))
        pre=rng.choice([0,0,rng.randint(0,L//2)]); post=rng.choice([0,0,rng.randint(0,L//2)])
        if pre+post>=L: pre=post=0
        lines.append(f"M {s} {pre} {post} {rng.randint(0,1)}")
    out.append("\n".join(lines))
print("\n".join(out))

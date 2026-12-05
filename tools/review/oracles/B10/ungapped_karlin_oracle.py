"""B10 R3-WP8 (F433) oracle. Independent check of the query-specific ungapped Karlin-Altschul block (BLAST Blast_KarlinBlkUngappedCalc) with numpy/scipy.
lambda: scipy brentq root of sum p_s e^{lambda s} = 1; H = lambda * sum s p_s e^{lambda s}; K: Karlin-Altschul (1990) random-walk series
K = exp(-2 sum_{j>=1} (1/j) E[e^{-lambda S_j^+}; S_j<0 ... ]) / (H/lambda (1-e^{-lambda}))  (computed by convolution)."""
import numpy as np, sys, json
from scipy.optimize import brentq
from Bio.Align import substitution_matrices
M=substitution_matrices.load("BLOSUM62")
AA="ARNDCQEGHILKMFPSTWYV"
rob={'A':78.05,'C':19.25,'D':53.64,'E':62.95,'F':38.56,'G':73.77,'H':21.99,'I':51.42,'K':57.44,'L':90.19,'M':22.43,'N':44.87,'P':52.03,'Q':42.64,'R':51.29,'S':71.20,'T':58.41,'V':64.41,'W':13.30,'Y':32.16}
bg=np.array([rob[a] for a in AA]); bg/=bg.sum()
def block(query):
    comp=np.array([query.count(a) for a in AA],float); q=comp/comp.sum()
    lo,hi=-4,11; p=np.zeros(hi-lo+1)
    for i,a in enumerate(AA):
        for j,b in enumerate(AA): p[int(M[a][b])-lo]+=q[i]*bg[j]
    p/=p.sum()
    sc=np.arange(lo,hi+1)
    lam=brentq(lambda l:(p*np.exp(l*sc)).sum()-1,1e-6,2.0)
    # brentq finds root in (0, ...) : first positive root; ensure not the trivial one
    H=lam*(sc*p*np.exp(lam*sc)).sum()
    # K via the Karlin-Altschul series with exact convolution of the walk distribution
    low,high=lo,hi; dist=np.zeros(1); dist[0]=1.0; offset=0
    outer=0.0; j=0; inner=1.0
    cur=np.array([1.0]); curlo=0
    while j<100 and inner>1e-4:
        cur=np.convolve(cur,p); curlo+=lo; j+=1
        s=np.arange(curlo,curlo+len(cur))
        # innerSum(j)= sum_{s<0} P(S_j=s) e^{lam s} + sum_{s>=0} P(S_j=s)
        inner=(cur[s<0]*np.exp(lam*s[s<0])).sum()+cur[s>=0].sum()
        outer+=inner/j
    K=-np.exp(-2*outer)/((H/lam)*np.expm1(-lam))
    return lam,K,H
if __name__=="__main__":
    for q in sys.argv[1:]:
        print(q[:30],"%.6f %.6f %.6f"%block(q))

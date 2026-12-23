import random, os, sys
SCALE=0.4
random.seed(20261223)
out='in'
os.makedirs(out,exist_ok=True)
chroms=[('chr1',9000),('chr2',6700),('chr3',4100),('chrX',2500)]
with open(f'{out}/chromlengths.txt','w') as f:
    for c,l in chroms: f.write(f'{c}\t{l}\n')
def reads(n, bias=None, readlen=36, strandcols=6):
    n=int(n*SCALE)
    rows=[]
    for _ in range(n):
        c,l=random.choice(chroms[:3])  # chrX never gets reads (absent chromosome)
        hot = bias and random.random()<0.35
        if hot:
            lo,hi=bias
            s=random.randint(int(l*lo),int(l*hi))
        else:
            s=random.randint(0,l-readlen)
        s=min(s,l-readlen)
        st=random.choice('+-')
        rows.append((c,s,s+readlen,st))
    return rows
def write_bed(name,rows,six=None,extra=False):
    if six is None: six = name in ('A_k27ac.bed','B_k27ac.bed')
    with open(f'{out}/{name}','w') as f:
        for i,(c,s,e,st) in enumerate(rows):
            if six: f.write(f'{c}\t{s}\t{e}\tr{i}\t0\t{st}\n')
            else: f.write(f'{c}\t{s}\t{e}\t{st}\n')
# marks for cell A: H3K27ac, H3K4me3, H3K9me3 ; cell B missing H3K9me3
write_bed('A_k27ac.bed',reads(520,(0.2,0.35)))
write_bed('A_k4me3.bed',reads(330,(0.5,0.6)))
write_bed('A_k9me3.bed',reads(260,(0.05,0.12)))
write_bed('B_k27ac.bed',reads(400,(0.6,0.7)))
write_bed('B_k4me3.bed',reads(430,(0.1,0.2)))
write_bed('A_ctl.bed',reads(430))  # single control
write_bed('A_ctl_k27ac.bed',reads(340))
write_bed('A_ctl_k4me3.bed',reads(290))
write_bed('A_ctl_k9me3.bed',reads(320))
write_bed('B_ctl.bed',reads(340))
# 4-column bed (chrom start end strand) for colfields test
write_bed('C_k27ac4.bed',reads(300,(0.3,0.4)),six=False)
# extended reads (for -center / -peaks)
rows=[]
for _ in range(60):
    c,l=random.choice(chroms[:3]); s=random.randint(0,l-600); rows.append((c,s,s+random.randint(100,500),'+'))
write_bed('D_peaks.bed',rows)
# unprefixed chromosome names for -addchr
write_bed('E_noprefix.bed',[(c[3:],s,e,st) for c,s,e,st in reads(290,(0.2,0.3))])
# tables
open(f'{out}/table_nocontrol.txt','w').write('A\tH3K27ac\tA_k27ac.bed\nA\tH3K4me3\tA_k4me3.bed\nA\tH3K9me3\tA_k9me3.bed\nB\tH3K27ac\tB_k27ac.bed\nB\tH3K4me3\tB_k4me3.bed\n')
open(f'{out}/table_single_control.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl.bed\nA\tH3K4me3\tA_k4me3.bed\tA_ctl.bed\nA\tH3K9me3\tA_k9me3.bed\tA_ctl.bed\nB\tH3K27ac\tB_k27ac.bed\tB_ctl.bed\nB\tH3K4me3\tB_k4me3.bed\tB_ctl.bed\n')
open(f'{out}/table_matched_control.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl_k27ac.bed\nA\tH3K4me3\tA_k4me3.bed\tA_ctl_k4me3.bed\nA\tH3K9me3\tA_k9me3.bed\tA_ctl_k9me3.bed\n')
open(f'{out}/table_colfields.txt','w').write('C\tH3K27ac\tC_k27ac4.bed\n')
open(f'{out}/table_peaks.txt','w').write('D\tPK\tD_peaks.bed\n')
open(f'{out}/table_addchr.txt','w').write('E\tH3K27ac\tE_noprefix.bed\n')
# duplicate files + two files per mark
open(f'{out}/table_multi.txt','w').write('A\tH3K27ac\tA_k27ac.bed\nA\tH3K27ac\tA_k4me3.bed\nA\tH3K4me3\tA_k4me3.bed\n')
# extra scenarios
write_bed('A_ctl_chr1only.bed',[r for r in reads(700) if r[0]=='chr1'])
open(f'{out}/table_partial_control.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl_k27ac.bed\nA\tH3K4me3\tA_k4me3.bed\nA\tH3K9me3\tA_k9me3.bed\tA_ctl_k9me3.bed\n')
open(f'{out}/table_mixcells.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl.bed\nA\tH3K4me3\tA_k4me3.bed\tA_ctl.bed\nB\tH3K27ac\tB_k27ac.bed\nB\tH3K4me3\tB_k4me3.bed\n')
open(f'{out}/table_ctl_chr1.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl_chr1only.bed\nA\tH3K4me3\tA_k4me3.bed\tA_ctl_chr1only.bed\n')
open(f'{out}/table_ctl_first_missing.txt','w').write('A\tH3K27ac\tA_k27ac.bed\tA_ctl.bed\nB\tH3K9me3\tA_k9me3.bed\tA_ctl.bed\nB\tH3K4me3\tB_k4me3.bed\tA_ctl.bed\n')
# SAM inputs
random.seed(77)
def sam_header():
    return '@HD\tVN:1.6\tSO:unsorted\n' + ''.join(f'@SQ\tSN:{c}\tLN:{l}\n' for c,l in chroms)
cig=['36M','10M2D26M','5S31M','20M100N16M','36M','8M1I27M','30M6S']
def reflen(c):
    import re
    return sum(int(n) for n,o in re.findall(r'(\d+)([MIDNSHP=X])',c) if o in 'MDN=X')
def sam_single(name,n,bias=None,prefixless=False,ctl=False):
    n=int(n*SCALE)
    out=[sam_header()]
    for i in range(n):
        c,l=random.choice(chroms[:3])
        if bias and random.random()<0.35:
            s=random.randint(int(l*bias[0]),int(l*bias[1]))
        else: s=random.randint(1,l-300)
        s=min(s,l-300)
        cg=random.choice(cig); fl=random.choice([0,16])
        r=c[3:] if prefixless else c
        out.append(f'q{i}\t{fl}\t{r}\t{s}\t60\t{cg}\t*\t0\t0\tACGT\tIIII\n')
        if random.random()<0.04: out.append(f'u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n')
        if random.random()<0.03: out.append(f'v{i}\t4\t{r}\t{s}\t0\t*\t*\t0\t0\tACGT\tIIII\n')
    open(f'{out_dir}/{name}','w').write(''.join(out))
def sam_paired(name,n,bias=None,mixed=False):
    n=int(n*SCALE)
    out=[sam_header()]
    for i in range(n):
        c,l=random.choice(chroms[:3])
        if bias and random.random()<0.35: s=random.randint(int(l*bias[0]),int(l*bias[1]))
        else: s=random.randint(1,l-600)
        s=min(s,l-600)
        ins=random.randint(150,450)
        e=s+ins-36
        if mixed and random.random()<0.25:
            fl=random.choice([0,16]); out.append(f'q{i}\t{fl}\t{c}\t{s}\t60\t36M\t*\t0\t0\tACGT\tIIII\n'); continue
        kind=random.random()
        if kind<0.5: f1,f2=99,147; p1,p2=s,e; t1,t2=ins,-ins
        elif kind<0.9: f1,f2=83,163; p1,p2=e,s; t1,t2=-ins,ins
        else: f1,f2=65,129; p1,p2=s,e; t1,t2=0,0    # paired, not proper, mate 1/2
        out.append(f'p{i}\t{f1}\t{c}\t{p1}\t60\t36M\t=\t{p2}\t{t1}\tACGT\tIIII\n')
        out.append(f'p{i}\t{f2}\t{c}\t{p2}\t60\t36M\t=\t{p1}\t{t2}\tACGT\tIIII\n')
        if random.random()<0.04: out.append(f'u{i}\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n')
    open(f'{out_dir}/{name}','w').write(''.join(out))
out_dir=out
sam_single('S_k27ac.sam',500,(0.2,0.35)); sam_single('S_k4me3.sam',350,(0.5,0.6)); sam_single('S_ctl.sam',420)
sam_single('S_noprefix.sam',300,(0.1,0.2),prefixless=True)
sam_paired('P_k27ac.sam',300,(0.2,0.35)); sam_paired('P_k4me3.sam',220,(0.5,0.6)); sam_paired('P_ctl.sam',260)
sam_paired('M_k27ac.sam',300,(0.2,0.35),mixed=True); sam_paired('M_k4me3.sam',240,(0.5,0.6),mixed=True)
open(f'{out}/tsam_single.txt','w').write('A\tH3K27ac\tS_k27ac.sam\nA\tH3K4me3\tS_k4me3.sam\n')
open(f'{out}/tsam_single_ctl.txt','w').write('A\tH3K27ac\tS_k27ac.sam\tS_ctl.sam\nA\tH3K4me3\tS_k4me3.sam\tS_ctl.sam\n')
open(f'{out}/tsam_noprefix.txt','w').write('E\tH3K27ac\tS_noprefix.sam\n')
open(f'{out}/tsam_paired.txt','w').write('A\tH3K27ac\tP_k27ac.sam\nA\tH3K4me3\tP_k4me3.sam\n')
open(f'{out}/tsam_paired_ctl.txt','w').write('A\tH3K27ac\tP_k27ac.sam\tP_ctl.sam\nA\tH3K4me3\tP_k4me3.sam\tP_ctl.sam\n')
open(f'{out}/tsam_mixed.txt','w').write('A\tH3K27ac\tM_k27ac.sam\nA\tH3K4me3\tM_k4me3.sam\n')

"""Fixtures of BinaryVariantReaderTests (PARSE-VCF-001): htslib / bcftools 1.24 via pysam 0.24.1.

Usage: python3 -I htslib_fixtures.py <output directory>, then gzip -n variants.bcf.view.vcf there.
"""
import pysam, pysam.bcftools, random, os, sys, gzip
D=sys.argv[1]; os.chdir(D); random.seed(97)
h=['##fileformat=VCFv4.4','##contig=<ID=chr1,length=3000000>','##contig=<ID=chr2,length=200000>','##contig=<ID=empty,length=100>',
'##FILTER=<ID=q10,Description="Quality below 10, see \\"IDX=7\\"">','##ALT=<ID=DEL,Description="Deletion">','##ALT=<ID=NON_REF,Description="Any other allele">',
'##INFO=<ID=DROP,Number=1,Type=Integer,Description="removed after writing, leaves an IDX gap">',
'##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">','##INFO=<ID=AC,Number=A,Type=Integer,Description="Count">',
'##INFO=<ID=AF,Number=A,Type=Float,Description="Frequency">','##INFO=<ID=NS,Number=.,Type=String,Description="Names">',
'##INFO=<ID=CH,Number=1,Type=Character,Description="Char">','##INFO=<ID=DB,Number=0,Type=Flag,Description="Flag">',
'##INFO=<ID=END,Number=1,Type=Integer,Description="End">','##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">',
'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">','##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
'##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">','##FORMAT=<ID=GL,Number=G,Type=Float,Description="Likelihoods">',
'##FORMAT=<ID=FT,Number=1,Type=String,Description="Filter">','##FORMAT=<ID=LEN,Number=1,Type=Integer,Description="Block length">',
'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA1\tNA2\tNA3']
r=['chr1\t0\ttel\tN\tA\t.\t.\t.\tGT\t0|1\t1/1\t./.',
'chr1\t100\trs1;rs2\tA\tG,T\t29.1\tPASS\tDP=100000;AC=1,2;AF=0.5,1e-07;NS=alpha,beta,.;CH=x;DB\tGT:DP:AD:GL:FT\t0|1:12:5,7,.:-0.1,-2,-30,-1,-2,-3:PASS\t1/2:.:.:.:q10\t.:100:40000,3,2:0,inf,nan,-inf,.,1000000',
'chr1\t200\t.\tACGTACGTACGTACGTACGT\tA\t3.4e38\tq10\tDP=-5;AF=999999.5\tGT\t/0|1\t|1\t0/1|1',
'chr1\t300\t.\tC\t.\t0\t.\tDP=.\tGT:DP\t0\t.:.\t1',
'chr1\t400\tdel\tN\t<DEL>\t.\t.\tSVLEN=-50000\tGT\t0/1\t0/0\t0/0',
'chr1\t500\tgvcf\tG\t<NON_REF>\t.\t.\t.\tGT:LEN\t0/0:70000\t0/0:10\t./.:.',
'chr1\t600\tendrec\tT\t<DEL>\t-0\t.\tEND=20000\tGT\t0/1\t1\t.',
'chr1\t700\tstar\tAT\tA,*,<NON_REF>\t12345.678\tPASS\t.\t.\t.\t.\t.']
pos=1000
for i in range(2500):
    pos+=random.randint(1,900)
    ref=random.choice('ACGT') if i%37 else 'A'*random.randint(2,3000)
    r.append('chr1\t%d\tv%d\t%s\t%s\t%s\tPASS\tDP=%d;AF=%.3f;NS=%s\tGT:DP:AD\t%s'%(pos,i,ref,random.choice('ACGT'),random.choice(['.','%.2f'%random.uniform(0,100)]),
        random.randint(0,70000),random.random(),''.join(random.choice('abcdefgh') for _ in range(random.randint(1,40))),
        '\t'.join('%s:%d:%d,%d'%(random.choice(['0/0','0/1','1|1','./.']),random.randint(0,300),random.randint(0,99),random.randint(0,99)) for _ in range(3))))
r+=['chr2\t5\t.\tG\tC\t50\tPASS\tDB\tGT\t0/1\t0/1\t0/1','chr2\t150000\t.\tT\tTA\t.\t.\t.\tGT\t1/1\t0/1\t0/0']
open('t.vcf','w').write('\n'.join(h+r)+'\n')
pysam.bcftools.view('--no-version','-Ob','-o','full.bcf','t.vcf',catch_stdout=False)
pysam.bcftools.annotate('--no-version','-x','INFO/DROP','-Ob','-o','variants.bcf','full.bcf',catch_stdout=False)
pysam.bcftools.index('-c','-f','variants.bcf',catch_stdout=False)
pysam.tabix_compress('t.vcf','variants.vcf.gz',force=True)
pysam.bcftools.index('-t','-f','variants.vcf.gz',catch_stdout=False)
v=pysam.VariantFile('variants.bcf')
open('variants.bcf.view.vcf','w').write(str(v.header)+''.join(str(x) for x in v))
regions=[('chr1',1,1),('chr1',100,100),('chr1',219,219),('chr1',220,220),('chr1',300,450),('chr1',19999,20000),('chr1',20001,20001),
 ('chr1',50400,50400),('chr1',50401,50401),('chr1',70499,70499),('chr1',70500,70500),('chr1',16384,16385),('chr1',131000,131200),('chr1',600000,610000),
 ('chr1',1100000,1100000),('chr1',2999999,3000000),('chr2',1,200000),('chr2',150001,150001),('empty',1,100),('nope',1,100)]
out=[]
for f in ('variants.bcf','variants.vcf.gz'):
    for c,s,e in regions:
        try: res=pysam.bcftools.view('-H','-r',f'{c}:{s}-{e}',f)
        except Exception: res=''
        out.append(f'{f}\t{c}\t{s}\t{e}\t'+','.join(f"{l.split(chr(9))[0]}:{l.split(chr(9))[1]}" for l in res.split('\n') if l))
open('variants.queries.tsv','w').write('\n'.join(out)+'\n')
# BED (tabix preset) and GFF (CSI, min_shift 12) with comment lines
bed=['#track']+['%s\t%d\t%d\tb%d'%(c,s,s+random.choice([0,1,50,20000,100000]) ,i) for c in ('c1','c2') for i,s in enumerate(sorted(random.randint(0,900000) for _ in range(1500)))]
open('r.bed','w').write('\n'.join(bed)+'\n'); pysam.tabix_compress('r.bed','regions.bed.gz',force=True); pysam.tabix_index('regions.bed.gz',preset='bed',force=True)
gff=['##gff-version 3']
for c in ('c1','c2'):
    for i,s in enumerate(sorted(random.randint(1,900000) for _ in range(1200))):
        gff.append('%s\tsrc\tgene\t%d\t%d\t.\t+\t.\tID=g%d'%(c,s,s+random.choice([0,9,500,30000]),i))
        if i%200==199: gff.append('###')
open('r.gff','w').write('\n'.join(gff)+'\n'); pysam.tabix_compress('r.gff','genes.gff.gz',force=True); pysam.tabix_index('genes.gff.gz',preset='gff',csi=True,min_shift=12,force=True)
out=[]
for f,idx in (('regions.bed.gz','regions.bed.gz.tbi'),('genes.gff.gz','genes.gff.gz.csi')):
    t=pysam.TabixFile(f,index=idx)
    out.append(f'{f}\t#header\t0\t0\t'+'|'.join(t.header))
    for c,s,e in [('c1',1,1),('c1',1,100000),('c2',16384,16385),('c1',500000,500000),('c2',899000,1000000),('c1',4096,4097),('c2',1,1000000),('nope',1,10)]:
        lines=list(t.fetch(c,s-1,e)) if c in t.contigs else []
        out.append(f'{f}\t{c}\t{s}\t{e}\t'+','.join(l.split('\t')[3] if f.startswith('reg') else l.split('\t')[8] for l in lines))
# SAM preset (reference length from CIGAR) and a generic layout with a skipped title line
sam=['@HD\tVN:1.6','@SQ\tSN:c1\tLN:1000000']+['r%d\t0\tc1\t%d\t60\t%s\t*\t0\t0\tACGT\t*'%(i,p,random.choice(['4M','*','2M20000N2M','1S2M1D1M','100M5000D100M'])) for i,p in enumerate(sorted(random.randint(1,900000) for _ in range(600)))]
open('a.sam','w').write('\n'.join(sam)+'\n'); pysam.tabix_compress('a.sam','reads.sam.gz',force=True); pysam.tabix_index('reads.sam.gz',preset='sam',force=True)
gen=['name\tchrom\tfrom\tto']+['n%d\tc1\t%d\t%d'%(i,s,s+random.choice([0,100,40000])) for i,s in enumerate(sorted(random.randint(1,900000) for _ in range(800)))]
open('g.txt','w').write('\n'.join(gen)+'\n'); pysam.tabix_compress('g.txt','generic.txt.gz',force=True); pysam.tabix_index('generic.txt.gz',seq_col=1,start_col=2,end_col=3,line_skip=1,csi=True,force=True)
for f,idx in (('reads.sam.gz','reads.sam.gz.tbi'),('generic.txt.gz','generic.txt.gz.csi')):
    t=pysam.TabixFile(f,index=idx)
    for c,s,e in [('c1',1,1000),('c1',16384,16385),('c1',300000,330000),('c1',899999,1000000),('c1',1,1000000)]:
        out.append(f'{f}\t{c}\t{s}\t{e}\t'+','.join(l.split('\t')[0] for l in t.fetch(c,s-1,e)))
os.remove('a.sam'); os.remove('g.txt')
open('tabix.queries.tsv','w').write('\n'.join(out)+'\n')
for x in ('t.vcf','full.bcf','r.bed','r.gff'): os.remove(x)

#!/usr/bin/env python3
"""Region-level oracle for the domain definition of hmmsearch 3.4 (B14 WP9, closes B10 F2193): hmmer-3.4 with p7_domaindef.c instrumented.

Printed to stderr with DUMP=1, all floats as C99 hex:
  SEQ name DECODE h          FNV-1a of (mocc, btot, etot) for i = 1..L after p7_DomainDecoding
  REGION i j FNV h XC c      region handed to region_trace_ensemble, FNV-1a of the bytes of the P7_OMX Forward matrix (rows 0..Lr), C(Lr)
  SEG t i j k m              one B..E segment of sampled trace t (sq from/to, hmm from/to)
  ENV i j envsc e domcorr c ali a b hmm k m     one envelope after rescore_isolated_domain
DBL=1 is the control experiment for the cause of F2193: the region's Forward matrix is replaced by the same recursion in double precision over the same float parameters and the same row
scales, each cell rounded once to float; nothing else changes.

Usage: python3 -I hmmer_region_trace_oracle.py HMMER_SRC OUTBIN      HMMER_SRC = built hmmer-3.4 source tree (./configure && make)
then:  DUMP=1 OUTBIN --cpu 0 --max -E 1e9 --domE 1e9 fam1.hmm f1.fa 2> dump.txt
"""
import os, subprocess, sys, tempfile

DOUBLE_FORWARD = r'''/* Experiment: the Forward matrix of the region recomputed serially in double precision from the SAME float parameters and with the SAME per-row scale factors, each cell rounded once to float.
 * Nothing else of the pipeline is changed. */
static void double_forward(const P7_OPROFILE *om, const ESL_DSQ *dsq, int L, P7_OMX *ox)
{
  int M=om->M, Q=p7O_NQF(M), i,k; float *tf=(float*)om->tfv;
#define TF(k,t) ((double)tf[(7*(((k)-1)%Q)+(t))*4+((k)-1)/Q])
#define TDDK(k) ((double)tf[(7*Q+((k)-1)%Q)*4+((k)-1)/Q])
  double *m=calloc(M+1,8),*d=calloc(M+1,8),*in=calloc(M+1,8),*pm=calloc(M+1,8),*pd=calloc(M+1,8),*pi=calloc(M+1,8),*t;
  double N=1,J=0,C=0,B=om->xf[p7O_N][p7O_MOVE],E;
  for (i=1;i<=L;i++) {
    float *rf=(float*)om->rfv[dsq[i]]; float *dp=(float*)ox->dpf[i]; double sc=ox->xmx[i*p7X_NXCELLS+p7X_SCALE];
    t=pm;pm=m;m=t; t=pd;pd=d;d=t; t=pi;pi=in;in=t;
    E=0; d[1]=0;
    for (k=1;k<=M;k++) {
      m[k]=(B*TF(k,0)+pm[k-1]*TF(k,1)+pi[k-1]*TF(k,2)+pd[k-1]*TF(k,3))*(double)rf[((k-1)%Q)*4+(k-1)/Q];
      in[k]=pm[k]*TF(k,5)+pi[k]*TF(k,6);
      if (k>1) d[k]=m[k-1]*TF(k-1,4)+d[k-1]*TDDK(k-1);
      E+=m[k]+d[k];
    }
    N*=om->xf[p7O_N][p7O_LOOP]; C=C*om->xf[p7O_C][p7O_LOOP]+E*om->xf[p7O_E][p7O_MOVE]; J=J*om->xf[p7O_J][p7O_LOOP]+E*om->xf[p7O_E][p7O_LOOP];
    B=J*om->xf[p7O_J][p7O_MOVE]+N*om->xf[p7O_N][p7O_MOVE];
    N/=sc;C/=sc;J/=sc;B/=sc;E/=sc;
    for (k=1;k<=M;k++) { int o=((k-1)%Q)*12+(k-1)/Q; m[k]/=sc; d[k]/=sc; in[k]/=sc; dp[o]=m[k]; dp[o+4]=d[k]; dp[o+8]=in[k]; }
    ox->xmx[i*p7X_NXCELLS+p7X_E]=E; ox->xmx[i*p7X_NXCELLS+p7X_N]=N; ox->xmx[i*p7X_NXCELLS+p7X_J]=J; ox->xmx[i*p7X_NXCELLS+p7X_B]=B; ox->xmx[i*p7X_NXCELLS+p7X_C]=C;
  }
  free(m);free(d);free(in);free(pm);free(pd);free(pi);
}
'''


def instrument(s):
    # dump regions, special rows, float matrices (hash + hex) and all sampled segments
    a="  /* Collect an ensemble of sampled traces; calculate null2 odds ratios from these */\n"
    assert a in s
    s=s.replace(a,r'''  if (getenv("DUMP")) { int ii,qq,Q=p7O_NQF(om->M); unsigned long long hh=1469598103934665603ULL; const unsigned char *bp;
    for (ii=0; ii<=Lr; ii++) { bp=(const unsigned char*)fwd->dpf[ii]; for (qq=0; qq<Q*3*16; qq++) { hh^=bp[qq]; hh*=1099511628211ULL; } }
    fprintf(stderr,"REGION %d %d FNV %016llx XC %a\n", ireg, jreg, hh, fwd->xmx[Lr*p7X_NXCELLS+p7X_C]); }
'''+a,1)
    b="	  p7_spensemble_Add(ddef->sp, t,"
    assert b in s
    s=s.replace(b,r'''	  if (getenv("DUMP")) fprintf(stderr,"SEG %d %d %d %d %d\n", t, ddef->tr->sqfrom[d]+ireg-1, ddef->tr->sqto[d]+ireg-1, ddef->tr->hmmfrom[d], ddef->tr->hmmto[d]);
'''+b,1)
    c="  ddef->ndom++;\n"
    assert s.count(c)==1
    s=s.replace(c,r'''  if (getenv("DUMP")) fprintf(stderr,"ENV %d %d envsc %a domcorr %a ali %d %d hmm %d %d\n", i, j, envsc, domcorrection, (int)dom->iali,(int)dom->jali,dom->ad->hmmfrom,dom->ad->hmmto);
'''+c)
    e="  esl_vec_FSet(ddef->n2sc, sq->n+1, 0.0); "
    assert e in s
    s=s.replace(e,r'''  if (getenv("DUMP")) { int ii; unsigned long long hh=1469598103934665603ULL; const unsigned char *bp; int qq;
    for (ii=1; ii<=sq->n; ii++) { float v[3]={ddef->mocc[ii],ddef->btot[ii],ddef->etot[ii]}; bp=(const unsigned char*)v; for(qq=0;qq<12;qq++){ hh^=bp[qq]; hh*=1099511628211ULL; } }
    fprintf(stderr,"SEQ %s DECODE %016llx\n", sq->name, hh); }
'''+e,1)
    d = "static int\nregion_trace_ensemble(P7_DOMAINDEF *ddef, const P7_OPROFILE *om, const ESL_DSQ *dsq, int ireg, int jreg, \n\t\t      const P7_OMX *fwd, P7_OMX *wrk, int *ret_nc)\n{"
    assert d in s
    s = s.replace(d, DOUBLE_FORWARD + d)
    s = s.replace('#include "hmmer.h"\n', '#include "hmmer.h"\nstatic void double_forward(const P7_OPROFILE *om, const ESL_DSQ *dsq, int L, P7_OMX *ox);\n', 1)
    e = "region_trace_ensemble(ddef, om, sq->dsq, i, j, fwd, bck, &nc);"
    assert e in s
    return s.replace(e, 'if (getenv("DBL")) double_forward(om, sq->dsq+i-1, j-i+1, fwd);\n            ' + e)


def main():
    src, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    with tempfile.TemporaryDirectory() as w:
        c = os.path.join(w, 'p7_domaindef.c')
        open(c, 'w').write(instrument(open(f'{src}/src/p7_domaindef.c').read()))
        subprocess.run(['gcc', '-O3', f'-I{src}/src', f'-I{src}/easel', f'-I{src}/src/impl_sse', '-o', out, f'{src}/src/hmmsearch.c', c,
                        f'{src}/src/libhmmer.a', f'{src}/easel/libeasel.a', f'{src}/libdivsufsort/libdivsufsort.a', '-lm', '-lpthread'], check=True)


if __name__ == '__main__':
    main()

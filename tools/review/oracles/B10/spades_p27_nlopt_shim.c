#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef double (*nf)(unsigned, const double*, double*, void*);
typedef struct { nf f; void *d; } W;
static FILE *out(void){ static FILE *o; if(!o){o=fopen(getenv("NLTRACE"),"a"); setvbuf(o,0,_IOLBF,0);} return o; }
static uint64_t bits(double d){ union{double d; uint64_t u;}v; v.d=d; return v.u; }
static double wrap(unsigned n,const double*x,double*g,void*p){ W*w=p; double r=w->f(n,x,g,w->d);
  fprintf(out(),"E"); for(unsigned i=0;i<n;i++) fprintf(out()," %016lx",bits(x[i])); fprintf(out()," -> %016lx\n",bits(r)); return r; }
int nlopt_set_max_objective(void*opt,nf f,void*d){ static int(*real)(void*,nf,void*); if(!real) real=dlsym(RTLD_NEXT,"nlopt_set_max_objective");
  W*w=malloc(sizeof*w); w->f=f; w->d=d; nlopt_set_munge(opt,0,0); return real(opt,wrap,w); }
int nlopt_optimize(void*opt,double*x,double*f){ static int(*real)(void*,double*,double*); if(!real) real=dlsym(RTLD_NEXT,"nlopt_optimize");
  int r=real(opt,x,f); fprintf(out(),"O %d",r); for(unsigned i=0;i<6;i++) fprintf(out()," %016lx",bits(x[i])); fprintf(out(),"\n"); return r; }

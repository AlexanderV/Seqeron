/* F5804 experiment: LD_PRELOAD this into `sga assemble` so that the std::set<GraphSearchNode*> order of bubble walks is the allocation order.
 * gcc -O2 -shared -fPIC sga_p29_bump_alloc.c -o libbump.so -lpthread */
#define _GNU_SOURCE
#include <sys/mman.h>
#include <string.h>
#include <stdint.h>
#include <errno.h>
#include <pthread.h>
#define ARENA (1UL<<36)
static char *base,*cur; static pthread_mutex_t m=PTHREAD_MUTEX_INITIALIZER;
static void *get(size_t n,size_t al){
    pthread_mutex_lock(&m);
    if(!base){base=mmap(0,ARENA,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);cur=base;}
    uintptr_t p=((uintptr_t)cur+16+al-1)&~(al-1); cur=(char*)p+((n+15)&~15UL);
    pthread_mutex_unlock(&m);
    ((size_t*)p)[-1]=n; return (void*)p;
}
void *malloc(size_t n){return get(n,16);}
void free(void*p){(void)p;}
void *calloc(size_t a,size_t b){return get(a*b,16);}
void *realloc(void*p,size_t n){ if(!p) return get(n,16); size_t o=((size_t*)p)[-1]; if(n<=o) return p; void*q=get(n,16); memcpy(q,p,o); return q;}
void *memalign(size_t al,size_t n){return get(n,al<16?16:al);}
void *aligned_alloc(size_t al,size_t n){return memalign(al,n);}
int posix_memalign(void**r,size_t al,size_t n){*r=memalign(al,n);return 0;}
size_t malloc_usable_size(void*p){return p?((size_t*)p)[-1]:0;}

/* symtree_sap.c: symtree_mt.c with one more condition, for the hole-free tree-shaped polyominoes
   A350030 (fixed counts: A006725, from I. Jensen's polygons with n cells and perimeter 2n+2).

   A tree-shaped polyomino has a hole iff two of its cells meet only at a corner (the two other cells at
   that corner are empty; filling one of them later would close a cycle). So an orbit is added only if
   none of its cells meets an occupied cell, or another cell of the orbit, in this way.

   Description of symtree_mt.c (A131482(n) up to n = 44):

   Same method as symtree.c (read the comment there first): count the fixed tree-shaped polyominoes
   invariant under each symmetry of the square by growing them from their centre or axis, one whole
   orbit at a time, then
       free(n) = (fixed(n) + 2*R90(n) + R180(n) + 2*V(n) + 2*D(n)) / 8.
   fixed(n) = A006725(n) is NOT computed here: the values are those of the b-file of A006725
   (I. Jensen, n = 1..44).

   Differences from symtree.c: an orbit is a legal addition iff it has no two adjacent cells and its
   first cell has exactly one occupied neighbour (by symmetry the same holds for its other cells), so
   only one cell is tested; polyominoes that cannot be extended are counted without being built; the
   search is cut at size K and the subtrees are handed out to the threads on demand.

   The run goes in stages N = 36, 40, 44. Every stage recounts everything from n = 1 and must agree
   with the stage before. After each stage the results are written to results-symtree-sap.txt and
   b350030.txt, so a stop never loses a completed stage. No stage is started if it is not expected to
   finish within the time limit, and a running stage is abandoned when the limit is reached.

   cc -O3 -mcpu=native -pthread -o symtree_sap symtree_sap.c
   ./symtree_sap [LAST_N] [MINUTES] [THREADS]       defaults: 44, 38, all cores              */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include <unistd.h>

typedef unsigned long long u64;
typedef unsigned __int128 u128;
enum { M = 128, C = 64, MAXN = 44, K = 20 };

static const char *A006725[MAXN+1] = {
 "0","1","2","6","18","55","174","566","1868","6237","21050","71666","245696","847317","2937116",
 "10226574","35746292","125380257","441125966","1556301578","5504340656","19511769838",
 "69307575896","246650185778","879290186630","3139599571529","11226785625786","40200300651608",
 "144129982276422","517360431155501","1859140811068650","6687766682814114","24080863826295412",
 "86788057441682665","313055872769731204","1130151559290269150","4083054329086326326",
 "14762146126106235596","53408862629495854308","193357715969100734752","700454635180325604090",
 "2538959892787170124840","9208245676229273579608","33414266158152888700454",
 "121313862497145847675384"};

enum { R180C, R180E, R90, VC, VE, DIAG, NKIND };
static const char *kname[NKIND]={"half turn, cell","half turn, edge","quarter turn","vertical, cells",
                                 "vertical, edge","diagonal"};
static int N, T, kind, minorb;
static int osz[M*M], ocell[M*M][4], orep[M*M];
static unsigned char allowed[M*M];               /* by representative: may be added to the root */
static unsigned char own[M*M];                   /* bit k: the orbit has a cell at diagonal k of its first cell */
static u64 nexttask;
static int stopped;
static double t_limit;
static struct timespec t_start;

typedef struct { unsigned char occ[M*M], reach[M*M]; u64 cnt[MAXN+1], task, mine; int tid; } Th;

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t_start.tv_sec)+1e-9*(t.tv_nsec-t_start.tv_nsec);
}
static void image(int x, int y, int *a, int *b){
  switch(kind){
    case R180C: *a=-x;  *b=-y; break;
    case R180E: *a=1-x; *b=-y; break;
    case R90:   *a=-y;  *b=x;  break;
    case VC:    *a=-x;  *b=y;  break;
    case VE:    *a=1-x; *b=y;  break;
    default:    *a=y;   *b=x;  break;
  }
}
static void setup(void){
  memset(osz,0,sizeof osz); memset(orep,0,sizeof orep); memset(allowed,0,sizeof allowed);
  minorb = kind==VC ? 1 : kind==R90 ? 4 : 2;
  for(int y=-C+4;y<C-4;y++) for(int x=-C+4;x<C-4;x++){
    int c=(y+C)*M+x+C; if(osz[c]) continue;
    int a=x, b=y, s=0, cell[4];
    do { cell[s++]=(b+C)*M+a+C; int p,q; image(a,b,&p,&q); a=p; b=q; } while(a!=x || b!=y);
    int ok=1;
    for(int i=0;i<s;i++) for(int j=0;j<i;j++){ int e=cell[i]-cell[j]; if(e==1||e==-1||e==M||e==-M) ok=0; }
    if(kind==VC && x==0 && y<0) ok=0;            /* the root is the lowest cell on the axis */
    allowed[c]=ok;
    own[c]=0;
    for(int i=0;i<s;i++){ int e=cell[i]-c; if(e==M+1) own[c]|=1; if(e==M-1) own[c]|=2; if(e==-M-1) own[c]|=4; if(e==-M+1) own[c]|=8; }
    for(int i=0;i<s;i++){ orep[cell[i]]=c; osz[cell[i]]=s;
      for(int j=0;j<s;j++) ocell[cell[i]][j]=cell[j]; }
  }
}
static int neighbours(Th *t, int r, int *nb){
  static const int step[4]={1,-1,M,-M};
  int m=0;
  for(int i=0;i<osz[r];i++) for(int k=0;k<4;k++){
    int d=ocell[r][i]+step[k], q=orep[d];
    if(t->occ[d] || t->reach[q] || !allowed[q]) continue;
    t->reach[q]=1; nb[m++]=q; }
  return m;
}
static inline int corner(const unsigned char *occ, int r){
  static const int dg[4]={M+1,M-1,-M-1,-M+1}, s1[4]={1,-1,-1,1}, s2[4]={M,M,-M,-M};
  for(int k=0;k<4;k++)
    if((occ[r+dg[k]] || (own[r]>>k&1)) && !occ[r+s1[k]] && !occ[r+s2[k]]) return 1;
  return 0;
}
static void rec(Th *t, int *U, int nu, int size){
  int *V=U+nu+4;
  const unsigned char *occ=t->occ;
  while(nu>0){
    int r=U[--nu], n=size+osz[r];
    if(n>N || occ[r+1]+occ[r-1]+occ[r+M]+occ[r-M]!=1) continue;
    if(corner(occ,r)) continue;
    if(n+minorb>N){ t->cnt[n]++; continue; }     /* cannot grow further (here n > K) */
    if(size<K){
      if(n>=K){
        if(t->task++ != t->mine) continue;
        if(now()>t_limit) __atomic_store_n(&stopped,1,__ATOMIC_RELAXED);
        t->mine = __atomic_load_n(&stopped,__ATOMIC_RELAXED) ? ~0ULL : __atomic_fetch_add(&nexttask,1,__ATOMIC_RELAXED);
        t->cnt[n]++;
      } else if(t->tid==0) t->cnt[n]++;
    } else t->cnt[n]++;
    for(int i=0;i<osz[r];i++) t->occ[ocell[r][i]]=1;
    int nb[16], m=neighbours(t,r,nb);
    memcpy(V, U, sizeof(int)*(size_t)nu);
    memcpy(V+nu, nb, sizeof(int)*(size_t)m);
    rec(t, V, nu+m, n);
    for(int i=0;i<m;i++) t->reach[nb[i]]=0;
    for(int i=0;i<osz[r];i++) t->occ[ocell[r][i]]=0;
  }
}
static void *worker(void *arg){
  Th *t=arg;
  int *U=malloc(sizeof(int)*(MAXN+4)*(8*MAXN)), root=orep[C*M+C];
  t->mine=__atomic_fetch_add(&nexttask,1,__ATOMIC_RELAXED);
  if(t->tid==0) t->cnt[osz[root]]++;
  t->reach[root]=1;
  for(int i=0;i<osz[root];i++) t->occ[ocell[root][i]]=1;
  int m=neighbours(t,root,U);
  rec(t,U,m,osz[root]);
  free(U); return NULL;
}
/* counts for one kind; returns 0 if the time limit stopped it */
static int count(int k, u64 *out){
  kind=k; setup(); nexttask=0;
  Th **th=malloc(sizeof(Th*)*T); pthread_t *id=malloc(sizeof(pthread_t)*T);
  for(int i=0;i<T;i++){ th[i]=calloc(1,sizeof(Th)); th[i]->tid=i; pthread_create(&id[i],NULL,worker,th[i]); }
  memset(out,0,sizeof(u64)*(MAXN+1));
  for(int i=0;i<T;i++){ pthread_join(id[i],NULL); for(int n=0;n<=MAXN;n++) out[n]+=th[i]->cnt[n]; free(th[i]); }
  free(th); free(id);
  return !stopped;
}
static u128 parse(const char *s){ u128 v=0; for(;*s;s++) v=v*10+(unsigned)(*s-'0'); return v; }
static const char *str(u128 v, char *b){ char *p=b+49; *p=0; do { *--p='0'+(int)(v%10); v/=10; } while(v); return p; }

int main(int argc, char **argv){
  int last = argc>1 ? atoi(argv[1]) : 44;
  double minutes = argc>2 ? atof(argv[2]) : 38;
  T = argc>3 ? atoi(argv[3]) : (int)sysconf(_SC_NPROCESSORS_ONLN);
  if(last<28 || last>MAXN || T<1){ fprintf(stderr,"LAST_N must be 28..%d\n",MAXN); return 1; }
  clock_gettime(CLOCK_MONOTONIC,&t_start); t_limit=60*minutes;
  int stage[4], ns=0;
  if(last>36) stage[ns++]=36;
  if(last>40) stage[ns++]=40;
  stage[ns++]=last;
  static u64 c[NKIND][MAXN+1], prev[NKIND][MAXN+1];
  int prevN=0; double tprev=0;
  printf("symtree_sap: up to n = %d, %d threads, time limit %.0f min\n", last, T, minutes); fflush(stdout);
  for(int i=0;i<ns;i++){
    N=stage[i];
    if(prevN){
      double est=tprev; for(int n=prevN;n<N;n++) est*=1.95;     /* measured growth is about 1.85 per n */
      if(now()+est>t_limit){
        printf("n = %d would need about %.0f min, too long for the limit; ", N, est/60);
        while(N>prevN && now()+est>t_limit){ N--; est/=1.95; }
        if(N==prevN){ printf("stopping here.\n"); break; }
        printf("going to n = %d instead.\n", N); ns=i+1;
      }
      printf("stage n <= %d: expected at most %.1f min\n", N, est/60); fflush(stdout);
    }
    double t0=now();
    for(int k=0;k<NKIND;k++){
      double t1=now();
      if(!count(k,c[k])){ printf("Time limit reached: stage n <= %d abandoned. Results for n <= %d are saved.\n",N,prevN); return 2; }
      printf("  %-16s %7.1f s\n", kname[k], now()-t1); fflush(stdout);
    }
    tprev=now()-t0;
    /* check: agreement with the previous stage */
    int ok = 1;
    for(int k=0;k<NKIND;k++) for(int n=1;n<=prevN;n++) if(c[k][n]!=prev[k][n]) ok=0;
    FILE *f=fopen("results-symtree-sap.txt","w"), *b=fopen("b350030.txt","w");
    if(!f||!b){ perror("output"); return 1; }
    fprintf(f,"# n R90 R180 V D fixed(A006725) free(A350030)\n");
    char b1[50], b2[50];
    for(int n=1;n<=N;n++){
      u64 h=c[R180C][n]+2*c[R180E][n], v=c[VC][n]+c[VE][n];
      u128 fx=parse(A006725[n]), s=fx+2*(u128)c[R90][n]+h+2*(u128)v+2*(u128)c[DIAG][n];
      if(s%8) ok=0;
      fprintf(f,"%d %llu %llu %llu %llu %s %s\n",n,c[R90][n],h,v,c[DIAG][n],str(fx,b1),str(s/8,b2));
      fprintf(b,"%d %s\n",n,str(s/8,b2));
    }
    fclose(f); fclose(b);
    printf("stage n <= %d done in %.1f min (total %.1f min): checks %s, results saved\n", N, tprev/60, now()/60, ok?"ok":"FAILED"); fflush(stdout);
    if(!ok) return 1;
    memcpy(prev,c,sizeof c); prevN=N;
  }
  printf("FINISHED: A350030 up to n = %d, %.1f min in total.\n", prevN, now()/60);
  return 0;
}

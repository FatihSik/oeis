/* tm.c: independent count of perfect matchings of the k-twisted N x N torus (A399400) by transfer matrix.
   Rows j = 0..N-1. State = set of vertices of row j matched upward (to row j+1; for j = N-1, through the
   twisted seam to row 0, vertex i -> i+k). For a row entered with set a (matched from below), choose the set b
   (matched upward), disjoint from a; the rest of the row must be covered by horizontal edges of the N-cycle.
   Count = sum over s0 of [paths of N transitions from rot_k(s_end) ... ] computed as: for each start set s0 of
   row-0 vertices matched from below, run N transitions and read off the end state s with rot_k(s) = s0.
   usage: tm N k  (N >= 4 even)   prints the count (unsigned 128-bit). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
static int N;
static int cyc_ways(unsigned F){ /* perfect matchings of the N-cycle restricted to vertex set F */
  unsigned full=(1u<<N)-1; if(F==0) return 1;
  if(F==full) return 2;
  /* rotate so that bit 0 is not in F, then the free vertices form paths; each run must be even */
  int z=0; while(F>>z&1) z++;
  int run=0;
  for(int t=1;t<=N;t++){int i=(z+t)%N; if(F>>i&1) run++; else { if(run&1) return 0; run=0; }}
  return 1;
}
int main(int argc,char**argv){
  N=atoi(argv[1]); int K=atoi(argv[2]); unsigned S=1u<<N, full=S-1;
  /* transitions a -> b with weight */
  int *off=calloc(S+1,sizeof(int)); int cap=1<<20,cnt=0; unsigned *to=malloc(cap*4); unsigned char *wt=malloc(cap);
  for(unsigned a=0;a<S;a++){ off[a]=cnt; unsigned rest=full&~a;
    for(unsigned b=rest;;b=(b-1)&rest){ int w=cyc_ways(rest&~b); if(w){ if(cnt==cap){cap*=2;to=realloc(to,cap*4);wt=realloc(wt,cap);} to[cnt]=b; wt[cnt]=w; cnt++; } if(b==0)break; }
  }
  off[S]=cnt;
  u128 *v=malloc(S*sizeof(u128)),*nv=malloc(S*sizeof(u128)); u128 total=0;
  for(unsigned s0=0;s0<S;s0++){
    memset(v,0,S*sizeof(u128)); v[s0]=1;
    for(int r=0;r<N;r++){ memset(nv,0,S*sizeof(u128));
      for(unsigned a=0;a<S;a++) if(v[a]) for(int e=off[a];e<off[a+1];e++) nv[to[e]]+=v[a]*wt[e];
      u128*t=v;v=nv;nv=t; }
    /* end state s: vertex i of row N-1 goes up to vertex (i+K)%N of row 0, which must be exactly s0 */
    for(unsigned s=0;s<S;s++) if(v[s]){ unsigned r=0; for(int i=0;i<N;i++) if(s>>i&1) r|=1u<<((i+K)%N); if(r==s0) total+=v[s]; }
  }
  char buf[64]; int p=63; buf[p]=0; if(total==0) buf[--p]='0'; while(total){buf[--p]='0'+(int)(total%10); total/=10;}
  printf("%s\n",buf+p); return 0;
}

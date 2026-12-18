/* polytree.c: count tree-shaped polyominoes (OEIS A131482): polyominoes whose cells, joined when
   they share an edge, form a tree. Derived from polyavoid.c (A401400-A401403), which counts
   polyominoes avoiding a tetromino; pattern "tree" is the only change.

   Being a tree is preserved when cells are removed from the end of Redelmeier's construction and
   fails as soon as a new cell touches two cells already present (the two are already joined, so the
   new cell closes a cycle). So a cell is added only if exactly one of its four neighbours is
   occupied, and the search visits tree-shaped polyominoes only.

   The original description of polyavoid.c follows.

   Method: Redelmeier's algorithm for fixed polyominoes. Containing a copy of the tetromino is
   monotone (every polyomino grown from one that contains it also contains it), so a cell whose
   addition completes a copy is skipped together with its whole subtree. Free polyominoes are
   counted with Burnside's lemma over the 8 symmetries of the square: for every polyomino reached,
   the program records which of the 8 symmetries map it to a translate of itself, and
   free(n) = (sum over symmetries g of #{fixed polyominoes invariant under g}) / 8.
   A "copy" is any rotation or reflection of the tetromino.

   Parallel: the search tree is cut at size K; subtrees rooted at size K are dealt round-robin to
   threads (task i goes to thread i mod T).

   usage: polyavoid PATTERN N THREADS [K]     PATTERN = none | O | T | S | I
   output: lines "n fixed free" for n = 1..N, plus the per-symmetry counts.                    */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <time.h>

typedef unsigned long long u64;
static int N, T, K;
static int W, H;                     /* grid width/height; cell id = y*W + x */
static int OX;                       /* x offset so that x in [-(N-1), N-1] maps to [1, 2N-1] */
static int npat; static int pat[64][3];  /* each placement: offsets of the 3 other cells */

/* tetromino shapes as cell lists */
static const int SH_O[4][2]={{0,0},{1,0},{0,1},{1,1}};
static const int SH_T[4][2]={{0,0},{1,0},{2,0},{1,1}};
static const int SH_S[4][2]={{0,0},{1,0},{1,1},{2,1}};
static const int SH_I[4][2]={{0,0},{1,0},{2,0},{3,0}};

static void make_patterns(const int sh[4][2]){
  /* all 8 images under the square's symmetries; for each cell of each image, the offsets of the
     other three cells relative to it. Duplicate placements are harmless but removed. */
  int seen[64][3]; npat=0;
  for(int g=0; g<8; g++){
    int c[4][2];
    for(int i=0;i<4;i++){ int x=sh[i][0], y=sh[i][1], a,b;
      switch(g){case 0:a=x;b=y;break;case 1:a=-y;b=x;break;case 2:a=-x;b=-y;break;case 3:a=y;b=-x;break;
                case 4:a=-x;b=y;break;case 5:a=x;b=-y;break;case 6:a=y;b=x;break;default:a=-y;b=-x;}
      c[i][0]=a; c[i][1]=b; }
    for(int i=0;i<4;i++){
      int o[3], k=0;
      for(int j=0;j<4;j++) if(j!=i) o[k++]=(c[j][1]-c[i][1])*W + (c[j][0]-c[i][0]);
      /* sort the three offsets so duplicates can be detected */
      for(int a=0;a<3;a++) for(int b=a+1;b<3;b++) if(o[b]<o[a]){int t=o[a];o[a]=o[b];o[b]=t;}
      int dup=0; for(int p=0;p<npat;p++) if(seen[p][0]==o[0]&&seen[p][1]==o[1]&&seen[p][2]==o[2]) dup=1;
      if(!dup){ for(int a=0;a<3;a++){seen[npat][a]=o[a]; pat[npat][a]=o[a];} npat++; }
    }
  }
}

typedef struct {
  unsigned char *occ, *reach;        /* occ: in polyomino; reach: already in some untried set */
  int *cx, *cy;                      /* cells of the current polyomino */
  int size, minx, maxx, maxy;        /* bounding box (miny is always 0) */
  u64 *cnt;                          /* cnt[n*8+g]: polyominoes of size n invariant under symmetry g */
  int tid; u64 task;                 /* task counter at depth K */
} St;

static int TREE;
static inline int forbidden(St *s, int c){
  if(TREE) return (s->occ[c+1] + s->occ[c-1] + s->occ[c+W] + s->occ[c-W]) >= 2;
  for(int p=0;p<npat;p++){
    if(s->occ[c+pat[p][0]] && s->occ[c+pat[p][1]] && s->occ[c+pat[p][2]]) return 1;
  }
  return 0;
}

static inline void record(St *s){
  int n=s->size; u64 *cn=s->cnt+(size_t)n*8; cn[0]++;
  int w=s->maxx-s->minx, h=s->maxy;            /* width-1, height-1 */
  for(int g=1; g<8; g++){
    int square = (g==1||g==3||g==6||g==7);
    if(square && w!=h) continue;
    int ok=1;
    for(int i=0;i<n && ok;i++){
      int x=s->cx[i]-s->minx, y=s->cy[i], a, b;   /* coordinates within the bounding box */
      switch(g){case 1:a=h-y;b=x;break;case 2:a=w-x;b=h-y;break;case 3:a=y;b=w-x;break;
                case 4:a=w-x;b=y;break;case 5:a=x;b=h-y;break;case 6:a=y;b=x;break;default:a=h-y;b=w-x;}
      if(!s->occ[b*W + (a+s->minx+OX)]) ok=0;
    }
    if(ok) cn[g]++;
  }
}

static void rec(St *s, int *U, int nu){
  /* U[0..nu) is this level's untried set, consumed from the end. A child gets its own copy (the
     remaining untried cells plus the new neighbours), placed just after this level's array. */
  int *C = U + nu + 4;
  while(nu>0){
    int c = U[--nu];
    if(forbidden(s,c)) continue;
    int xi=c%W, y=c/W, x=xi-OX;
    s->occ[c]=1; s->cx[s->size]=x; s->cy[s->size]=y; s->size++;
    int ominx=s->minx, omaxx=s->maxx, omaxy=s->maxy;
    if(x<s->minx) s->minx=x;
    if(x>s->maxx) s->maxx=x;
    if(y>s->maxy) s->maxy=y;
    int descend = 1;
    if(s->size==K){ descend = ((s->task++) % (u64)T) == (u64)s->tid; }
    if(s->size<=K){ if(s->tid==0) record(s); }
    else record(s);
    if(descend && s->size<N){
      int nb[4], m=0;
      int nx[4]={x+1,x-1,x,x}, ny[4]={y,y,y+1,y-1};
      for(int j=0;j<4;j++){
        int a=nx[j], b=ny[j];
        if(b<0 || (b==0 && a<0)) continue;          /* only cells after the origin in (y, x) order */
        int d=b*W + a+OX;
        if(s->reach[d] || s->occ[d]) continue;
        s->reach[d]=1; nb[m++]=d; }
      memcpy(C, U, sizeof(int)*(size_t)nu);
      for(int j=0;j<m;j++) C[nu+j]=nb[j];
      rec(s, C, nu+m);
      for(int j=0;j<m;j++) s->reach[nb[j]]=0;
    }
    s->size--; s->occ[c]=0; s->minx=ominx; s->maxx=omaxx; s->maxy=omaxy;
  }
}

static void *worker(void *arg){
  St *s=(St*)arg;
  int origin = 0*W + OX;           /* cell (0,0) */
  int *U = malloc(sizeof(int)*(size_t)(4*N+16)*(size_t)(N+4));
  s->size=0; s->minx=0; s->maxx=0; s->maxy=0; s->task=0;
  s->reach[origin]=1; U[0]=origin;
  rec(s, U, 1);
  free(U); return NULL;
}

int main(int argc, char **argv){
  if(argc<4){ fprintf(stderr,"usage: %s PATTERN N THREADS [K]\n",argv[0]); return 1; }
  N=atoi(argv[2]); T=atoi(argv[3]); K = argc>4 ? atoi(argv[4]) : (N>12 ? 9 : 1);
  if(K>N) K=N;
  if(K<1) K=1;
  W = 2*N+4; H = N+3; OX = N+1;
  /* bottom padding row: cells with y<0 are never occupied; shift everything up by one row */
  char *p=argv[1];
  if(!strcmp(p,"O")) make_patterns(SH_O); else if(!strcmp(p,"T")) make_patterns(SH_T);
  else if(!strcmp(p,"S")) make_patterns(SH_S); else if(!strcmp(p,"I")) make_patterns(SH_I);
  else if(!strcmp(p,"none")) npat=0; else if(!strcmp(p,"tree")){ npat=0; TREE=1; } else { fprintf(stderr,"bad pattern\n"); return 1; }
  struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  St *st=calloc(T,sizeof(St)); pthread_t *th=malloc(sizeof(pthread_t)*T);
  size_t G=(size_t)W*(H+10);
  for(int t=0;t<T;t++){
    st[t].occ=calloc(G,1); st[t].reach=calloc(G,1);
    /* pad with a guard row below: pointer arithmetic keeps negative-offset reads inside the buffer */
    st[t].occ += 4*W; st[t].reach += 4*W;
    st[t].cx=malloc(sizeof(int)*(N+1)); st[t].cy=malloc(sizeof(int)*(N+1));
    st[t].cnt=calloc((size_t)(N+1)*8,sizeof(u64)); st[t].tid=t;
    pthread_create(&th[t],NULL,worker,&st[t]);
  }
  u64 *tot=calloc((size_t)(N+1)*8,sizeof(u64));
  for(int t=0;t<T;t++){ pthread_join(th[t],NULL); for(size_t i=0;i<(size_t)(N+1)*8;i++) tot[i]+=st[t].cnt[i]; }
  clock_gettime(CLOCK_MONOTONIC,&t1);
  double secs=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
  printf("# pattern %s, N=%d, threads=%d, K=%d, %.1f s\n", p, N, T, K, secs);
  int ok=1;
  for(int n=1;n<=N;n++){
    u64 s=0; for(int g=0;g<8;g++) s+=tot[(size_t)n*8+g];
    if(s%8) ok=0;
    printf("%d %llu %llu   sym:", n, tot[(size_t)n*8], s/8);
    for(int g=1;g<8;g++) printf(" %llu", tot[(size_t)n*8+g]);
    printf("\n");
  }
  if(!ok) printf("# WARNING: Burnside sum not divisible by 8\n");
  return 0;
}

/* symtree.c: count the fixed tree-shaped polyominoes that are invariant under each symmetry of the
   square, and from them the free tree-shaped polyominoes (OEIS A131482) by Burnside's lemma:

     free(n) = (fixed(n) + 2*R90(n) + R180(n) + 2*V(n) + 2*D(n)) / 8

   fixed(n) is A066158(n) (terms from I. Jensen's paper, see that entry); R90, R180, V, D are the
   numbers of fixed tree-shaped polyominoes invariant under a quarter turn, a half turn, a
   reflection in a vertical line and a reflection in a diagonal. Only the last four are computed
   here, which is far cheaper than enumerating all fixed polyominoes (polytree.c does that).

   Why the search is complete. A symmetry g of a tree-shaped polyomino is an automorphism of a finite
   tree, so it fixes a cell or swaps the two ends of an edge:
     half turn     centre is a cell (n odd) or the midpoint of an edge (n even; horizontal and
                   vertical edges give equal counts, so one is counted and doubled)
     quarter turn  centre is a cell
     vertical      the axis runs through a column of cells, whose occupied cells are consecutive
                   (the fixed cells of a tree automorphism form a subtree); the lowest one is the
                   root. Or the axis runs between two columns and exactly one edge crosses it.
     diagonal      exactly one cell lies on the axis (fixed cells form a subtree, and cells on a
                   diagonal are not adjacent)
   In each case the polyomino is grown from its root by whole orbits of g (Redelmeier's algorithm on
   the orbits). An orbit is added only if the number of new edges equals the number of new cells,
   that is, if the result is still a tree; once this fails it fails for every larger polyomino.

   cc -O3 -o symtree symtree.c && ./symtree 27
   output: n R90 R180 V D, then fixed(n) and free(n) for n <= 27.                               */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned long long u64;
enum { M = 96, C = 48, MAXN = 40 };              /* grid M x M, origin at (C, C) */

static const u64 A066158[28] = {0,
  1ULL,2ULL,6ULL,18ULL,55ULL,174ULL,570ULL,1908ULL,6473ULL,22202ULL,76886ULL,268352ULL,942651ULL,
  3329608ULL,11817582ULL,42120340ULL,150682450ULL,540832274ULL,1946892842ULL,7027047848ULL,
  25424079339ULL,92185846608ULL,334925007128ULL,1219054432490ULL,4444545298879ULL,
  16229462702152ULL,59347661054364ULL};

enum { R180C, R180E, R90, VC, VE, DIAG };
static int N, kind;
static unsigned char occ[M*M], reach[M*M];       /* reach is indexed by orbit representative */
static int osz[M*M], ocell[M*M][4], orep[M*M];   /* orbit size, cells, representative */
static u64 cnt[MAXN+1];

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
static int adjacent(int c, int d){ int e=c-d; return e==1||e==-1||e==M||e==-M; }

static int keeps_tree(int r){
  int e=0, s=osz[r];
  for(int i=0;i<s;i++){
    int c=ocell[r][i];
    e += occ[c+1]+occ[c-1]+occ[c+M]+occ[c-M];
    for(int j=0;j<i;j++) e += adjacent(c, ocell[r][j]);
  }
  return e==s;
}

static void rec(int *U, int nu, int size){
  int *V=U+nu+4;
  while(nu>0){
    int r=U[--nu], s=osz[r];
    if(size+s>N || (size>0 && !keeps_tree(r))) continue;
    for(int i=0;i<s;i++) occ[ocell[r][i]]=1;
    cnt[size+s]++;
    int nb[16], m=0;
    static const int step[4]={1,-1,M,-M};
    for(int i=0;i<s;i++) for(int k=0;k<4;k++){
      int d=ocell[r][i]+step[k], q=orep[d];
      if(occ[d] || reach[q]) continue;
      if(kind==VC && d%M==C && d/M<C) continue;  /* the root is the lowest cell on the axis */
      reach[q]=1; nb[m++]=q; }
    memcpy(V, U, sizeof(int)*(size_t)nu);
    memcpy(V+nu, nb, sizeof(int)*(size_t)m);
    rec(V, nu+m, size+s);
    for(int i=0;i<m;i++) reach[nb[i]]=0;
    for(int i=0;i<s;i++) occ[ocell[r][i]]=0;
  }
}

static void count(int k, u64 *out){
  kind=k; memset(occ,0,sizeof occ); memset(reach,0,sizeof reach); memset(cnt,0,sizeof cnt);
  for(int c=0;c<M*M;c++){ osz[c]=0; orep[c]=0; }
  for(int y=-C+4;y<C-4;y++) for(int x=-C+4;x<C-4;x++){
    int c=(y+C)*M+x+C; if(osz[c]) continue;
    int a=x, b=y, s=0, cell[4];
    do { cell[s++]=(b+C)*M+a+C; int p,q; image(a,b,&p,&q); a=p; b=q; } while(a!=x || b!=y);
    for(int i=0;i<s;i++){ orep[cell[i]]=c; osz[cell[i]]=s;
      for(int j=0;j<s;j++) ocell[cell[i]][j]=cell[j]; }
  }
  static int U[(MAXN+4)*(8*MAXN)];
  int root=orep[C*M+C]; reach[root]=1; U[0]=root;
  rec(U, 1, 0);
  memcpy(out, cnt, sizeof cnt);
}

int main(int argc, char **argv){
  N = argc>1 ? atoi(argv[1]) : 27;
  if(N<1 || N>MAXN){ fprintf(stderr,"N must be 1..%d\n",MAXN); return 1; }
  u64 rc[MAXN+1], re[MAXN+1], q[MAXN+1], vc[MAXN+1], ve[MAXN+1], d[MAXN+1];
  count(R180C,rc); count(R180E,re); count(R90,q); count(VC,vc); count(VE,ve); count(DIAG,d);
  printf("# n R90 R180 V D fixed free\n");
  for(int n=1;n<=N;n++){
    u64 h=rc[n]+2*re[n], v=vc[n]+ve[n];
    printf("%d %llu %llu %llu %llu", n, q[n], h, v, d[n]);
    if(n<=27){
      u64 s=A066158[n]+2*q[n]+h+2*v+2*d[n];
      printf(" %llu %llu%s", A066158[n], s/8, s%8 ? "  NOT DIVISIBLE BY 8" : "");
    }
    printf("\n");
  }
  return 0;
}

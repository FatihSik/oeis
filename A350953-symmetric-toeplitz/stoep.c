/* stoep.c: extremal determinants and permanents of symmetric Toeplitz matrices whose diagonals
   carry a given set of values.

   The n X n symmetric Toeplitz matrix T(r) has the entry r_|i-j| at (i,j). SET fixes which first
   rows r = (r_0, ..., r_{n-1}) are allowed:
     int1     r is a permutation of 1..n
     prime    r is a permutation of the first n primes
     int0     r is a permutation of 0..n-1
     d1int    r_0 = 1 and (r_1, ..., r_{n-1}) is a permutation of 1..n-1
     d0int    r_0 = 0 and (r_1, ..., r_{n-1}) is a permutation of 1..n-1
     d1prime  r_0 = 1 and (r_1, ..., r_{n-1}) is a permutation of the first n-1 primes
     d0prime  r_0 = 0 and (r_1, ..., r_{n-1}) is a permutation of the first n-1 primes

   det:  every det T(r) is computed exactly, as residues modulo two primes just below 2^62 joined by
         the Chinese remainder theorem (the program checks that Hadamard's bound is far below half the
         modulus, so the signed value is exact). The residues come from the Levinson-Durbin recursion
         run along a depth-first search over r_0, r_1, ...: the leading k X k block T_k depends only
         on r_0..r_{k-1} and det T_{k+1} = det T_k * E_k, so each new r_k costs O(k). Where a leading
         block is singular mod p the recursion restarts deeper down from a direct solve, and a leaf
         without a valid recursion is done by Gaussian elimination mod p.
         Output: the minimum and maximum determinant, the maximum absolute value and the minimum
         nonzero absolute value, each with the lexicographically first row reaching it.
   perm: Glynn's formula with a Gray code, summed exactly in 192-bit integer arithmetic.
         Output: the minimum and maximum permanent, each with the lexicographically first row.

   The search is split into tasks by the first free entries; finished tasks are appended to a log
   file, so an interrupted run resumes where it stopped.

   usage: stoep det|perm SET N THREADS [LOGFILE]
          stoep selftest                                                                      */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <time.h>
#include <math.h>

typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128; typedef __int128 i128;
#define MAXN 18

/* ---------- modular arithmetic: Montgomery form modulo odd p < 2^62 ---------- */
typedef struct { u64 p, pinv, r2, one; } Mod;
static Mod MP[2];
static inline u64 mmul(const Mod *m, u64 a, u64 b){
  u128 t=(u128)a*b; u64 q=(u64)t*m->pinv; u64 u=(u64)((t+(u128)q*m->p)>>64);
  return u>=m->p ? u-m->p : u; }
static inline u64 madd(const Mod *m, u64 a, u64 b){ u64 s=a+b; return s>=m->p ? s-m->p : s; }
static inline u64 msub(const Mod *m, u64 a, u64 b){ return a>=b ? a-b : a+m->p-b; }
static u64 tomont(const Mod *m, i64 x){
  u64 v = x>=0 ? (u64)x % m->p : (m->p - ((u64)(-x) % m->p)) % m->p;
  return mmul(m, v, m->r2); }
static u64 frommont(const Mod *m, u64 a){ return mmul(m, a, 1); }
static u64 mpowm(const Mod *m, u64 a, u64 e){ u64 r=m->one; while(e){ if(e&1) r=mmul(m,r,a); a=mmul(m,a,a); e>>=1; } return r; }
static inline u64 minv(const Mod *m, u64 a){ return mpowm(m, a, m->p-2); }

static u64 mulmod_plain(u64 a, u64 b, u64 p){ return (u64)((u128)a*b % p); }
static u64 powmod_plain(u64 a, u64 e, u64 p){ u64 r=1; a%=p; while(e){ if(e&1) r=mulmod_plain(r,a,p); a=mulmod_plain(a,a,p); e>>=1; } return r; }
static int is_prime64(u64 n){
  if(n<2) return 0;
  static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%sp[i]==0) return n==sp[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){
    u64 x=powmod_plain(sp[i],d,n);
    if(x==1||x==n-1) continue;
    int comp=1;
    for(int r=1;r<s;r++){ x=mulmod_plain(x,x,n); if(x==n-1){ comp=0; break; } }
    if(comp) return 0;
  }
  return 1;
}
static void setup_mod(Mod *m, u64 p){
  m->p=p; u64 x=p; for(int i=0;i<6;i++) x*=2-p*x;   /* x = p^-1 mod 2^64 */
  m->pinv=(u64)0-x;
  u64 r=(u64)(((u128)1<<64)%p); m->one=r; m->r2=(u64)((u128)r*r%p);
}

/* ---------- problem definition ---------- */
static int N, NT, DET;              /* size, threads, det (1) or perm (0) */
static char SETNAME[16];
static int FIX0=-1;                 /* fixed r_0 value, or -1 */
static int FIRST;                   /* first free position (0 or 1) */
static int NV; static int VALS[MAXN];   /* the values to permute into positions FIRST..N-1 */
static int TL;                      /* task prefix length */
static u64 NTASK;

static int nth_primes(int k, int *out){ int c=0; for(int x=2;c<k;x++){ int pr=1; for(int d=2;d*d<=x;d++) if(x%d==0){pr=0;break;} if(pr) out[c++]=x; } return c; }

static int setup_set(const char *set, int n){
  strncpy(SETNAME,set,15); FIX0=-1; FIRST=0;
  if(!strcmp(set,"int1")){ NV=n; for(int i=0;i<n;i++) VALS[i]=i+1; }
  else if(!strcmp(set,"int0")){ NV=n; for(int i=0;i<n;i++) VALS[i]=i; }
  else if(!strcmp(set,"prime")){ NV=n; nth_primes(n,VALS); }
  else if(!strcmp(set,"d1int")||!strcmp(set,"d0int")){ FIX0=(set[1]=='1'); FIRST=1; NV=n-1; for(int i=0;i<n-1;i++) VALS[i]=i+1; }
  else if(!strcmp(set,"d1prime")||!strcmp(set,"d0prime")){ FIX0=(set[1]=='1'); FIRST=1; NV=n-1; nth_primes(n-1,VALS); }
  else return 0;
  return 1;
}

/* ---------- results ---------- */
typedef struct {
  int have; u64 leaves;
  i128 mn, mx, mnabs; int wmn[MAXN], wmx[MAXN], wmnabs[MAXN]; int havenz;   /* det */
  u128 pmn, pmx; int wpmn[MAXN], wpmx[MAXN];                                 /* perm */
} Res;

static void res_init(Res *r){ memset(r,0,sizeof *r); }
static void res_merge(Res *a, const Res *b){   /* b comes after a in lexicographic order */
  if(!b->have) return;
  a->leaves += b->leaves;
  if(!a->have){ u64 l=a->leaves; *a=*b; a->leaves=l; return; }
  if(DET){
    if(b->mn < a->mn){ a->mn=b->mn; memcpy(a->wmn,b->wmn,sizeof a->wmn); }
    if(b->mx > a->mx){ a->mx=b->mx; memcpy(a->wmx,b->wmx,sizeof a->wmx); }
    if(b->havenz && (!a->havenz || b->mnabs < a->mnabs)){ a->mnabs=b->mnabs; memcpy(a->wmnabs,b->wmnabs,sizeof a->wmnabs); a->havenz=1; }
  } else {
    if(b->pmn < a->pmn){ a->pmn=b->pmn; memcpy(a->wpmn,b->wpmn,sizeof a->wpmn); }
    if(b->pmx > a->pmx){ a->pmx=b->pmx; memcpy(a->wpmx,b->wpmx,sizeof a->wpmx); }
  }
}

static char *i128str(i128 v, char *buf){
  char t[64]; int k=0, neg=v<0; u128 u = neg ? (u128)(-v) : (u128)v;
  do { t[k++]='0'+(int)(u%10); u/=10; } while(u);
  int j=0; if(neg) buf[j++]='-'; while(k) buf[j++]=t[--k]; buf[j]=0; return buf; }
static char *u128str(u128 u, char *buf){ return i128str((i128)u, buf); }
static i128 parse_i128(const char *s){ int neg=0; if(*s=='-'){neg=1;s++;} i128 v=0; while(*s>='0'&&*s<='9') v=v*10+(*s++-'0'); return neg?-v:v; }
static void rowstr(const int *w, char *buf){ int j=0; for(int i=0;i<N;i++) j+=sprintf(buf+j, i?",%d":"%d", w[i]); }
static void parse_row(const char *s, int *w){ for(int i=0;i<N;i++){ w[i]=atoi(s); while(*s && *s!=',') s++; if(*s) s++; } }

/* ---------- exact determinant mod p by Gaussian elimination (rarely used) ---------- */
static inline u64 smod(int v, u64 p){ return v>=0 ? (u64)v%p : (p-(u64)(-(i64)v)%p)%p; }
static u64 gauss_det_mod(u64 p, u64 A[MAXN][MAXN], int n){
  u64 d=1;
  for(int c=0;c<n;c++){
    int piv=-1; for(int r=c;r<n;r++) if(A[r][c]){ piv=r; break; }
    if(piv<0) return 0;
    if(piv!=c){ for(int k=0;k<n;k++){ u64 t=A[c][k]; A[c][k]=A[piv][k]; A[piv][k]=t; } d=(p-d)%p; }
    d=mulmod_plain(d,A[c][c],p);
    u64 iv=powmod_plain(A[c][c],p-2,p);
    for(int r=c+1;r<n;r++) if(A[r][c]){
      u64 f=mulmod_plain(A[r][c],iv,p);
      for(int k=c;k<n;k++) A[r][k]=(A[r][k] + p - mulmod_plain(f,A[c][k],p))%p;
    }
  }
  return d;
}
/* solve T_k x = (r_1..r_k) mod p; returns 0 if T_k is singular mod p, else fills x[1..k] and det */
static int gauss_solve_mod(u64 p, const int *r, int k, u64 *x, u64 *det){
  u64 A[MAXN][MAXN+1];
  for(int i=0;i<k;i++){ for(int j=0;j<k;j++) A[i][j]=smod(r[abs(i-j)],p); A[i][k]=smod(r[i+1],p); }
  u64 d=1;
  for(int c=0;c<k;c++){
    int piv=-1; for(int rr=c;rr<k;rr++) if(A[rr][c]){ piv=rr; break; }
    if(piv<0) return 0;
    if(piv!=c){ for(int q=0;q<=k;q++){ u64 t=A[c][q]; A[c][q]=A[piv][q]; A[piv][q]=t; } d=(p-d)%p; }
    d=mulmod_plain(d,A[c][c],p);
    u64 iv=powmod_plain(A[c][c],p-2,p);
    for(int q=c;q<=k;q++) A[c][q]=mulmod_plain(A[c][q],iv,p);
    for(int rr=0;rr<k;rr++) if(rr!=c && A[rr][c]){
      u64 f=A[rr][c]; for(int q=c;q<=k;q++) A[rr][q]=(A[rr][q]+p-mulmod_plain(f,A[c][q],p))%p; }
  }
  for(int i=0;i<k;i++) x[i+1]=A[i][k];
  *det=d; return 1;
}
static u64 det_full_mod(u64 p, const int *r, int n){
  u64 A[MAXN][MAXN];
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) A[i][j]=smod(r[abs(i-j)],p);
  return gauss_det_mod(p,A,n);
}

/* CRT of residues (in plain form) to the signed value in (-M/2, M/2] */
static u128 CRT_M; static u64 CRT_INV, CRT_INV_M;   /* inverse of p0 modulo p1 (plain, Montgomery) */
static u64 TM[2][64];                           /* small values 0..63 in Montgomery form */
static inline u64 vmont(int q, int v){ return (v>=0 && v<64) ? TM[q][v] : tomont(&MP[q], v); }
static inline i128 crt(u64 a0, u64 a1){
  u64 p0=MP[0].p, p1=MP[1].p;              /* p1 < p0 < 2 p1 */
  u64 b = a0>=p1 ? a0-p1 : a0;
  u64 t = mmul(&MP[1], a1>=b ? a1-b : a1+p1-b, CRT_INV_M);
  u128 x = (u128)a0 + (u128)t*p0;
  if(x > CRT_M/2) return (i128)x - (i128)CRT_M;
  return (i128)x;
}

/* ---------- per-thread search state ---------- */
typedef struct {
  int r[MAXN]; int used[MAXN];
  /* Levinson state at depth d (d entries r_0..r_{d-1} fixed): valid[d]; phi[q][d][j] = phi_{d-1,j};
     E[q][d] = E_{d-1}; det[q][d] = det T_d (Montgomery form); iv[q][d] = 1/E_{d-1} once computed. */
  int valid[MAXN+1]; int ivok[MAXN+1];
  u64 phi[2][MAXN+1][MAXN+1], E[2][MAXN+1], det[2][MAXN+1], iv[2][MAXN+1];
  u64 rm[2][MAXN];                     /* r_k in Montgomery form */
  Res res;
  /* leaves whose determinant is X / Y (mod each prime), divided in batches of BATCH */
  int nb; u64 BX[2][64], BY[2][64]; int BR[64][MAXN];
} St;
#define BATCH 64

static inline void record_det(St *s, i128 v, const int *row){
  int n=N; Res *R=&s->res; R->leaves++;
  if(!R->have){ R->have=1; R->mn=R->mx=v; memcpy(R->wmn,row,sizeof(int)*n); memcpy(R->wmx,row,sizeof(int)*n); }
  else {
    if(v<R->mn){ R->mn=v; memcpy(R->wmn,row,sizeof(int)*n); }
    if(v>R->mx){ R->mx=v; memcpy(R->wmx,row,sizeof(int)*n); }
  }
  if(v!=0){ i128 a = v<0 ? -v : v;
    if(!R->havenz || a<R->mnabs){ R->havenz=1; R->mnabs=a; memcpy(R->wmnabs,row,sizeof(int)*n); } }
}

/* divide the buffered numerators by their denominators with one inversion per prime (Montgomery's trick) */
static void flush(St *s){
  int k=s->nb; if(!k) return;
  u64 dv[2][64];
  for(int q=0;q<2;q++){
    const Mod *m=&MP[q]; u64 P[64];
    P[0]=s->BY[q][0]; for(int i=1;i<k;i++) P[i]=mmul(m,P[i-1],s->BY[q][i]);
    u64 inv=minv(m,P[k-1]);
    for(int i=k-1;i>0;i--){ u64 yi=mmul(m,inv,P[i-1]); inv=mmul(m,inv,s->BY[q][i]); dv[q][i]=frommont(m,mmul(m,s->BX[q][i],yi)); }
    dv[q][0]=frommont(m,mmul(m,s->BX[q][0],inv));
  }
  for(int i=0;i<k;i++) record_det(s, crt(dv[0][i],dv[1][i]), s->BR[i]);
  s->nb=0;
}

/* set state of depth d+1 from depth d, where r_d has just been placed (d >= 1), or depth 1 */
static void step(St *s, int d){
  for(int q=0;q<2;q++) s->rm[q][d]=vmont(q, s->r[d]);
  if(d==0){
    for(int q=0;q<2;q++){ s->det[q][0]=MP[q].one; s->E[q][1]=s->rm[q][0]; s->det[q][1]=s->rm[q][0]; }
    s->valid[1]=1; s->ivok[1]=0; return;
  }
  s->ivok[d+1]=0;
  int ok = s->valid[d];
  if(ok){
    if(!s->ivok[d]){
      for(int q=0;q<2;q++){ if(s->E[q][d]==0){ ok=0; break; } }
      if(ok){ for(int q=0;q<2;q++) s->iv[q][d]=minv(&MP[q], s->E[q][d]); s->ivok[d]=1; }
    }
  }
  if(ok){
    for(int q=0;q<2;q++){
      const Mod *m=&MP[q]; u64 *ph=s->phi[q][d], *nh=s->phi[q][d+1]; const u64 *rm=s->rm[q];
      u64 num=rm[d];
      for(int j=1;j<d;j++) num=msub(m,num,mmul(m,ph[j],rm[d-j]));
      u64 lam=mmul(m,num,s->iv[q][d]);
      for(int j=1;j<d;j++) nh[j]=msub(m,ph[j],mmul(m,lam,ph[d-j]));
      nh[d]=lam;
      s->E[q][d+1]=msub(m,s->E[q][d],mmul(m,lam,num));
      s->det[q][d+1]=mmul(m,s->det[q][d],s->E[q][d+1]);
    }
    s->valid[d+1]=1; return;
  }
  /* restart: needs T_d nonsingular; phi_d solves T_d x = (r_1..r_d) */
  for(int q=0;q<2;q++){
    u64 x[MAXN+1], dt; u64 p=MP[q].p;
    if(!gauss_solve_mod(p, s->r, d, x, &dt) || dt==0){ s->valid[d+1]=0; return; }
    const Mod *m=&MP[q];
    u64 e=s->rm[q][0];
    for(int j=1;j<=d;j++){ s->phi[q][d+1][j]=tomont(m,(i64)x[j]); e=msub(m,e,mmul(m,s->phi[q][d+1][j],s->rm[q][j])); }
    s->E[q][d+1]=e;
    s->det[q][d]=tomont(m,(i64)dt);
    s->det[q][d+1]=mmul(m,s->det[q][d],e);
  }
  s->valid[d+1]=1;
}

static inline void leaf_det(St *s){
  int n=N, d=n-1; u64 dv[2];
  for(int q=0;q<2;q++) s->rm[q][d]=vmont(q, s->r[d]);
  if(n>=3 && s->valid[d]){
    /* det T_n = det T_{n-2} * (E_{n-2}^2 - num^2), with num from phi_{n-2} */
    for(int q=0;q<2;q++){
      const Mod *m=&MP[q]; const u64 *ph=s->phi[q][d], *rm=s->rm[q];
      u64 num=rm[d];
      for(int j=1;j<d;j++) num=msub(m,num,mmul(m,ph[j],rm[d-j]));
      u64 e=s->E[q][d];
      u64 v=msub(m,mmul(m,e,e),mmul(m,num,num));
      dv[q]=frommont(m, mmul(m, s->det[q][d-1], v));
    }
  } else {
    for(int q=0;q<2;q++) dv[q]=det_full_mod(MP[q].p, s->r, n);
  }
  flush(s);
  record_det(s, crt(dv[0],dv[1]), s->r);
}

/* both leaves below a node of depth n-2 (two values u, v left), from that node's state alone:
   with phi = phi_{n-3}, e = E_{n-3}, dd = det T_{n-3}, and the leaf (r_{n-2}, r_{n-1}) = (a, b):
     num1 = a - C3,  S1 = phi_1 a + C1,  S2 = phi_{n-3} a + C2,
     N2 = e (b - S1) + num1 (S2 - r_1),  G = e^2 - num1^2,  det T_n = dd (G^2 - N2^2) / e,
   where C3 = sum_{j=1}^{n-3} phi_j r_{n-2-j}, C1 = sum_{j=2}^{n-3} phi_j r_{n-1-j} and
   C2 = sum_{j=2}^{n-3} phi_{n-2-j} r_{n-1-j}. Returns 0 if the node's state cannot be used. */
static int leaf_pair(St *s, int u, int v){
  int n=N, d=n-2, m3=n-3;
  if(n<4 || !s->valid[d]) return 0;
  for(int q=0;q<2;q++) if(s->E[q][d]==0) return 0;
  for(int q=0;q<2;q++){
    const Mod *m=&MP[q]; const u64 *ph=s->phi[q][d], *rm=s->rm[q];
    u64 C3=0, C1=0, C2=0;
    for(int j=1;j<=m3;j++) C3=madd(m,C3,mmul(m,ph[j],rm[n-2-j]));
    for(int j=2;j<=m3;j++){ C1=madd(m,C1,mmul(m,ph[j],rm[n-1-j])); C2=madd(m,C2,mmul(m,ph[n-2-j],rm[n-1-j])); }
    u64 e=s->E[q][d], e2=mmul(m,e,e), dd=s->det[q][d-1], r1=rm[1];
    for(int t=0;t<2;t++){
      int va = t? v : u, vb = t? u : v;
      u64 a=vmont(q,va), b=vmont(q,vb);
      u64 num1=msub(m,a,C3);
      u64 S1=madd(m,mmul(m,ph[1],a),C1);
      u64 S2=madd(m,mmul(m,ph[m3],a),C2);
      u64 N2=madd(m, mmul(m,e,msub(m,b,S1)), mmul(m,num1,msub(m,S2,r1)));
      u64 G=msub(m,e2,mmul(m,num1,num1));
      u64 X=mmul(m,dd,msub(m,mmul(m,G,G),mmul(m,N2,N2)));
      s->BX[q][s->nb+t]=X; s->BY[q][s->nb+t]=e;
    }
  }
  for(int t=0;t<2;t++){ int *w=s->BR[s->nb+t]; memcpy(w,s->r,sizeof(int)*(n-2)); w[n-2]= t? v:u; w[n-1]= t? u:v; }
  s->nb+=2;
  if(s->nb > BATCH-2) flush(s);
  return 1;
}

/* exact permanent by Glynn's formula; returns 2^(n-1) perm exactly as a 192-bit value, then shifts */
static u128 perm_glynn(const int *r, int n){
  i64 a[MAXN][MAXN], s[MAXN]; int dl[MAXN];
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) a[i][j]=r[abs(i-j)];
  for(int j=0;j<n;j++){ s[j]=0; for(int i=0;i<n;i++) s[j]+=a[i][j]; }
  for(int i=0;i<n;i++) dl[i]=1;
  i128 A1=0; u64 A0=0;               /* accumulator = A1 * 2^64 + A0 */
  int sg=1; u64 tot=(u64)1<<(n-1);
  for(u64 k=0;;){
    /* term = sg * prod s[j], computed as three 64-bit chunks of at most 6 factors (|s|<2^10) */
    i64 c[3]={1,1,1}; for(int j=0;j<n;j++) c[j/6]*=s[j];
    i128 p12=(i128)c[0]*c[1];
    i64 H=(i64)(p12>>64); u64 L=(u64)p12;
    i128 X=(i128)H*c[2];
    i128 Y=(i128)((u128)L*(u128)(i128)c[2]);
    if(sg<0){ X=-X; Y=-Y; }
    u64 y0=(u64)Y; i128 y1=Y>>64;
    u64 nA0=A0+y0; i128 carry = nA0<A0; A0=nA0;
    A1 += X + y1 + carry;
    if(++k==tot) break;
    int i=__builtin_ctzll(k)+1;
    i64 f = dl[i]>0 ? -2 : 2; dl[i]=-dl[i];
    for(int j=0;j<n;j++) s[j]+=f*a[i][j];
    sg=-sg;
  }
  int sh=n-1;
  /* exact value: (A1*2^64 + A0) >> sh, with A1 < 2^(64+sh) checked below */
  i128 hi=A1;                         /* A1 = value >> 64 */
  if(hi<0){ fprintf(stderr,"negative Glynn sum\n"); exit(2); }
  if(sh>0 && ((A0 & (((u64)1<<sh)-1)) != 0)){ fprintf(stderr,"Glynn sum not divisible\n"); exit(2); }
  u128 hiu=(u128)hi;
  if((hiu >> (64+sh)) != 0){ fprintf(stderr,"permanent exceeds 128 bits\n"); exit(2); }
  return (hiu << (64-sh)) | (u128)(A0 >> sh);
}

static inline void leaf_perm(St *s){
  u128 v=perm_glynn(s->r,N);
  Res *R=&s->res; R->leaves++;
  if(!R->have){ R->have=1; R->pmn=R->pmx=v; memcpy(R->wpmn,s->r,sizeof(int)*N); memcpy(R->wpmx,s->r,sizeof(int)*N); }
  else {
    if(v<R->pmn){ R->pmn=v; memcpy(R->wpmn,s->r,sizeof(int)*N); }
    if(v>R->pmx){ R->pmx=v; memcpy(R->wpmx,s->r,sizeof(int)*N); }
  }
}

static void dfs(St *s, int d){
  if(d==N){ if(DET) leaf_det(s); else leaf_perm(s); return; }
  if(DET && d==N-2){
    int u=-1, v=-1; for(int i=0;i<NV;i++) if(!s->used[i]){ if(u<0) u=VALS[i]; else v=VALS[i]; }
    if(leaf_pair(s,u,v)) return;
  }
  if(d==N-1 && DET){
    for(int i=0;i<NV;i++) if(!s->used[i]){ s->r[d]=VALS[i]; leaf_det(s); return; }
  }
  for(int i=0;i<NV;i++) if(!s->used[i]){
    s->used[i]=1; s->r[d]=VALS[i];
    if(DET && d<N-1) step(s,d);
    dfs(s,d+1);
    s->used[i]=0;
  }
}

/* decode task index t into a prefix of TL distinct value indices, in lexicographic order */
static void decode_task(u64 t, int *idx){
  int used[MAXN]={0}; u64 base=1; for(int k=1;k<TL;k++) base*= (u64)(NV-k);
  for(int k=0;k<TL;k++){
    u64 q=t/base; t%=base; if(k<TL-1) base/= (u64)(NV-k-1);
    int c=-1; for(int i=0;i<NV;i++) if(!used[i]){ if(q==0){ c=i; break; } q--; }
    used[c]=1; idx[k]=c;
  }
}

static Res *TASKRES; static char *TASKDONE; static u64 NEXT; static pthread_mutex_t MU=PTHREAD_MUTEX_INITIALIZER;
static FILE *LOG; static u64 NDONE; static struct timespec T0; static double LASTP;

static void log_task(u64 t, const Res *R){
  char a[64],b[64],c[64],wa[256],wb[256],wc[256];
  if(DET){
    rowstr(R->wmn,wa); rowstr(R->wmx,wb); if(R->havenz) rowstr(R->wmnabs,wc); else strcpy(wc,"-");
    fprintf(LOG,"T %llu %llu %s %s %s %s %s %s\n",(unsigned long long)t,(unsigned long long)R->leaves,
      i128str(R->mn,a), i128str(R->mx,b), R->havenz?i128str(R->mnabs,c):"-", wa, wb, wc);
  } else {
    rowstr(R->wpmn,wa); rowstr(R->wpmx,wb);
    fprintf(LOG,"T %llu %llu %s %s %s %s\n",(unsigned long long)t,(unsigned long long)R->leaves,
      u128str(R->pmn,a), u128str(R->pmx,b), wa, wb);
  }
  fflush(LOG);
}

static void *worker(void *arg){
  St *s=calloc(1,sizeof(St)); (void)arg;
  for(;;){
    pthread_mutex_lock(&MU);
    while(NEXT<NTASK && TASKDONE[NEXT]) NEXT++;
    u64 t = NEXT<NTASK ? NEXT++ : NTASK;
    pthread_mutex_unlock(&MU);
    if(t>=NTASK) break;
    int idx[MAXN]; decode_task(t,idx);
    memset(s->used,0,sizeof s->used); res_init(&s->res);
    int d=0;
    if(FIX0>=0){ s->r[0]=FIX0; if(DET) step(s,0); d=1; }
    for(int k=0;k<TL;k++){ s->used[idx[k]]=1; s->r[d]=VALS[idx[k]]; if(DET && d<N-1) step(s,d); d++; }
    dfs(s,d);
    if(DET) flush(s);
    pthread_mutex_lock(&MU);
    TASKRES[t]=s->res; TASKDONE[t]=1; NDONE++;
    if(LOG) log_task(t,&s->res);
    { struct timespec t1; clock_gettime(CLOCK_MONOTONIC,&t1);
      double el=(t1.tv_sec-T0.tv_sec)+1e-9*(t1.tv_nsec-T0.tv_nsec);
      if(el >= LASTP + 300){ LASTP=el;
        fprintf(stderr,"%s %s n=%d: %llu/%llu tasks, %.0f s\n", DET?"det":"perm", SETNAME, N,
          (unsigned long long)NDONE,(unsigned long long)NTASK, el); } }
    pthread_mutex_unlock(&MU);
  }
  free(s); return NULL;
}

static void init_primes(void){
  u64 p=((u64)1<<62)-1; int k=0;
  while(k<2){ if(is_prime64(p)){ setup_mod(&MP[k],p); k++; } p-=2; }
  CRT_M=(u128)MP[0].p*MP[1].p;
  CRT_INV=powmod_plain(MP[0].p % MP[1].p, MP[1].p-2, MP[1].p);
  CRT_INV_M=tomont(&MP[1],(i64)CRT_INV);
  for(int q=0;q<2;q++) for(int v=0;v<64;v++) TM[q][v]=tomont(&MP[q],v);
}

static double log2_hadamard(void){
  /* every row of T(r) holds r_0 once and each other r_k at most twice */
  double sq=0, mx=0; for(int i=0;i<NV;i++){ sq+=(double)VALS[i]*VALS[i]; if(VALS[i]>mx) mx=VALS[i]; }
  if(FIX0>=0){ sq=2*sq + FIX0*FIX0; } else { sq=2*sq; }
  return N*0.5*log2(sq);
}

static long long fact(int k){ long long f=1; for(int i=2;i<=k;i++) f*=i; return f; }

static int run(const char *mode, const char *set, int n, int threads, const char *logpath, Res *out, int quiet){
  DET = !strcmp(mode,"det"); N=n; NT=threads;
  if(n<1 || n>MAXN || !setup_set(set,n)){ fprintf(stderr,"bad arguments\n"); return 1; }
  if(DET && log2_hadamard() > 121.0){ fprintf(stderr,"Hadamard bound too large for two primes\n"); return 1; }
  if(!DET){ int mx=FIX0>0?FIX0:0; for(int i=0;i<NV;i++) if(VALS[i]>mx) mx=VALS[i]; if((long)n*mx>=1024 || n>18){ fprintf(stderr,"values too large for the permanent code\n"); return 1; } }
  TL = NV-2; if(TL>3) TL=3; if(TL<0) TL=0;
  NTASK=1; for(int k=0;k<TL;k++) NTASK*= (u64)(NV-k);
  TASKRES=calloc(NTASK,sizeof(Res)); TASKDONE=calloc(NTASK,1); NEXT=0; NDONE=0;
  LOG=NULL;
  if(logpath){
    FILE *f=fopen(logpath,"r");
    if(f){ char line[4096]; u64 got=0;
      while(fgets(line,sizeof line,f)){
        if(line[0]!='T') continue;
        unsigned long long t,lv; char a[64],b[64],c[64],wa[512],wb[512],wc[512];
        if(DET){ if(sscanf(line,"T %llu %llu %63s %63s %63s %511s %511s %511s",&t,&lv,a,b,c,wa,wb,wc)!=8) continue; }
        else { if(sscanf(line,"T %llu %llu %63s %63s %511s %511s",&t,&lv,a,b,wa,wb)!=6) continue; }
        if(t>=NTASK || TASKDONE[t]) continue;
        Res *R=&TASKRES[t]; res_init(R); R->have=1; R->leaves=lv;
        if(DET){ R->mn=parse_i128(a); R->mx=parse_i128(b); if(c[0]!='-'||c[1]){ R->havenz=1; R->mnabs=parse_i128(c); parse_row(wc,R->wmnabs);} parse_row(wa,R->wmn); parse_row(wb,R->wmx); }
        else { R->pmn=(u128)parse_i128(a); R->pmx=(u128)parse_i128(b); parse_row(wa,R->wpmn); parse_row(wb,R->wpmx); }
        TASKDONE[t]=1; NDONE++; got++;
      }
      fclose(f); if(!quiet && got) fprintf(stderr,"resuming: %llu of %llu tasks already done\n",(unsigned long long)got,(unsigned long long)NTASK);
    }
    LOG=fopen(logpath,"a");
  }
  clock_gettime(CLOCK_MONOTONIC,&T0); LASTP=0;
  pthread_t *th=malloc(sizeof(pthread_t)*threads);
  for(int t=0;t<threads;t++) pthread_create(&th[t],NULL,worker,NULL);
  for(int t=0;t<threads;t++) pthread_join(th[t],NULL);
  free(th); if(LOG) fclose(LOG);
  res_init(out); for(u64 t=0;t<NTASK;t++) res_merge(out,&TASKRES[t]);
  free(TASKRES); free(TASKDONE);
  long long expect = fact(NV);
  if((long long)out->leaves != expect){ fprintf(stderr,"leaf count %llu, expected %lld\n",(unsigned long long)out->leaves,expect); return 3; }
  return 0;
}

static void print_res(const Res *R, double secs){
  char a[64],b[64],c[64],d[64],wa[256],wb[256],wc[256];
  if(DET){
    i128 mxabs = -R->mn > R->mx ? -R->mn : R->mx;
    const int *wmxabs = -R->mn > R->mx ? R->wmn : R->wmx;
    char wd[256];
    rowstr(R->wmn,wa); rowstr(R->wmx,wb); rowstr(wmxabs,wd);
    if(R->havenz) rowstr(R->wmnabs,wc); else strcpy(wc,"-");
    printf("det %s n=%d mindet=%s maxdet=%s maxabs=%s minabsnz=%s wmin=%s wmax=%s wmaxabs=%s wminabs=%s leaves=%llu secs=%.1f\n",
      SETNAME, N, i128str(R->mn,a), i128str(R->mx,b), i128str(mxabs,d), R->havenz?i128str(R->mnabs,c):"-",
      wa, wb, wd, wc, (unsigned long long)R->leaves, secs);
  } else {
    rowstr(R->wpmn,wa); rowstr(R->wpmx,wb);
    printf("perm %s n=%d minperm=%s maxperm=%s wmin=%s wmax=%s leaves=%llu secs=%.1f\n",
      SETNAME, N, u128str(R->pmn,a), u128str(R->pmx,b), wa, wb, (unsigned long long)R->leaves, secs);
  }
  fflush(stdout);
}

/* ---------- self-test ---------- */
static int selftest(void){
  int bad=0;
  /* 1. Levinson residues agree with Gaussian elimination on random rows, including zero entries */
  St *s=calloc(1,sizeof(St)); srand(12345);
  for(int trial=0; trial<4000; trial++){
    int n=2+rand()%15; N=n; DET=1;
    for(int i=0;i<n;i++) s->r[i]=rand()%9 - (trial%3==0 ? 4 : 0);
    if(trial%5==0) s->r[0]=0;
    for(int d=0; d<n-1; d++) step(s,d);
    /* leaf via the recursion */
    int nn=n; u64 dv[2];
    for(int q=0;q<2;q++) s->rm[q][nn-1]=tomont(&MP[q], s->r[nn-1]);
    for(int q=0;q<2;q++){
      if(nn>=3 && s->valid[nn-1]){
        const Mod *m=&MP[q]; const u64 *ph=s->phi[q][nn-1], *rm=s->rm[q]; int d=nn-1;
        u64 num=rm[d]; for(int j=1;j<d;j++) num=msub(m,num,mmul(m,ph[j],rm[d-j]));
        u64 e=s->E[q][d]; dv[q]=frommont(m, mmul(m, s->det[q][d-1], msub(m,mmul(m,e,e),mmul(m,num,num))));
      } else dv[q]=det_full_mod(MP[q].p, s->r, nn);
      u64 g=det_full_mod(MP[q].p, s->r, nn);
      if(dv[q]!=g){ bad++; if(bad<5) fprintf(stderr,"mismatch n=%d trial=%d\n",n,trial); }
    }
  }
  free(s);
  printf("selftest 1 (Levinson vs elimination, 4000 random rows): %s\n", bad?"FAIL":"ok");
  return bad;
}

int main(int argc, char **argv){
  init_primes();
  if(argc>=2 && !strcmp(argv[1],"selftest")) return selftest()?1:0;
  if(argc<5){ fprintf(stderr,"usage: %s det|perm SET N THREADS [LOGFILE]\n       %s selftest\n",argv[0],argv[0]); return 1; }
  Res R; struct timespec a,b; clock_gettime(CLOCK_MONOTONIC,&a);
  int rc=run(argv[1],argv[2],atoi(argv[3]),atoi(argv[4]), argc>5?argv[5]:NULL, &R, 0);
  if(rc) return rc;
  clock_gettime(CLOCK_MONOTONIC,&b);
  print_res(&R,(b.tv_sec-a.tv_sec)+1e-9*(b.tv_nsec-a.tv_nsec));
  return 0;
}

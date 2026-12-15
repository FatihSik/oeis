/* pf.c: Pfaffians of the Kasteleyn matrix of the k-twisted N x N torus (A399400), modulo primes.
   usage: pf N k nprimes   -> for each sign pair (x,y) in (+,+),(+,-),(-,+),(-,-): one line of residues.
   The matrix is built exactly as edges() in a399400.py; primes are the largest primes below 2^30. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static u64 pw(u64 a, u64 e, u64 p){u64 r=1;a%=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
static int isprime(u64 c){if(c<2||c%2==0)return c==2;for(u64 q=3;q*q<=c;q+=2)if(c%q==0)return 0;return 1;}
static u64 pfmod(int64_t *S, int m, u64 p, u64 *A){
  for(int i=0;i<m*m;i++){int64_t v=S[i]%(int64_t)p; if(v<0)v+=p; A[i]=v;}
  u64 res=1; u64 *u=malloc(m*8),*w=malloc(m*8),*u2=malloc(m*8),*w2=malloc(m*8);
  for(int k=0;k<m;k+=2){
    int j=-1; for(int t=k+1;t<m;t++) if(A[(u64)k*m+t]){j=t;break;}
    if(j<0){res=0;break;}
    if(j!=k+1){ /* swap rows and columns j, k+1 */
      for(int c=0;c<m;c++){u64 t=A[(u64)j*m+c];A[(u64)j*m+c]=A[(u64)(k+1)*m+c];A[(u64)(k+1)*m+c]=t;}
      for(int r=0;r<m;r++){u64 t=A[(u64)r*m+j];A[(u64)r*m+j]=A[(u64)r*m+k+1];A[(u64)r*m+k+1]=t;}
      res=(p-res)%p;
    }
    u64 a=A[(u64)k*m+k+1]; res=res*a%p;
    if(k+2<m){
      u64 inv=pw(a,p-2,p);
      for(int t=k+2;t<m;t++){u[t]=A[(u64)k*m+t]; w[t]=A[(u64)(k+1)*m+t];
        u2[t]=u[t]*inv%p; w2[t]=(p-w[t])*inv%p;}   /* A[i][j] += (w_i u_j - u_i w_j)/a */
      for(int i=k+2;i<m;i++){u64 wi=w[i], ui=u[i]; u64 *row=A+(u64)i*m;
        for(int t=k+2;t<m;t++) row[t]=(row[t]+wi*u2[t]+ui*w2[t])%p;}
    }
  }
  free(u);free(w);free(u2);free(w2); return res;
}
int main(int argc,char**argv){
  int N=atoi(argv[1]),K=atoi(argv[2]),np=atoi(argv[3]); int m=N*N;
  u64 *pr=malloc(np*8); u64 c=(1ULL<<30)-1; for(int i=0;i<np;){if(isprime(c))pr[i++]=c;c--;}
  int64_t *S=malloc((u64)m*m*8); u64 *A=malloc((u64)m*m*8);
  int xs[4]={1,1,-1,-1}, ys[4]={1,-1,1,-1};
  for(int q=0;q<4;q++){
    memset(S,0,(u64)m*m*8);
    #define ID(i,j) ((j)*N+(i))
    #define ADD(a,b,s) {S[(u64)(a)*m+(b)]+=(s);S[(u64)(b)*m+(a)]-=(s);}
    for(int j=0;j<N;j++)for(int i=0;i<N;i++){int s=1; if(i==N-1)s*=xs[q]; ADD(ID(i,j),ID((i+1)%N,j),s);}
    for(int j=0;j<N-1;j++)for(int i=0;i<N;i++){int s=(i%2==0)?1:-1; ADD(ID(i,j),ID(i,j+1),s);}
    for(int i=0;i<N;i++){int s=(i%2==0)?1:-1; s*=ys[q]; if(i+K>=N)s*=xs[q]; ADD(ID(i,N-1),ID((i+K)%N,0),s);}
    for(int t=0;t<np;t++) printf("%llu%c",(unsigned long long)pfmod(S,m,pr[t],A),t==np-1?'\n':' ');
    fflush(stdout);
  }
  for(int t=0;t<np;t++) printf("%llu%c",(unsigned long long)pr[t],t==np-1?'\n':' ');
  return 0;
}

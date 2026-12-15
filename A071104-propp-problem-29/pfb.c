/* pfb.c: Pfaffian of a sparse skew-symmetric +-1 matrix modulo primes, banded elimination.
   stdin: N M P / P primes / M lines "a b" meaning entry (a,b) = +1, (b,a) = -1.
   stdout: the Pfaffian modulo each prime. Vertices should be numbered so the matrix is banded. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
static u64 pw(u64 a,u64 e,u64 p){u64 r=1;a%=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
int main(void){
  int N,M,P; if(scanf("%d %d %d",&N,&M,&P)!=3) return 1;
  u64 *pr=malloc(P*8); for(int i=0;i<P;i++) scanf("%llu",(unsigned long long*)&pr[i]);
  int *ea=malloc(M*4),*eb=malloc(M*4); for(int i=0;i<M;i++) scanf("%d %d",&ea[i],&eb[i]);
  int W=0; for(int i=0;i<M;i++){int d=abs(ea[i]-eb[i]); if(d>W)W=d;}
  int B=4*W+8; if(B>N)B=N;                 /* band storage: row i holds columns i-B..i+B */
  int S=2*B+1; u64 *A=malloc((size_t)N*S*8);
  #define AT(i,j) A[(size_t)(i)*S + ((j)-(i)+B)]
  for(int q=0;q<P;q++){
    u64 p=pr[q]; memset(A,0,(size_t)N*S*8);
    for(int i=0;i<M;i++){ AT(ea[i],eb[i])=1; AT(eb[i],ea[i])=p-1; }
    int *hi=malloc(N*4); for(int i=0;i<N;i++){hi[i]=i; for(int j=i+1;j<=i+B && j<N;j++) if(AT(i,j)) hi[i]=j;}
    u64 res=1; int bad=0;
    for(int k=0;k<N;k+=2){
      int j=-1; for(int t=k+1;t<=hi[k];t++) if(AT(k,t)){j=t;break;}
      if(j<0){res=0;break;}
      if(j!=k+1){ /* swap index j and k+1 (rows and columns) */
        int lo=k, up=(hi[k]>hi[k+1]?hi[k]:hi[k+1]); if(hi[j]>up) up=hi[j];
        for(int c=lo;c<=up && c<N;c++){ if(c==j||c==k+1) continue;
          if(abs(c-j)>B||abs(c-(k+1))>B){bad=1;break;}
          u64 t1=AT(j,c),t2=AT(k+1,c); AT(j,c)=t2; AT(k+1,c)=t1; AT(c,j)=t2?p-t2:0; AT(c,k+1)=t1?p-t1:0; }
        { u64 t=AT(k+1,j); AT(k+1,j)=AT(j,k+1); AT(j,k+1)=t; }
        int h1=hi[j],h2=hi[k+1]; hi[j]=h2>j?h2:j; hi[k+1]=h1;
        for(int c=k;c<j;c++){ if(hi[c]>=k+1 && hi[c]<j && AT(c,j)) hi[c]=j; }
        res=(p-res)%p; if(bad) break;
      }
      u64 a=AT(k,k+1); res=res*a%p;
      int H=hi[k]>hi[k+1]?hi[k]:hi[k+1];
      if(H-k>B){bad=1;break;}
      if(k+2<N && H>=k+2){
        u64 inv=pw(a,p-2,p);
        for(int i=k+2;i<=H;i++){
          u64 ui=AT(k,i), wi=AT(k+1,i); if(!ui && !wi) continue;
          /* A[i][j] += (w_i u_j - u_i w_j)/a ; here u_i = A[k][i], w_i = A[k+1][i]; A[i][k] = -u_i etc. */
          u64 ci=wi*inv%p, di=(p-ui)*inv%p;   /* coefficient on u_j and on w_j */
          for(int jj=k+2;jj<=H;jj++){ u64 uj=AT(k,jj), wj=AT(k+1,jj); if(!uj && !wj) continue;
            AT(i,jj)=(AT(i,jj)+ci*uj+di*wj)%p; }
          if(H>hi[i]) hi[i]=H;
        }
      }
    }
    if(bad){fprintf(stderr,"band too narrow\n"); return 2;}
    printf("%llu%c",(unsigned long long)res,q==P-1?'\n':' ');
    free(hi);
  }
  return 0;
}

// nested.cpp: non-isomorphic weight-n (multi)sets of (multi)sets of (multi)sets: A323788-A323794, A318566.
// Burnside over renaming the vertices. With N vertices available (enough for weight <= N),
//   a(n) = sum over partitions lambda of N of (1/z_lambda) * #{structures of weight n fixed by a
//   permutation of cycle type lambda}.
// For a class A of objects closed under renaming, let A_d(x) count the objects fixed by sigma^d. Then
//   multisets of objects of A:  exp( sum_{k>=1} A_{dk}(x^k)/k ),
//   sets of objects of A:       exp( sum_{k>=1} (A_{dk}(x^k) - A_{dk}(x^(2k)))/k )   [1+y = (1-y^2)/(1-y)],
// and the innermost objects are vertices: V_d(x) = c_d x, c_d = number of points fixed by sigma^d.
// Empty sets are allowed only at the outermost level. All counts are integers; the average over lambda is
// done modulo several primes and combined in nested.py.
// usage: ./nested N prime threadpart nparts  -> 8 lines of N+1 residues of sum_lambda (N!/z_lambda)*count, mod p
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <functional>
using namespace std; typedef uint64_t u; typedef unsigned __int128 U;
static u p; static int N; static vector<u> inv;
static inline u mul(u a,u b){ return (U)a*b%p; }
static u pw(u a,u e){ u r=1; while(e){ if(e&1) r=mul(r,a); a=mul(a,a); e>>=1;} return r; }
typedef vector<vector<u>> Fam;                          // Fam[d][i], i <= N/d
static Fam pack(const Fam&A, bool set, bool dropEmpty){
  Fam B(N+1);
  for(int d=1; d<=N; d++){ int D=N/d; vector<u> g(D+1,0);   // g[i] = i * coefficient of x^i in the exponent
    for(int k=1;k<=D;k++) for(int i=1;i*k<=D;i++){ u v=mul(A[d*k][i],i); g[i*k]=(g[i*k]+v)%p; if(set&&2*i*k<=D) g[2*i*k]=(g[2*i*k]+2*(p-v))%p; }
    vector<u> b(D+1,0); b[0]=1; for(int n=1;n<=D;n++){ U s=0; for(int i=1;i<=n;i++){ s+=(U)g[i]*b[n-i]; if(i%8==0) s%=p; } b[n]=mul((u)(s%p),inv[n]); }
    if(dropEmpty) b[0]=0; B[d]=b; }
  return B; }
int main(int c,char**v){ N=atoi(v[1]); p=strtoull(v[2],0,10); int part=atoi(v[3]), np=atoi(v[4]);
  inv.assign(N+1,1); for(int i=2;i<=N;i++) inv[i]=pw(i,p-2); u fN=1; for(int i=1;i<=N;i++) fN=mul(fN,i);
  vector<vector<u>> S(8,vector<u>(N+1,0)); vector<int> m(N+1,0); long cnt=0;
  auto eval=[&](){
    if(cnt++%np!=part) return;
    u z=1; for(int j=1;j<=N;j++) for(int t=1;t<=m[j];t++) z=mul(z,(u)j*t%p);
    u w=mul(fN,pw(z,p-2));
    Fam A(N+1); for(int d=1;d<=N;d++){ u f=0; for(int j=1;j<=d;j++) if(d%j==0) f+=(u)j*m[j]; A[d].assign(N/d+1,0); A[d][1]=f%p; }
    for(int in=0;in<2;in++){ Fam I=pack(A,in==1,true); for(int mid=0;mid<2;mid++){ Fam M=pack(I,mid==1,true);
      // outermost: only d = 1 is needed, but pack does all d; cost is acceptable
      for(int o=0;o<2;o++){ vector<u> g(N+1,0); for(int k=1;k<=N;k++) for(int i=1;i*k<=N;i++){ u x=mul(M[k][i],i); g[i*k]=(g[i*k]+x)%p; if(o&&2*i*k<=N) g[2*i*k]=(g[2*i*k]+2*(p-x))%p; }
        vector<u> b(N+1,0); b[0]=1; for(int n=1;n<=N;n++){ U s=0; for(int i=1;i<=n;i++){ s+=(U)g[i]*b[n-i]; if(i%8==0) s%=p; } b[n]=mul((u)(s%p),inv[n]); }
        auto&R=S[o*4+mid*2+in]; for(int n=0;n<=N;n++) R[n]=(R[n]+mul(w,b[n]))%p; } } } };
  function<void(int,int)> go=[&](int r,int mx){ if(!r){ eval(); return; } for(int j=min(r,mx);j>=1;j--){ m[j]++; go(r-j,j); m[j]--; } };
  go(N,N);
  for(auto&R:S){ for(u x:R) printf("%llu ",(unsigned long long)x); puts(""); }
}

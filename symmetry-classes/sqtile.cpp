// sqtile.cpp: tilings of a k X n rectangle by integer-sided squares, up to the symmetries of the
// rectangle (columns of A227690: A359022, A359024, A359025, A359026 for k = 6, 8, 9, 10).
//
// Burnside: a(n) = (F + S1 + S2 + S3)/4 for n != k, with F all tilings, S1 those fixed by reversing
// the rows, S2 by reversing the columns, S3 by the half turn. (n = k needs the symmetries of the
// square; that term is taken from A224239.)
// Transfer matrix over columns. State: for every row, how many further columns are already covered.
// u_m[state] = number of ways to complete the remaining m columns exactly. F(n) = u_n[0]. S1: the same
// with palindromic columns only. S2, S3: cut at the middle (n even: the middle line; n odd: the middle
// column). The squares met by the cut form a profile; the symmetry pairs a square with e columns to the
// left of the cut with its mirror image having e columns to the right. The left part can then be
// completed in u_m[e-profile] ways and the right part is its image.
// usage: ./sqtile k N   -> lines "n F S1 S2 S3"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <string>
#include <functional>
#include <cstdint>
#include <cstring>
using namespace std;
typedef vector<unsigned char> St;
static int k, N; static const int L = 28;
struct Big { uint64_t w[L]; };
static inline void add(Big&a, const Big&b){ unsigned long long c=0; for(int i=0;i<L;i++){ unsigned __int128 t=(unsigned __int128)a.w[i]+b.w[i]+c; a.w[i]=(uint64_t)t; c=(uint64_t)(t>>64);} if(c||a.w[L-1]>>62){ fprintf(stderr,"overflow\n"); exit(1);} }
static string dec(Big a){ string s; for(;;){ bool z=true; unsigned __int128 r=0; for(int i=L-1;i>=0;i--){ r=(r<<64)|a.w[i]; a.w[i]=(uint64_t)(r/1000000000ULL); r%=1000000000ULL; if(a.w[i]) z=false; } char b[16]; if(z){ sprintf(b,"%llu",(unsigned long long)r); s=string(b)+s; return s;} sprintf(b,"%09llu",(unsigned long long)r); s=string(b)+s; } }
int main(int c, char**v){
  k=atoi(v[1]); N=atoi(v[2]);
  map<St,int> id; vector<St> st; vector<vector<int>> nx, nxP;
  auto get=[&](const St&s){ auto it=id.find(s); if(it!=id.end()) return it->second; int i=st.size(); id[s]=i; st.push_back(s); return i; };
  int zero=get(St(k,0));
  // profiles
  map<int,long long> P[2][2];                     // [parity of n][S2=0,S3=1] -> multiplicity of e-profile
  for(int par=0;par<2;par++) for(int ty=0;ty<2;ty++){
    vector<array<int,3>> bl;
    function<void(int)> go=[&](int r){
      if(r==k){
        map<int,pair<int,int>> at; for(auto&b:bl) at[b[0]]={b[1],b[2]};
        if(ty==1) for(auto&b:bl){ auto it=at.find(k-b[0]-b[1]); if(it==at.end()||it->second.first!=b[1]) return; int want = b[1]==1&&par==0 ? 0 : (par==0? b[1]-b[2] : b[1]-1-b[2]); if(it->second.second!=want) return; }
        St s(k,0); for(auto&b:bl) for(int i=0;i<b[1];i++) s[b[0]+i]=b[2];
        P[par][ty][get(s)]++; return; }
      if(par==0){ bl.push_back({r,1,0}); go(r+1); bl.pop_back(); }   // row not crossed by the middle line
      for(int s=par?1:2; r+s<=k; s++) for(int e=par?0:1; e<=s-1; e++){
        if(ty==0 && (par? 2*e!=s-1 : 2*e!=s)) continue;
        bl.push_back({r,s,e}); go(r+s); bl.pop_back(); }
    };
    go(0);
  }
  for(size_t i=0;i<st.size();i++){
    St s=st[i]; vector<int> A,B; St t=s; vector<int> cut(k+1,0);
    bool sym=true; for(int r=0;r<k;r++) if(s[r]!=s[k-1-r]) sym=false;
    vector<pair<int,int>> pl;
    function<void(int)> go=[&](int r){
      while(r<k && s[r]) r++;
      if(r==k){ St w=t; for(auto&x:w) x--; int j=get(w); A.push_back(j);
        if(sym){ bool p=true; map<int,int> m; for(auto&q:pl) m[q.first]=q.second; for(auto&q:pl){ auto it=m.find(k-q.first-q.second); if(it==m.end()||it->second!=q.second) p=false; } if(p) B.push_back(j); }
        return; }
      for(int z=1; r+z<=k && !s[r+z-1]; z++){ for(int x=0;x<z;x++) t[r+x]=z; pl.push_back({r,z}); go(r+z); pl.pop_back(); for(int x=0;x<z;x++) t[r+x]=0; }
    };
    go(0); nx.push_back(A); nxP.push_back(B);
  }
  size_t S=st.size(), E=0; for(auto&a:nx) E+=a.size(); fprintf(stderr,"k=%d states %zu transitions %zu\n",k,S,E);
  vector<Big> u(S),w(S),p(S),q(S); memset(u.data(),0,S*sizeof(Big)); memset(p.data(),0,S*sizeof(Big)); u[zero].w[0]=p[zero].w[0]=1;
  vector<string> F(N+1),S1(N+1),S2(N+1),S3(N+1);
  for(int m=0;m<=N;m++){
    F[m]=dec(u[zero]); S1[m]=dec(p[zero]);
    for(int par=0;par<2;par++) if(2*m+par<=N) for(int ty=0;ty<2;ty++){ Big t; memset(&t,0,sizeof t); for(auto&x:P[par][ty]) for(long long j=0;j<x.second;j++) add(t,u[x.first]); (ty?S3:S2)[2*m+par]=dec(t); }
    if(m==N) break;
    memset(w.data(),0,S*sizeof(Big)); memset(q.data(),0,S*sizeof(Big));
    for(size_t i=0;i<S;i++){ for(int j:nx[i]) add(w[i],u[j]); for(int j:nxP[i]) add(q[i],p[j]); }
    u.swap(w); p.swap(q);
  }
  for(int n=0;n<=N;n++) printf("%d %s %s %s %s\n",n,F[n].c_str(),S1[n].c_str(),S2[n].c_str(),S3[n].c_str());
}

// placesym.cpp: number of k-subsets of a board that are invariant under each symmetry of the board and
// (a) contain no two cells differing by a given leap, or (b) contain no three collinear cells.
// Orbits of cells under the symmetry are chosen in increasing order; in case (a) the last orbit is counted
// with bitsets. usage: ./placesym MODE SHAPE k n0 n1    MODE knight|fers|king|line  SHAPE sq|tri
// output per n: "n V R180 R90 D" (sq) or "n R120 REFL" (tri): counts for ONE symmetry of each kind.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <string>
#include <functional>
#include <cstdint>
#include <algorithm>
using namespace std; typedef uint64_t u; typedef array<int,2> P;
static string mode; static int k,n;
static bool leap(P a,P b){ int x=abs(a[0]-b[0]),y=abs(a[1]-b[1]); if(mode=="king") return x<=1&&y<=1&&x+y; if(mode=="fers") return x==1&&y==1; return (x==1&&y==2)||(x==2&&y==1); }
static bool col(P a,P b,P c){ return (long)(b[0]-a[0])*(c[1]-a[1])==(long)(b[1]-a[1])*(c[0]-a[0]); }
static u count(const vector<P>&cells, const function<P(P)>&g){
  vector<vector<P>> orb; for(P p:cells){ vector<P> o{p}; P q=g(p); bool first=true; while(q!=p){ if(q<p) first=false; o.push_back(q); q=g(q);} if(!first) continue;
    bool ok=(int)o.size()<=k; for(size_t i=0;i<o.size()&&ok;i++) for(size_t j=0;j<i&&ok;j++){ if(mode!="line"){ if(leap(o[i],o[j])) ok=false; } else for(size_t l=0;l<j;l++) if(col(o[i],o[j],o[l])) ok=false; } if(ok) orb.push_back(o); }
  stable_sort(orb.begin(),orb.end(),[](auto&a,auto&b){return a.size()<b.size();});
  int m=orb.size(); u tot=0;
  if(mode=="line"){ vector<P> S; function<void(int,int)> go=[&](int i0,int left){ if(!left){ tot++; return; }
      for(int i=i0;i<m;i++){ int s=orb[i].size(); if(s>left) break; auto&o=orb[i]; bool ok=true; int z=S.size();
        for(int a=0;a<s&&ok;a++) for(int b=0;b<z&&ok;b++){ for(int c=0;c<b&&ok;c++) if(col(o[a],S[b],S[c])) ok=false; for(int c=0;c<a&&ok;c++) if(col(o[a],o[c],S[b])) ok=false; }
        if(!ok) continue; for(P p:o) S.push_back(p); go(i+1,left-s); S.resize(z); } };
    go(0,k); return tot; }
  int W=(m+63)/64; vector<vector<u>> ad(m,vector<u>(W,0)); vector<vector<u>> sz(5,vector<u>(W,0));
  for(int i=0;i<m;i++){ sz[orb[i].size()][i/64]|=1ULL<<(i%64); for(int j=i+1;j<m;j++){ bool c=false; for(P a:orb[i]) for(P b:orb[j]) if(leap(a,b)) c=true; if(!c) ad[i][j/64]|=1ULL<<(j%64); } }
  vector<vector<u>> A(k+2,vector<u>(W,~0ULL)); if(m%64&&W) A[0][W-1]=(1ULL<<(m%64))-1;
  function<void(int,int)> go=[&](int dep,int left){ auto&a=A[dep];
    if(left<=4) for(int w=0;w<W;w++) tot+=__builtin_popcountll(a[w]&sz[left][w]);
    if(left<2) return;
    for(int w=0;w<W;w++){ u x=a[w]; while(x){ int i=w*64+__builtin_ctzll(x); x&=x-1; int s=orb[i].size(); if(s>=left|| (left-s)<1) continue; if(left-s < s && left-s>0 ) continue; // later orbits are at least as large
        for(int q=w;q<W;q++) A[dep+1][q]=a[q]&ad[i][q]; for(int q=0;q<w;q++) A[dep+1][q]=0; go(dep+1,left-s); } } };
  if(m) go(0,k); return tot; }
int main(int c,char**v){ mode=v[1]; string sh=v[2]; k=atoi(v[3]); for(n=atoi(v[4]);n<=atoi(v[5]);n++){ vector<P> B; int e=n-1;
    if(sh=="sq"){ for(int i=0;i<n;i++) for(int j=0;j<n;j++) B.push_back({i,j});
      printf("%d %llu %llu %llu %llu\n",n,(unsigned long long)count(B,[&](P p){return P{p[0],e-p[1]};}),(unsigned long long)count(B,[&](P p){return P{e-p[0],e-p[1]};}),(unsigned long long)count(B,[&](P p){return P{p[1],e-p[0]};}),(unsigned long long)count(B,[&](P p){return P{p[1],p[0]};}));
    } else { for(int i=0;i<n;i++) for(int j=0;i+j<n;j++) B.push_back({i,j});   // barycentric (i,j,e-i-j): affine image keeps lines
      printf("%d %llu %llu\n",n,(unsigned long long)count(B,[&](P p){return P{p[1],e-p[0]-p[1]};}),(unsigned long long)count(B,[&](P p){return P{p[1],p[0]};})); }
    fflush(stdout);} }

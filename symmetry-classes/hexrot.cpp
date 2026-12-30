// hexrot.cpp: fixed polyhexes invariant under a rotation by 120 degrees (about a cell or a vertex) and
// by 60 degrees (about a cell). Orbits of cells are ordered by distance from the centre; every connected
// set of orbits is generated once from its innermost orbit (Redelmeier). A set not containing the centre
// must surround it to be connected, which takes at least 6d cells at distance d, so roots are limited;
// connectivity of the full set of cells is then tested directly. usage: ./hexrot N -> "n R120 R60"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstring>
using namespace std; typedef unsigned long long u;
static const int M=96,C=48; static int N, ord_; static vector<int> osz,rep; static vector<vector<int>> cell; static vector<int> rk;
static const int DQ[6]={1,-1,0,0,1,-1},DR[6]={0,0,1,-1,-1,1};
static vector<unsigned char> occ,reach_; static vector<u> cnt; static vector<int> S; static int rootrank; static bool hasC;
static int step(int d){ return DR[d]*M+DQ[d]; }
static bool conn(int n){ static vector<int> st,mark(M*M,0); static int ep=0; ep++; st.clear(); st.push_back(S[0]); mark[S[0]]=ep; int k=0; while(!st.empty()){ int c=st.back(); st.pop_back(); k++; for(int d=0;d<6;d++){ int e=c+step(d); if(occ[e]&&mark[e]!=ep){ mark[e]=ep; st.push_back(e);} } } return k==n; }
static void rec(int*U,int nu,int size){ int*V=U+nu+4; while(nu>0){ int r=U[--nu],s=osz[r]; if(size+s>N) continue;
  for(int c:cell[r]){ occ[c]=1; S.push_back(c);} int n=size+s; if(hasC||conn(n)) cnt[n]++;
  int nb[64],m=0; if(n<N) for(int c:cell[r]) for(int d=0;d<6;d++){ int q=rep[c+step(d)]; if(q<0||occ[q]||reach_[q]||rk[q]<rootrank) continue; reach_[q]=1; nb[m++]=q; }
  memcpy(V,U,nu*sizeof(int)); memcpy(V+nu,nb,m*sizeof(int)); if(m+nu) rec(V,nu+m,n);
  for(int i=0;i<m;i++) reach_[nb[i]]=0; for(int c:cell[r]) occ[c]=0; S.resize(S.size()-s); } }
static vector<u> run(int kind){ // 0: 120 about a cell, 1: 120 about a vertex, 2: 60 about a cell
  occ.assign(M*M,0); reach_.assign(M*M,0); cnt.assign(N+1,0); osz.assign(M*M,0); rep.assign(M*M,-1); cell.assign(M*M,{}); rk.assign(M*M,-1);
  vector<pair<double,int>> o; int R=C-20;
  auto f=[&](int q,int r,int&a,int&b){ if(kind==0){a=-q-r;b=q;} else if(kind==1){a=-q-r+1;b=q;} else {a=-r;b=q+r;} };
  double cq=kind==1?1.0/3:0,cr=kind==1?1.0/3:0; auto D=[&](int q,int r){ double x=q-cq,y=r-cr; return x*x+x*y+y*y; };
  for(int r=-R;r<=R;r++) for(int q=-R;q<=R;q++){ int c=(r+C)*M+q+C; if(rep[c]>=0||D(q,r)>R*R*0.7) continue; int a=q,b=r; vector<int> v; do{ v.push_back((b+C)*M+a+C); int x,y; f(a,b,x,y); a=x;b=y; }while(a!=q||b!=r); for(int z:v) rep[z]=c; cell[c]=v; osz[c]=v.size(); o.push_back({D(q,r),c}); }
  sort(o.begin(),o.end(),[](auto&a,auto&b){ return a.first<b.first-1e-9||(a.first<b.first+1e-9&&a.second<b.second); }); for(size_t i=0;i<o.size();i++) rk[o[i].second]=i;
  vector<int> U(200000);
  for(auto&x:o){ double d=x.first; int r=x.second; hasC=osz[r]==1; double dist=__builtin_sqrt(d); if(!hasC && 5.4*dist>N) break; rootrank=rk[r]; reach_[r]=1; U[0]=r; S.clear(); rec(U.data(),1,0); reach_[r]=0; }
  return cnt; }
int main(int c,char**v){ N=atoi(v[1]); auto a=run(0),b=run(1),d=run(2); for(int n=1;n<=N;n++) printf("%d %llu %llu\n",n,a[n]+2*b[n],d[n]); }

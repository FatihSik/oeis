# light.py: A116696, A321614, A279452, A279454 (closed formulas and small transfer matrices)
import json,sys
from math import factorial
from fractions import Fraction
T=json.load(open('terms.json'))
def report(a,out,off):
    pub=T[a]['t']; assert T[a]['off']==off
    print(a,'published match',out[:len(pub)]==pub,'terms',off+len(pub)-1,'->',off+len(out)-1,'last digits',len(str(out[-1])),flush=True)
    open(f'b-files/b{a[1:]}.txt','w').write(''.join(f'{i+off} {x}\n' for i,x in enumerate(out)))
# --- A116696: formulas in A116696 (D. Applegate), A114043 (C. W. Wu), A099957
N=1000
phi=list(range(2*N+2))
for p in range(2,2*N+2):
    if phi[p]==p:
        for m in range(p,2*N+2,p): phi[m]-=phi[m]//p
A114043=[None]+[4*n*n-6*n+3+2*sum((n-i)*(2*n-i)*phi[i] for i in range(2,n)) for n in range(1,N+1)]
assert A114043[1:len(T['A114043']['t'])+1]==T['A114043']['t']
A99=[None]; s=0
for n in range(1,N+1): s+=phi[2*n-1]; A99.append(s)
assert A99[1:50]==T['A099957']['t'][:49]
o=[]
for n in range(1,N+1):
    s=A114043[n]+6*n+(3+2*A99[n//2] if n%2==0 else 1); assert s%8==0; o.append(s//8)
report('A116696',o,1)
# --- A321614: 2n kings on 4 X 2n: every 2 X 2 block holds one king. Block column = 2 blocks, each (row bit, col bit)
def kings(rows,N):
    from itertools import product
    B=list(product(range(4),repeat=rows))                  # king position 2*r+c in each block, top to bottom
    pos=lambda i,j,p:(2*i+p//2,2*j+p%2)
    adj=lambda a,b:max(abs(a[0]-b[0]),abs(a[1]-b[1]))<=1
    good=[s for s in B if all(not adj(pos(i,0,s[i]),pos(i+1,0,s[i+1])) for i in range(rows-1))]
    ok=lambda s,t:all(not adj(pos(i,0,s[i]),pos(j,1,t[j])) for i in range(rows) for j in range(rows) if abs(i-j)<=1)
    idx={s:i for i,s in enumerate(good)}; m=len(good)
    nx=[[j for j,t in enumerate(good) if ok(s,t)] for s in good]
    H=lambda s:tuple(p^2 for p in reversed(s)); V=lambda s:tuple(p^1 for p in s); R=lambda s:H(V(s))
    symH=[H(s)==s for s in good]
    v=[1]*m; h=[int(x) for x in symH]; F=[1,m]; SH=[1,sum(h)]
    S={'V':[1,sum(V(s)==s for s in good)],'R':[1,sum(R(s)==s for s in good)]}
    f=[None,v[:]]
    for n in range(2,N+1):
        w=[0]*m; g=[0]*m
        for i in range(m):
            if v[i]:
                for j in nx[i]: w[j]+=v[i]
            if h[i]:
                for j in nx[i]:
                    if symH[j]: g[j]+=h[i]
        v,h=w,g; f.append(v); F.append(sum(v)); SH.append(sum(h))
    for nm,g in (('V',V),('R',R)):
        for n in range(2,N+1):
            half=f[(n+1)//2]
            S[nm].append(sum(half[i] for i,s in enumerate(good) if (g(s)==s if n%2 else ok(s,g(s)))))
    return F,SH,S['V'],S['R']
F,SH,SV,SR=kings(2,200)
assert F[1:25]==T['A061593']['t'][:24]
o=[]
for a in zip(F,SH,SV,SR): assert sum(a)%4==0; o.append(sum(a)//4)
report('A321614',o,0)
c=[12,-54,98,17,-346,505,-210,-120,126,-27]
print('  conjectured recurrence of A321614 holds to n=200:',all(o[n]==sum(c[i]*o[n-1-i] for i in range(10)) for n in range(10,201)))
# --- A279452, A279454: at most 2 points in every row and column. Generating polynomials in x (number of points)
def padd(a,b): 
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def fixed(n):                                             # rows one by one; state (columns with 1 point, with 2)
    st={(0,0):1}
    for _ in range(n):
        w={}
        def ad(k,v): 
            if v: w[k]=w.get(k,0)+v
        for (a,b),v in st.items():
            z=n-a-b; ad((a,b),v); ad((a+1,b),v*z); ad((a-1,b+1),v*a)
            ad((a+2,b),v*(z*(z-1)//2)); ad((a,b+1),v*z*a); ad((a-2,b+2),v*(a*(a-1)//2))
        st=w
    p=[0]*(2*n+1)
    for (a,b),v in st.items(): p[a+2*b]+=v
    return p
def vert(n):                                              # columns reversed
    h=n//2; st={(0,0,0):1}
    for _ in range(n):
        w={}
        def ad(k,v): 
            if v: w[k]=w.get(k,0)+v
        for (a,b,c),v in st.items():
            z=h-a-b; ad((a,b,c),v); ad((a+1,b,c),v*z); ad((a-1,b+1,c),v*a)
            if n%2 and c<2: ad((a,b,c+1),v)
        st=w
    p=[0]*(2*n+1)
    for (a,b,c),v in st.items(): p[2*(a+2*b)+c]+=v
    return p
def half(n):                                              # half turn; c = points in the middle column
    h=n//2; st={(0,0,0):1}
    for _ in range(h):
        w={}
        def ad(k,v): 
            if v: w[k]=w.get(k,0)+v
        for (a,b,c),v in st.items():
            z=h-a-b; ad((a,b,c),v); ad((a+1,b,c),2*v*z); ad((a-1,b+1,c),2*v*a)
            ad((a+2,b,c),4*v*(z*(z-1)//2)); ad((a,b+1,c),4*v*z*a); ad((a-2,b+2,c),4*v*(a*(a-1)//2)); ad((a,b+1,c),v*z)
            if n%2 and c==0: ad((a,b,2),v); ad((a+1,b,2),2*v*z); ad((a-1,b+1,2),2*v*a)
        st=w
    if n%2:
        w={}
        def ad(k,v): 
            if v: w[k]=w.get(k,0)+v
        for (a,b,c),v in st.items():
            z=h-a-b; ad((a,b,c),v); ad((a+1,b,c),v*z); ad((a-1,b+1,c),v*a)
            if c<=1: ad((a,b,c+1),v)
        st=w
    p=[0]*(2*n+1)
    for (a,b,c),v in st.items(): p[2*(a+2*b)+c]+=v         # both columns of a pair hold a+2b points
    return p
def pmul(a,b,D):
    r=[0]*min(D+1,len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j>D: break
                r[i+j]+=x*y
    return r
def expo(C,n,D):                                          # C[m]: m! * coefficient of z^m; returns labelled structures on n points
    from math import comb
    G=[[1]]
    for m in range(1,n+1):
        s=[0]
        for i in range(1,m+1):
            if C[i]: s=padd(s,[comb(m-1,i-1)*x for x in pmul(C[i],G[m-i],D)])
        G.append(s)
    return G
def mono(c,e): return [0]*e+[c]
NM=40; D=2*NM+1
Cd=[None,[1,1]]+[padd(pmul(mono(factorial(m)//2,2*(m-1)),[1,2,1],10**9),mono(factorial(m-1)//2,2*m) if m>=3 else [0]) for m in range(2,NM+1)]
Gd=expo(Cd,NM,10**9)
Hm=NM//2+1
Cr=[None,[1,0,0,0,1]]+[padd(mono(factorial(m)//2*2**(m-1),4*(m-1)),mono(1,8) if m==2 else mono(factorial(m-1)//2*2**m,4*m)) for m in range(2,Hm+1)]
Gr=expo(Cr,Hm,10**9)
def quarter(n):
    from math import comb
    h=n//2; p=Gr[h]
    if n%2:
        p=padd(p,[0]+Gr[h])
        for m in range(1,h+1): p=padd(p,pmul(mono(comb(h,m)*factorial(m)*2**(m-1),4*m),Gr[h-m],10**9))
    return p
o1=[];o2=[]
for n in range(1,NM+1):
    F=fixed(n); tot=[0]*(2*n+1)
    for c,q in ((1,F),(2,vert(n)),(1,half(n)),(2,Gd[n]),(2,quarter(n))):
        assert all(x==0 for x in q[2*n+1:]); tot=padd(tot,[c*x for x in q])
    assert all(x%8==0 for x in tot); o1.append(tot[n]//8); o2.append(sum(tot)//8)
    if n<=17: assert F[n]==T['A279444']['t'][n-1]
    if n<=16: assert sum(F)==T['A197458']['t'][n]
report('A279452',o1,1); report('A279454',o2,1)

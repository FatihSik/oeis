import subprocess,sys,time
from math import comb,gcd
from ext import load,report
from concurrent.futures import ThreadPoolExecutor
T=load()
def run(mode,sh,k,n0,n1):
    def one(n): return subprocess.run(['./placesym',mode,sh,str(k),str(n),str(n)],capture_output=True,text=True,check=True).stdout
    with ThreadPoolExecutor(4) as ex: return {int(l.split()[0]):tuple(map(int,l.split()[1:])) for l in ex.map(one,range(n1,n0-1,-1))}
def sq(a,fa,mode,k,n1,F):
    t=time.time(); off=T[a]['off']; R=run(mode,'sq',k,off,n1); o=[]
    for n in range(off,n1+1):
        V,H,Q,D=R[n]; s=F(n)+2*V+H+2*Q+2*D; assert s%8==0,(a,n); o.append(s//8)
    pf=T[fa]['t']; assert all(F(n)==pf[n-T[fa]['off']] for n in range(max(off,T[fa]['off']),T[fa]['off']+len(pf)) if n<=n1),fa
    report(a,o,off,T); print('   %.1fs'%(time.time()-t),flush=True)
def tri(a,fa,k,n1,F):
    t=time.time(); off=T[a]['off']; R=run('line','tri',k,off,n1); o=[]
    for n in range(off,n1+1):
        r,m=R[n]; s=F(n)+2*r+3*m; assert s%6==0,(a,n); o.append(s//6)
    pf=T[fa]['t']; assert all(F(n)==pf[n-T[fa]['off']] for n in range(max(off,T[fa]['off']),T[fa]['off']+len(pf)) if n<=n1),fa
    report(a,o,off,T); print('   %.1fs'%(time.time()-t),flush=True)
def data(a): return lambda n:T[a]['t'][n-T[a]['off']]
def poly(num,den,a,n0):
    def F(n):
        if n<n0: return data(a)(n)
        v=sum(c*n**e for e,c in num.items()); assert v%den==0; return v//den
    return F
# fixed counts: V. Kotesovec (A172136, A201248), A. Woods (A194788)
kn=poly({10:1,8:-90,7:240,6:3235,5:-16320,4:-40530,3:396480,2:-231656,1:-3359520,0:6509280},120,'A172136',8)
L=5040
fe=poly({14:1,12:-L//48,11:L//30,10:673*L//720,9:-17*L//6,8:-1019*L//48,7:197*L//2,6:9772*L//45,5:-3443*L//2,4:47*L//4,3:74259*L//5,2:-1816352*L//105,1:-49376*L,0:90660*L},L,'A201248',6)
ki=poly({14:1,12:-189,11:252,10:15211,9:-38640,8:-649215,7:2408700,6:14771764,5:-75856200,4:-144099396,3:1198867488,2:-255900576,1:-7543005120,0:10617929280},5040,'A194788',6)
def tri3(n):                                              # non-collinear triples of the triangular grid
    c=0                                                   # collinear: end points p, p+(x,y); the middle one is one of gcd-1 points
    for x in range(-n+1,n):
        for y in range(0,n):
            if y==0 and x<=0: continue
            g=gcd(abs(x),y)
            if g>1:
                i0,i1=max(0,-x),n-1-max(0,x+y) if x+y>0 else n-1
                s=n-max(0,x,y,x+y,-x) 
                # number of (i,j) with i,j>=0, i+j<=n-1 and the same for (i+x,j+y)
                lo=max(0,-x); m=n-1-max(0,x+y)-lo
                if m>=0: c+=(g-1)*((m+1)*(m+2)//2)
    return comb(n*(n+1)//2,3)-c
def sq3(n): return (n-1)**2*n**2*(n+1)**2//6-2*sum((n-k+1)*(n-m+1)*gcd(k-1,m-1) for m in range(2,n+1) for k in range(2,n+1))
q=len(sys.argv)>1
if q:
    J=[('sq','A243720','A172136','knight',5,22,kn),('sq','A278686','A201248','fers',7,20,fe),('sq','A279116','A194788','king',7,20,ki),
       ('sq','A235454','A045996','line',3,30,sq3),('sq','A235455','A175383','line',4,20,data('A175383')),('sq','A235456','A194190','line',5,18,data('A194190')),('sq','A235457','A194191','line',6,16,data('A194191')),
       ('tri','A234351','A194131',3,30,tri3),('tri','A234352','A194132',4,22,data('A194132')),('tri','A234353','A194133',5,20,data('A194133')),('tri','A234354','A194134',6,19,data('A194134'))]
else:
    J=[('sq','A243720','A172136','knight',5,60,kn),('sq','A278686','A201248','fers',7,50,fe),('sq','A279116','A194788','king',7,50,ki),
       ('sq','A235454','A045996','line',3,100,sq3),('sq','A235455','A175383','line',4,50,data('A175383')),('sq','A235456','A194190','line',5,24,data('A194190')),('sq','A235457','A194191','line',6,20,data('A194191')),
       ('tri','A234351','A194131',3,100,tri3),('tri','A234352','A194132',4,60,data('A194132')),('tri','A234353','A194133',5,42,data('A194133')),('tri','A234354','A194134',6,27,data('A194134'))]
for j in J: (sq if j[0]=='sq' else tri)(*j[1:])

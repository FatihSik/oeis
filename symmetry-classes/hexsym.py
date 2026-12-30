import subprocess,sys
from ext import load,report
T=load(); N=int(sys.argv[1]); g=lambda a,n:T[a]['t'][n-T[a]['off']]
R={int(l.split()[0]):tuple(map(int,l.split()[1:])) for l in subprocess.run(['./hexrot',str(N)],capture_output=True,text=True,check=True).stdout.splitlines()}
o={a:[] for a in ('A197550','A197551','A197552','A197553','A197554')}
for n in range(1,N+1):
    F=g('A001207',n); Ra=g('A347257',n); Rb=g('A347258',n)+(g('A001207',n//2) if n%2==0 else 0)
    if n<=35: assert Ra+Rb==2*g('A030225',n)
    r120,r60=R[n]; r180=6*g('A006535',n)-F-2*r120-2*r60
    assert r180>=0
    for a,x,d in (('A197550',F+r180,2),('A197551',F+2*r120+3*Ra,6),('A197552',F+2*r120+3*Rb,6),('A197553',F+Ra,2),('A197554',F+Rb,2)):
        assert x%d==0,(a,n); o[a].append(x//d)
for a in o: report(a,o[a],1,T)

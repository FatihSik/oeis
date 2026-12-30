import json,subprocess,sys,time
from math import factorial
T=json.load(open('terms.json')); N=int(sys.argv[1]); np=int(sys.argv[2]); t0=time.time()
def isp(n):
    if n%2==0: return False
    d,s=n-1,0
    while d%2==0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
P=[]; q=2**60-1
nb=int(sys.argv[3])
while len(P)<nb:
    if isp(q): P.append(q)
    q-=2
R=[]
for p in P:
    pr=[subprocess.Popen(['./nested',str(N),str(p),str(i),str(np)],stdout=subprocess.PIPE,text=True) for i in range(np)]
    s=[[0]*(N+1) for _ in range(8)]
    for x in pr:
        for r,l in zip(s,x.communicate()[0].splitlines()):
            for i,y in enumerate(map(int,l.split())): r[i]=(r[i]+y)%p
    iv=pow(factorial(N),-1,p); R.append([[y*iv%p for y in r] for r in s]); print('prime done %.1fs'%(time.time()-t0),flush=True)
def crt(rs,ps):
    x,m=0,1
    for r,p in zip(rs,ps): t=(r-x)*pow(m,-1,p)%p; x+=m*t; m*=p
    return x
names={0b000:'A318566',0b100:'A323788',0b110:'A323789',0b111:'A323790',0b101:'A323791',0b011:'A323792',0b001:'A323793',0b010:'A323794'}   # bits: outer, middle, inner is a set
for b,a in names.items():
    full=[crt([R[i][b][n] for i in range(nb)],P) for n in range(N+1)]; less=[crt([R[i][b][n] for i in range(nb-1)],P) for n in range(N+1)]
    off=T[a]['off']; o=full[off:]; pub=T[a]['t']
    print(a,'published match',o[:len(pub)]==pub,'terms',off+len(pub)-1,'->',N,'stable under one prime fewer',full==less,'last',o[-1],flush=True)
    open(f'b-files/b{a[1:]}.txt','w').write(''.join(f'{i+off} {x}\n' for i,x in enumerate(o)))

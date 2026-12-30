import json,subprocess,sys,time
T=json.load(open('terms.json'))
for k,a,f in ((6,'A359022','A219925'),(7,'A359023','A219926'),(8,'A359024','A219927'),(9,'A359025','A219928'),(10,'A359026','A219929')):
    N=int(sys.argv[1]) if len(sys.argv)>1 else (500 if k<9 else 400); t0=time.time()
    R=[list(map(int,l.split())) for l in subprocess.run(['./sqtile',str(k),str(N)],capture_output=True,text=True,check=True).stdout.splitlines()]
    sq=T['A224239']['t'][k-1]; out=[]; ok=True
    for n,F,S1,S2,S3 in R:
        s=F+S1+S2+S3
        if s%4: ok=False
        out.append(sq if n==k else s//4)
    pub=T[a]['t']; fx=T[f]['t']
    print(k,a,'published match',out[:len(pub)]==pub,len(pub),'fixed match',[r[1] for r in R][:len(fx)]==fx,'div',ok,'digits',len(str(out[-1])),'%.1fs'%(time.time()-t0),flush=True)
    open(f'b-files/b{a[1:]}.txt','w').write(''.join(f'{n} {x}\n' for n,x in enumerate(out)))

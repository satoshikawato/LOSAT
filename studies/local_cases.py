"""Fallback experiments, same release executable across all paths without diagnostics."""
from within import run,job
if job=='size':
    for n in (4,8,16,32,64,128,256,512,1024):
        run('near',n=n,reps=5 if n<=128 else 2 if n<=256 else 1,modes=('off','force','auto') if n<=128 else ('off','force'))
elif job=='var':
    for p in ['real','real_unsorted','mixed','sorted','family']:
        run(p,128,reps=2,modes=('off','force','auto'))
    for n,l,t in [(1,30,1),(32,30,4),(128,100,4),(32,900,4),(4096,30,4),(32,300,1),(32,300,16)]:
        run('near',n=n,l=l,t=t,reps=2,modes=('off','force','auto'))
    for kind,k in [('extra',1),('shuffle',12)]:run('near',kind=kind,k=k,reps=2,modes=('off','force'))
elif job=='grow':
    for p in ['near','diverse']:
        for k in [1,2,4,12,80]:
            run(p,k=k,reps=5 if k<=4 else 3 if k<=12 else 1,modes=('off','force'))

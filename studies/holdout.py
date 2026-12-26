"""Large DB on local runner using the same executable. Each first launch has rep=0."""
from within import run,job
if job=='priority':
    for n,k,p in [(32,12,'near'),(32,12,'diverse'),(32,80,'near'),(32,80,'diverse'),(128,12,'near'),(128,12,'diverse')]:
        run(p,n=n,k=k,reps=0,modes=('off','force','auto'))
elif job=='other':
    for p in ['real','real_unsorted','mixed','sorted','family']:
        run(p,n=128,reps=1,modes=('off','force','auto'))
    for n,l,t in [(1,30,1),(32,30,4),(128,100,4),(32,900,4),(4096,30,4),(32,300,1),(32,300,16)]:
        run('near',n=n,l=l,t=t,reps=1,modes=('off','force','auto'))
    for kind,k in [('extra',1),('shuffle',12)]:run('near',kind=kind,k=k,reps=1,modes=('off','force'))

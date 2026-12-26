from pathlib import Path as P
import statistics as st
from collections import defaultdict
import csv,sys,math
def wr(path,rows):
 if not rows:return
 with path.open('w',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def merge(paths,root):
 trials=[];pairs=[];summary=[]
 for p in paths:
  rows=list(csv.DictReader(p.open(encoding='utf-8-sig')))
  if not rows:continue
  dev={x['rep']:x for x in rows if x['mode']=='dev'}
  trials.extend(rows)
  for v in dict.fromkeys(x['mode'] for x in rows):
   ls=[x for x in rows if x['mode']==v and x['rep']!='0' and x['rep'] in dev]
   if not ls:continue
   head={k:ls[0][k] for k in ['case','task','threads','build','group','mode','run']}
   b=[dev[r['rep']] for r in ls]
   r=dict(**head,n=len(ls),new=sum(z['vs_dev']!='True' for z in ls),ncbi_diff=sum(z['vs_ncbi']!='True' for z in ls),rows=ls[0]['rows'],maxgap_ms=max(float(z['maxgap']) for z in ls)*1e3)
   us=[dict(**head,rep=z['rep']) for z in ls]
   for field,key,den,goal in [('wall','wall_s',1,.90),('cpu','cpu_s',1,1.),('rss','rss_mib',1024,.70),('anon','anon_mib',1024,.70)]:
    f=lambda z:float(z[field])/den
    a=list(map(f,ls));d=list(map(f,b))
    m=st.median(a);m0=st.median(d)
    r[key]=m;r[key+'_min']=min(a);r[key+'_max']=max(a);r[key+'_dev']=m0;r[key+'_delta']=m0-m;r[key+'_shortfall']=max(0,m-m0*goal)
    r[field+'_pct']=100*(1-m/m0) if m0 else 0.
    for z,s,t in zip(us,a,d):z[field+'_pct']=100*(1-s/t) if t else 0.
    r[field+'_paired']=st.median(z[field+'_pct'] for z in us)
   for z,x,y in zip(us,ls,b):
    z['speedup']=float(y['wall'])/float(x['wall'])
    z['joint']=int(z['wall_pct']>=10 and z['rss_pct']>=30 and z['anon_pct']>=30 and x['vs_dev']=='True' and x['vs_ncbi']=='True' and int(x['rc'])==0)
   r.update(speedup=st.median(z['speedup'] for z in us),wins=sum(z['wall_pct']>0 for z in us),joint=sum(z['joint'] for z in us),passed=int(r['wall_pct']>=10 and r['rss_pct']>=30 and r['anon_pct']>=30 and not r['new'] and not r['ncbi_diff']))
   pairs+=us;summary.append(r)
   print(r['group'],v,len(ls),*[round(r[k],3) for k in ['wall_s','wall_pct','wall_paired','cpu_pct','rss_pct','anon_pct','wins','joint','new','ncbi_diff']])
 wr(root/'trials.csv',trials);wr(root/'paired.csv',pairs);wr(root/'summary.csv',summary)
if __name__=='__main__':
 root=P(sys.argv[1]);merge(sorted(root.glob('*/trials.csv')),root)

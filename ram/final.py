"""Holdouts. The selected variants are frozen in selection.json before any holdout."""
import json, os, pathlib, collections, statistics as st, re, subprocess as sp
def evaluate(b):
    group=b.case
    cfg=json.loads(pathlib.Path('selection.json').read_text())
    chosen,percent,changes=cfg
    inp=b.data(*{
        'small':(12,1024),'large':(80,1024),'many':(12,4096),'largest':(80,4096),
        'short1t':(12,1024),'random60':(6000,2000,'60',20261226),
        'mixed':(6000,412,'var',76543),'mixed1t':(1600,412,'var',88231),
        'smallrand':(2000,2000,'60',20261226),'calib2':(2400,2000,'60',938222),
        'random60x2':(6000,4000,'60',20261226),'sensitivity':(1200,2000,'60',19448),
        'tiny':(1000,2000,'60',20261226)
    }[group])
    # Whole DB > 32 MiB. Avoid repeatedly entering the reader on every single batch.
    # This is an experimental driver decision before exec, using the existing .psq size.
    if sum(v[0] for k,v in inp[3]['files'].items() if k.endswith('.psq')) > (32<<20):
        changes['LOSAT_X_BPCACHE_MIN']='20000'
    new=('newbin',{**b.cache(percent)[1],**changes})
    modes={'A':b.base,'B'+str(chosen):b.fixed(1000*chosen),'C':new}
    if group in ('small','large','many','random60','mixed','mixed1t','short1t','calib2','tiny'):
        modes['B10']=b.fixed(10000)
        modes['B20']=b.fixed(20000)
    if group in ('small','large','many'):modes['C0']=b.cache(50)
    if group in ('mixed','random60','calib2','tiny'):
        modes.update({'off':('newbin',{}),'B0':b.fixed(0),'C0':b.cache(50)})
    if group=='calib2':
        modes.update({'B'+str(k):b.fixed(k*1000) for k in (40,50,60,80,100)})
        modes.update({'C'+str(k):b.cache(k) for k in (25,50,75)})
    if group=='sensitivity':
        modes.update({'C0':b.cache(50),'C32':('newbin',{**new[1],'LOSAT_X_BPLK16':'0'}),'Cinline':('newbin',{**new[1],'LOSAT_X_BPLKPAHEAD':'0'}),'A32':('devbin',{'LOSAT_X_BPLK16':'0'}),'B60':b.fixed(60000),'B80':b.fixed(80000),'noL3':('newbin',{'LOSAT_X_BPCACHE':'25','LOSAT_X_BPCACHE_L3':'0'})})
        ctrl=b.run('newbin',inp,b.t,{**new[1],'LOSAT_X_BPCACHE_LOG':'1'},'plan',-1,'plan')
        ends=list(dict.fromkeys(re.findall(r'CACHE_BLOCK start=(?:\d+) end=(\d+)', '\n'.join(ctrl['lines']))))
        if ends:modes['replay']=('newbin',{'LOSAT_X_BPCACHE_ENDS':','.join(ends)})
    b.log('selection',selection=cfg)
    rows=b.measure(inp,modes,reps=5 if group in ('sensitivity','smallrand') else 3)
    if group in ('small','mixed','random60','many','short1t','large'):
        median=lambda x:st.median(y['ns'] for y in rows[x])
        close=[k for k in modes if k!='A' and 1.025<=median(k)/median('A')<=1.075]
        if close:
            for rep in (4,5):
                for k in (['A',*close] if rep==4 else [*close[::-1],'A']):
                    r=b.run(*[modes[k][0],inp,b.t,modes[k][1],k,rep])
                    assert r['sha']==rows['A'][0]['sha']
    if group=='sensitivity':
        for k in ('A','C'):
            db,q,paths,d=inp
            cmd=['perf','stat','-e','cycles,instructions,cache-references,cache-misses,LLC-loads,LLC-load-misses','./'+modes[k][0],'blastp','-db',str(db),'-query',str(q),'-num_threads',str(b.t),'-outfmt','6','-out','perfout']
            try:
                sp.run(['cat',*paths],stdout=sp.DEVNULL,check=True)
                r=sp.run(cmd,env={**os.environ,**modes[k][1]},capture_output=True)
                b.log('perf',label=k,cmd=cmd,exit=r.returncode,text=r.stderr.decode(),sha=b.sha('perfout') if not r.returncode else '')
            except FileNotFoundError:b.log('perf',label=k,cmd=cmd,exit=-1,text='perf unavailable')

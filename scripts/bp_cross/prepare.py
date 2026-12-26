import hashlib, json, re, subprocess, time, os, pathlib, shutil
from pathlib import Path
env = dict(os.environ, NCBI_DONT_USE_NCBIRC='1', NCBI_DONT_USE_LOCAL_CONFIG='1', BLAST_USAGE_REPORT='false')
D=Path("inputs"); D.mkdir(exist_ok=True)
out=Path("out"); out.mkdir(exist_ok=True)
F=Path("work/LOSAT/tests/fasta")
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):
    return [''.join(v.splitlines()[1:]) for v in p.read_text().split('>')[1:]]
aa=read(F/'AP027131.faa')
aa2=read(F/'AP027132.faa')
gb=[''.join(s.split()) for s in re.findall(r'/translation="([^"]+)"',(F/'MG1655.gb').read_text())]
assert (len(aa),len(aa2),len(gb))==(595,573,4300)
meta={'source':{f.name:sha(f) for f in (F/'AP027131.faa',F/'AP027132.faa',F/'MG1655.gb')},'files':{},'build':{},'version':subprocess.check_output(['makeblastdb','-version'],env=env).decode()}
def write(name,seqs):
    p=D/(name+'.faa');p.write_text(''.join(f'>{name}_{i+1}\n{s}\n' for i,s in enumerate(seqs)))
    meta['files'][name]=[len(seqs),sum(map(len,seqs)),sha(p)]
def make(name,seqs):
    write(name, seqs)
    cmd=['makeblastdb','-dbtype','prot','-blastdb_version','4','-in',str(D/(name+'.faa')),'-out',str(D/name)]
    t=time.perf_counter()
    subprocess.run(cmd,check=True,env=env,stdout=subprocess.DEVNULL)
    meta['build'][name]=[cmd,time.perf_counter()-t]
for n in (1,2,4,8,12,16,24,32,48,64,96,120,192,256,595):
    write('q'+str(n),aa[:n])
write('ec96',gb[:96])
write('ec512',gb[:512])
make('hep',aa2)
make('mixed',gb+aa2)
make('big',(gb+aa2)*6)
print(meta['files'])
(out/'inputs.json').write_text(json.dumps(meta,indent=2))

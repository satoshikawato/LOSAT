import bisect,collections,struct,subprocess,sys
from pathlib import Path
rows=[]
for line in subprocess.check_output(['nm','-nC',sys.argv[1]]).decode().splitlines():
 r=line.split(maxsplit=2)
 if len(r)==3 and r[1] in 'tTwW':rows.append((int(r[0],16),r[2]))
idx=[x[0] for x in rows]
c=collections.Counter()
for pc, in struct.iter_unpack('Q',Path('samples.pc').read_bytes()):
 i=bisect.bisect_right(idx,pc)-1
 name=rows[i][1] if i>=0 and pc<idx[-1]+65536 else 'external'
 c[name]+=1
for name,n in c.most_common():print(n,round(n*100/c.total(),2),name)

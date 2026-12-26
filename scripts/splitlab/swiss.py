"""Verify one NCBI-distributed database. Inputs are the unmodified archive and NCBI's sequences."""
import os,subprocess as sp,hashlib
from pathlib import Path
import measure
from common import sha
def fetch(name):
    url='https://ftp.ncbi.nlm.nih.gov/blast/db/'+name
    sp.run(['curl','-fsSL','--max-time','300','--retry','2',url,'-o',name],check=True)
def prepare(case,root,parsed,version):
    for name in ['swissprot.tar.gz','swissprot.00.tar.gz']:
        try:
            fetch(name+'.md5')
            fetch(name)
        except sp.CalledProcessError:
            continue
        assert hashlib.md5(Path(name).read_bytes()).hexdigest()==Path(name+'.md5').read_text().split()[0]
        break
    else: raise RuntimeError('Swiss-Prot not available')
    # Only extract plain Swiss-Prot DB files under an empty directory.
    import tarfile,re
    dest=root/'db'
    dest.mkdir()
    with tarfile.open(name,'r:gz') as tf:
        for item in tf:
            if not item.isfile() or not re.fullmatch(r'swissprot[.a-z0-9_]+',item.name): continue
            with tf.extractfile(item) as src,(dest/item.name).open('wb') as out:
                import shutil
                shutil.copyfileobj(src,out)
    db=dest/'swissprot'
    if not db.with_suffix('.pin').exists() and not db.with_suffix('.pal').exists():db=dest/'swissprot.00'
    prefix=['blastdbcmd','-db',str(db),'-dbtype','prot']
    desc=sp.check_output(prefix+['-info']).decode()
    print(desc)
    assert "BLASTDB Version: 5" in desc
    q=root/'q.faa'
    with q.open('wb') as out, sp.Popen(prefix+['-entry','all','-outfmt','%s'],stdout=sp.PIPE) as proc:
        i=0
        for s in proc.stdout:
            if len(s.rstrip())<120:continue
            out.write(b'>q%d\n%s\n'%(i+1,s[:120]))
            i+=1
            if i>=512: break
        proc.stdout.close()
        if proc.poll() is None: proc.terminate()
    assert i==512
    Path('results/swiss.faa.txt').write_bytes(q.read_bytes())
    return db,q,dict(archive=name,archive_sha=sha(Path(name)),db_meta=desc,query_sha=sha(q),queries=i,query_aa=i*120)
os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:4])
measure.prepare=prepare
measure.run("swiss",1,"cli",5)

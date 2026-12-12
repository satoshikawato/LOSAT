"""Check the controls, every timed/warm-up output and both boundary runs."""
import json
from pathlib import Path
from check_results import verify

root=Path(__file__).resolve().parent
binaries={
    'final':'4a147f99b156eee2895585d0838e8211e98bdcaea1c9702f633bb7042bfd2623',
    'round1':'814381d98182cefc6da682aebab9cbf02b7d12192a6162ccd09a88243822630d',
    'domain-initial':'7e1b736a1a3511ded48e32d62ecef8fca138be3c0155e486a250a4726477f93a',
}
def verify_file(path,build):
    count=0
    for job in json.loads(path.read_text()):
        assert job['status']=='success'
        assert len(job['result'])==len(job['env'])==len(job['raw'])//13
        for env in job['env']:
            assert env['binary_sha256']['D']=='41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc'
            assert env['binary_sha256']['L']==binaries[build]
        for row,_ in verify(job):
            records=[x for x in job['raw'] if x['label'].startswith(row['code']+'-')]
            assert len(records)==13 and records[0]['rows']>0
            assert len({(x['sha'],x['err_sha'],x['length'],x['rows'],x['exit']) for x in records})==1
            count+=len(records)
    return count
if __name__=='__main__':
    for build,directory in [('final',root),('round1',root/'round1')]:
        count=sum(verify_file(directory/(name+'.json'),build) for name in ['measurements','large','diverse'])
        assert count==520
        edges=json.loads((directory/'edge-results.json').read_text())['edge']
        assert len(edges)==18
        for row in edges:
            assert set(row['arms'])==set('NDLS') and row['arms']['N']['rows']>0
            assert all(x==row['arms']['N'] and x['exit']==0 for x in row['arms'].values())
        print(build,count,'benchmark processes and',len(edges),'edge cases verified')
    assert verify_file(root/'domain-initial.json','domain-initial')==26
    print('both initial domain comparisons verified')

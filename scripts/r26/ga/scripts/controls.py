#!/usr/bin/env python3
"""From checkout root: python3 scripts/controls.py CONTROL_DIR. Prepares FASTAs only."""
import json,sys
from pathlib import Path
import dead_bench, general_bench
DIGESTS={
  'main':('b08b191782608e9a5de18e2197589f8a3b145e148fd04f990f8810aa79371d90','3f77da34ccf608ba43925e631fbcfd894fe044e4765d95f9cb8f487a7b21d4b3'),
  'real':('f01726e3c4a5457ae8de745939d9e18b8ada0244eba012bd6ef73c4ad67f5ea6','0aa40696909a7a52166b07d14462c877ed774f4c64f9ccba8e866772d5356a06'),
  'short':('e3680e48dd4a236a0d446f631065f25837288e5d4e8d22634fcc8b7d74ece360','3d7fdcb2649ed1751f051a1c6d9bc7495e89e9618bab2ebdd2c24d28d82f4b93')
}
def generate(folder,case):
    dest=folder/case
    dest.mkdir(parents=True,exist_ok=True)
    if case=='short':
        d=general_bench.prepare(dest,case,26122841)
    else:
        d=dead_bench.prepare(dest,*dead_bench.CASES[case])
    assert (d['db_sha256'],d['query_sha256']) == DIGESTS[case]
    if case!='main':
        ss=(dest/'db.fa').read_bytes().splitlines()[1::2]
        same=[i for i,x in enumerate(ss,1) if x==ss[0]]
        assert same==([1,2823] if case=='real' else [1,2])
        assert (dest/'q.fa').read_bytes().splitlines()[1] in ss[0]
        d['tie_ids']=['s%d'%i for i in same]
    print(case,json.dumps(d))
    (dest/'control.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':
    for name in sys.argv[2:] or DIGESTS:generate(Path(sys.argv[1]).resolve(),name)

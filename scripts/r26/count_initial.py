# Run on a scratch copy only. Count M HSPs and accumulated extension starts per subject,
# before preliminary sorting and gapped filtering.
from pathlib import Path as P
import sys
p=P(sys.argv[1])/'LOSAT/src/algorithm/blastp/blast_engine/prelim_kernel.rs'
t=p.read_text()
a='        let mut init_hsps = std::mem::take(&mut scratch.init_hsps);'
i=t.index(a);j=t.index('        let scanned = ScannedSubject {',i)
u=t[i:j]
u=u.replace(a,a+'\n        let mut r26_ext=0u64;')
x='let Some(ungapped_hit) = $extend('
u=u.replace(x,'r26_ext+=1;\n                    '+x)
u=u.replace('let extended = unsafe {','r26_ext+=1; let extended = unsafe {')
print('Extension forms instrumented',u.count('r26_ext+=1;'))
u+='        eprintln!("[INITIAL] {} {}", init_hsps.len(),r26_ext);\n'
u=t[:i]+u+t[j:]
p.unlink();p.write_text(u)

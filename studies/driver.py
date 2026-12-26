"""Standalone property checks. python3 studies/driver.py [patched repository root]
No Cargo deps. Extract the identical production fold, Work and Plan::scan bodies.
The fixture supplies mock lookup cells and a deterministic extension callback.
"""
from pathlib import Path
import hashlib
import subprocess as sp
import sys
import tempfile

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".")
shared = Path("LOSAT/src/algorithm/blastp/blast_engine/shared_two.rs")
diag = Path("LOSAT/src/algorithm/common/diag_entry.rs")
def read(rel):
    for p in [root / rel, root / "variant" / rel, root / "work" / rel]:
        if p.is_file():
            print(p.name, hashlib.sha256(p.read_bytes()).hexdigest(), flush=True)
            return p
    raise FileNotFoundError(rel)

src = read(shared).read_text()
ref = read(diag).resolve()
stubs = """
use super::diag_entry::{DiagStruct, DiagRing, DiagTable, x_test_hit};
trait XCell { fn hits(&self, _: &()) -> &[Hit]; }
#[derive(Copy,Clone)]
struct Hit(i32);
impl Hit { fn q(self) -> i32 {self.0} }
impl XCell for Vec<Hit> { fn hits(&self, _: &()) -> &[Hit] { self } }
struct BlastAaLookupTable<K> { backbone: Vec<K>, overflow: () }
"""
body = (src[src.index("use std::sync"):src.index("fn eligible")]
        + src[src.index("#[inline]\nfn fold"):src.index("fn build<")]
        + src[src.index("#[derive(Default, Copy, Clone)]\nstruct Part"):])
test = Path(__file__).with_suffix(".rs").read_text()
with tempfile.TemporaryDirectory() as d:
    p = Path(d) / "check.rs"
    p.write_text(f'#![allow(dead_code)]\n#[path="{ref}"] mod diag_entry;\nmod test {{\n'
                 + stubs + body + test + '}\nfn main(){test::check()}\n')
    sp.run(["rustc","--version"],check=True)
    sp.run(["rustc","-O","--edition=2021",str(p),"-o",str(p.with_suffix(""))],check=True)
    sp.run([str(p.with_suffix(""))],check=True)

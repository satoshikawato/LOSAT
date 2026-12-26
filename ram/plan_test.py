"""Build scheduling tests directly from the instrumented source. No search kernels are simulated."""
from pathlib import Path
import subprocess as sp
s=Path('LOSAT/src/algorithm/blastp/blast_engine.rs').read_text()
xs=s[s.index("fn x_cache_log()"):s.index("fn x_cache_applies(")]+s[s.index("fn x_cache_level("):]
lookup=Path('LOSAT/src/algorithm/tblastx/lookup/mod.rs').read_text()
def extract(needle):
    i=lookup.index('pub(crate) fn '+needle+'(')
    return lookup[i:lookup.index('\n}',i)+2]
prog="""mod seq_range{pub struct RangedBatch { pub searched:std::ops::Range<usize> }}
mod x_lookup_ahead{pub fn x_bp_lkp_ahead()->bool {true}}
fn x_bplk16()->bool {true}
const BLASTP_OFFSET_ARRAY_SIZE: usize=4096;
type DiagStruct = u32;
type OffsetPair = [i32;2];
mod algorithm{ pub mod tblastx{pub mod lookup{
pub const LOOKUP_ALPHABET_SIZE:usize=28;
const PV_ARRAY_BTS:usize=5;
"""+'\n'.join(extract(n) for n in ('compute_backbone_size','compute_mask','x_pv_words','x_pv_ncbi_words'))+'}}}\n'+xs+r"""
fn main(){
    use std::env::{set_var,remove_var};
    assert!(!x_cache_requested());
    assert_eq!(x_cache_size(65535,1,10).0,2);
    assert_eq!(x_cache_size(65535,2,10).0,4);
    assert_eq!(x_cache_size(32728,1,10).1,32768*4);
    assert_eq!(x_cache_size(32729,1,10).1,65536*4);
    let letters=vec![100;1201];
    let batches:Vec<_>=(0usize..1201).step_by(100).map(|i|seq_range::RangedBatch{searched:i..(i+100).min(1201)}).collect();
    let counts=vec![386000;13];
    let plan=|limit,n|x_cache_plan(&batches,&letters,&counts,limit,n);
    set_var("LOSAT_X_BPCACHE","50");
    set_var("LOSAT_X_BPCACHE_L3","0");
    assert!(plan(4194304,4).is_none());
    set_var("LOSAT_X_BPCACHE_L3","1");
    set_var("LOSAT_X_BPCACHE_L2","1048576");
    assert_eq!(plan(4194304,4).unwrap().len(),13);
    set_var("LOSAT_X_BPCACHE_L3","1073741824");
    assert_eq!(plan(4194304,4).unwrap(),vec![0..1000,1000..1201]);
    set_var("LOSAT_X_BPCACHE_NARROW","1");
    assert_eq!(plan(4194304,4).unwrap(),vec![0..600,600..1201]);
    remove_var("LOSAT_X_BPCACHE_NARROW");
    set_var("LOSAT_X_BPCACHE_ENDS","400,800,1201");
    assert_eq!(plan(4194304,4).unwrap(),vec![0..400,400..800,800..1201]);
    set_var("LOSAT_X_BPCACHE_ENDS","401,1201");
    assert!(plan(4194304,4).is_none());
    set_var("LOSAT_X_BPCACHE_ENDS","1201");
    assert!(plan(4194304,4).is_none());
    remove_var("LOSAT_X_BPCACHE_ENDS");
    let mut n=0;
    for mb in [1,2,4,8,16,32,48,64,128,256]{
        set_var("LOSAT_X_BPCACHE_L3",(mb*1048576).to_string());
        for p in [1,12,25,50,75,100]{
            set_var("LOSAT_X_BPCACHE",p.to_string());
            for t in [1,2,4,8,16]{
                let mut end=0;
                let v=plan(4194304,t).unwrap();
                for rng in v {
                    assert_eq!(end,rng.start);
                    assert!(rng.end>rng.start);
                    assert!(rng.end==1201 || rng.end%100==0);
                    assert!((rng.end-rng.start).div_ceil(100)*386000<=4194304);
                    end=rng.end;
                }
                n+=1;assert_eq!(end,1201);
            }
        }
    }
    println!("passed {} topology and budget combinations plus word, width, diagonal, override and fallback boundaries",n);
}
"""
Path('plan_tests.rs').write_text(prog)
sp.run(['rustc','--edition=2021','-O','plan_tests.rs','-o','plan_tests'],check=True)
sp.run(['./plan_tests'],check=True)

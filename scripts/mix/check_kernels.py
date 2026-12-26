#!/usr/bin/env python3
"""Standalone checks for LOSAT's experimental mix patch. Pass a parent of base/ and trial/. Uses rustc only."""
from pathlib import Path
import subprocess,os,sys,tempfile,hashlib,difflib
root=Path(sys.argv[1] if len(sys.argv)>1 else ".").resolve()
base=root/'base/LOSAT/src'
trial=root/'trial/LOSAT/src'
assert (base/'algorithm/common/diag_entry.rs').is_file()
def grab(path,*spans):
    lines=(path).read_text().splitlines(True)
    return ''.join(''.join(lines[start-1:end])+'\n' for start,end in spans)
def both(name,*spans):
    assert (base/name).read_bytes()==(trial/name).read_bytes()
    return grab(base/name,*spans)
def getfn(path,name):
    s=path.read_text()
    pos=s.index('fn '+name)
    pos=s.rfind('\n',0,pos)+1
    b=s.index('{',pos);brackets=0
    for end,c in enumerate(s[b:],b):
        if c=='{':brackets+=1
        if c=='}':
            brackets-=1
            if brackets==0:return s[pos:end+1]+'\n'
    raise AssertionError(name)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
print("Rust source deltas against local base",flush=True)
import re
for p in sorted(trial/p for p in re.findall(r'^diff --git a/LOSAT/src/(\S+)', (root/'port.patch').read_text(), re.M)):
    if not (base/p.relative_to(trial)).exists() or digest(base/p.relative_to(trial))!=digest(p):
        print(digest(p),p.relative_to(trial), flush=True)
assert (trial/'utils/glibc_fma_libm.rs').read_bytes().startswith((base/'utils/glibc_fma_libm.rs').read_bytes())
assert (trial/'utils/glibc_fma_libm/tables.rs').read_bytes()==(base/'utils/glibc_fma_libm/tables.rs').read_bytes()
for name in ['x_seed_fused.rs']:
    assert (trial/'algorithm/blastp'/name).read_bytes().startswith((base/'algorithm/blastp'/name).read_bytes())
direct='algorithm/tblastx/lookup/x_clut_direct.rs'
comp='algorithm/tblastx/lookup/compressed.rs'
diag=trial/'algorithm/blastp/x_deadline.rs'
fused=base/'algorithm/blastp/x_seed_fused.rs'
rs=r'''
#![allow(dead_code,unused_imports,unused_variables)]
mod base {pub mod glibc_fma_libm; pub mod x_logclone;}
mod trial {pub mod glibc_fma_libm; pub mod x_logclone;}
fn check_log(){
    let mut xs=vec![0.0,-0.0,-1.0,f64::INFINITY,f64::NEG_INFINITY,f64::MIN_POSITIVE,f64::from_bits(1),f64::MAX];
    for bound in [0x3fee000000000000_u64,0x3ff1090000000000,0x3ff0000000000000,0x0010000000000000,0x7feffffffffff000]{
        for bits in bound-32..=bound+32 {xs.push(f64::from_bits(bits));}
    }
    for exp in [1u64,2,512,1022,1023,1024,1500,2045]{
        for bin in 0..128 {
            let center=(exp<<52)+(bin<<45);
            for i in center-1..=center+1 {xs.push(f64::from_bits(i));}
        }
    }
    let mut seed=0x4fe138u64;
    for _ in 0..24000 {
        seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;
        xs.push(f64::from_bits(seed & 0x7fefffffffffffff));
    }
    let mut checked=0;
    for off in 0..4{
        let vals=&xs[off..];
        let mut a=vec![1.;vals.len()];let mut b=vec![1.;vals.len()];
        base::x_logclone::log_slice(vals,&mut a);
        trial::x_logclone::log_slice(vals,&mut b);
        for (i,(l,r)) in a.iter().zip(&b).enumerate(){assert_eq!(l.to_bits(),r.to_bits(),"x={:?}",vals[i]);}
        checked+=a.len();
    }
    assert!(trial::glibc_fma_libm::k26_logs(&[1.,1.,1.,1.],&mut [0.;4]));
    println!("L: {} inputs, {} paired scalar-vs-vector to_bits checks (4 start offsets, all tails), zero mismatches",xs.len(),checked);
}
mod diagonal {
''' + both('algorithm/common/diag_entry.rs',(15,191)) + grab(fused,(1042,1065))+'}\n'+grab(fused,(1104,1111)) +getfn(diag,'gd_fits')+getfn(diag,'gd_transition')+getfn(diag,'gd_native')+'#[target_feature(enable="avx2")]\n'+getfn(diag,'update')+r'''
pub fn check(){
let mut checks=0;
for word in 2..=7 {
 for window in [word+1,16,24,40,64,255,65536,1000000]{
  let end=(1<<30)-2*window-101;
  assert!(gd_fits(end,100,word,window));assert!(!gd_fits(end+1,100,word,window));
  for offset in [window,end]{
   for s in 0..100 {
    let h=s+offset;
    for flag in 0..2 {
     for shift in [0,5] {
      let mut a=[DiagStruct::default();8];
      let last=[-window,0,h+1,h,h-1,h-word+1,h-word,h-word-1,h-window+1,h-window,h-window-1,h+window,1<<29];
      for i in 0..8 {a[i].set_last_hit(last[i+shift]);a[i].set_flag((i as u32+flag)%2);}
      let mut b=a; let mut c=a;
      for e in &mut c {if e.flag()==1 {e.set_last_hit(e.last_hit()-window);}}
      let mut expected=0u32;
      for i in 0..8 {
       let native=gd_native(a[i].raw_bits(),h,word,window);
       let pass=x_test_hit(&mut a[i],s,offset,window,word).is_some();
       assert_eq!(native,(a[i].raw_bits(),pass));
       if pass {expected|=1<<i;}
      }
      let test=XDiagTest{diag_offset:offset,window,word_size:word,prefetch:0};
      let coords=[0,1,2,3,4,5,6,7];
      // SAFETY: AVX2 checked in main and all 8 positions are distinct indices of the fixed array.
      let mb=unsafe{update::<6>(coords,s,&mut XDiagTable::new(&mut b,7),test)};
      let mc=unsafe{update::<4>(coords,s,&mut XDiagTable::new(&mut c,7),test)};
      for e in &mut c {if e.flag()==1 {e.set_last_hit(e.last_hit()+window);}}
      assert_eq!((mb,b),(expected,a));assert_eq!((mc,c),(expected,a));
      checks+=8;
     }
    }
   }
  }
 }
}
println!("D/G: {} lane transitions, each gd_native and AVX2 M4/M6 vs dev x_test_hit (candidate flags and updated state), zero mismatches",checks);
}
}
mod words {
use std::sync::{Arc,Mutex,PoisonError,atomic::{AtomicU64,Ordering}};
const BLASTAA_SIZE:usize=28;
''' + both(comp,(33,33),(141,146),(738,776))+getfn(base/comp,'compute_compressed_index(')+both(direct,(1020,1034),(1115,1314),(1323,1324),(1399,1450))+'impl XWords<\'_>{\n'+''.join(getfn(base/direct,n) for n in ['length_of<','for_each_word<','neighbors<','neighbors_paired<'])+'}\n'+getfn(trial/'algorithm/tblastx/lookup/x_clut_block.rs','x_five(')+r'''
impl XSink for Vec<u32> {fn one(&mut self,idx:u32){self.push(idx);}}
pub fn check(){
 let mut tests=0;let mut outputs=0;
 for tied in [true,false]{
  let matrix:CompressedScoreMatrix=std::array::from_fn(|i|std::array::from_fn(|k| 400-((i*7+3*k+2)%16) as i32*83));
  let mut matrix=matrix;
  if tied {for (i,row) in matrix.iter_mut().enumerate(){row[(i+1)%15]=460;row[(i+4)%15]=460;}}
  let info=CompressedNeighborInfo::new(&matrix,15);
  let pairs=Arc::new(XPairTable{alphabet:15,matrix_sorted:info.matrix_sorted,matrix_sorted_char:info.matrix_sorted_char,rows:(0..28*28).map(|_|std::sync::OnceLock::new()).collect()});
  let ct:[u8;28]=std::array::from_fn(|i|if i==27{255}else{(i%15) as u8});
  let scaled=ct.map(|c|if c==255{-1}else{c as i32*50625});
  for n in 0..96 {
   let word:[u8;5]=std::array::from_fn(|j|((n*(j*2+1)+j*j)%28) as u8);
   let high=word.iter().map(|&x|info.row_max[x as usize]).sum::<i32>();
   let d=word[3] as usize;let e=word[4] as usize;
   let second=high-(info.matrix_sorted[d][0]-info.matrix_sorted[d][1]).min(info.matrix_sorted[e][0]-info.matrix_sorted[e][1]);
   for threshold in [0,high+1,high,high-1,second,second+1,high-170,high-300,i32::MAX] {
    let words=XWords{word_length:5,alphabet:15,threshold,compress_table:&ct,scaled_compress_table:&scaled,matrix:&matrix,info:&info,power:[1,15,225,3375,50625,0,0,0],last:[[0;28];28],below_last:[[0;28];28],pairs:Some(pairs.clone())};
    let mut a=vec![];words.for_each_word(&word,&mut a);
    assert!(a.iter().all(|&v|v<759375));outputs+=a.len();
    for single in [true,false] {
     let mut b=vec![];x_five(&words,&pairs,&word,&mut b,single);assert_eq!(a,b);tests+=1;
    }
   }
  }
 }
 println!("F: {} ordered-list comparisons (two synthetic matrices, ties, invalid code, threshold boundaries), {} base cells, zero mismatches",tests,outputs);
}
}
fn main(){
 let (avx,fma)=(is_x86_feature_detected!("avx2"), is_x86_feature_detected!("fma"));
 println!("x86_64 AVX2={} FMA={}",avx,fma);assert!(avx&&fma);
 check_log(); diagonal::check(); words::check();
}
'''
with tempfile.TemporaryDirectory() as t:
    d=Path(t)
    for name,p in [('base',base),('trial',trial)]:
        (d/name).mkdir()
        for item in ['glibc_fma_libm.rs','glibc_fma_libm']:(d/name/item).symlink_to((p/'utils'/item).resolve())
        (d/name/'x_logclone.rs').write_text((p/'utils/x_logclone.rs').read_text().replace('use crate::utils::','use super::'))
    (d/'review.rs').write_text(rs)
    subprocess.run(['rustc','-V'],check=True)
    subprocess.run(['rustc','--edition=2021','-Copt-level=2','-Ccodegen-units=1','-Coverflow-checks=yes','review.rs','-o','review'],cwd=t,check=True)
    subprocess.run(['./review'],cwd=t,env=dict(os.environ,LOSAT_X_K26LOG='1',LOSAT_TIMING='1'),check=True)

- ci: V-ABI turns off V8's collection of compiled WebAssembly code, which in Node 24 can end the process
  ("Check failed: jit_page_->allocations_.erase(addr) == 1", [nodejs/node 66366](https://github.com/nodejs/node/issues/66366)):
  two runs of the job had failed that way, and one with a like message. LOSAT itself does not change.

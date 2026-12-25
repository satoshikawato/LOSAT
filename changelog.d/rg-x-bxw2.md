- `losat blastx` with `-word_size` 5, 6 or 7 (also `-task blastx-fast`) builds its lookup table with
  fewer instructions (as before for a batch of queries of more than 65,536 translated letters); the
  reports do not change. In two searches where that build is most of the work (`-word_size 6` with
  `-threshold` 22.56 and 21.78, one thread), the run takes 3.1 % and 1.8 % less time on x86-64
  Linux, and 0.4 % and 1.6 % less in WebAssembly under Node.js.

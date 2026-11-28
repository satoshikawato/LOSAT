- BLASTX: faster multi-batch searches with composition-based statistics and lower peak memory across
  concurrent query batches; later query batches no longer wait for earlier batches' composition-based
  redo to drain, and redo scratch buffers are reused across batches. Output bytes are unchanged. On
  the workstation (node 1, paired per-round medians across 3-arm interleaved runs against `dev`):
  200 queries against 40 proteins (`-use_sw_tback`, batch size 40,000, 6 rounds) ran at -1.5% / -3.2%
  / -4.0% wall time (`x0.985` / `x0.968` / `x0.960`) and -2.2% / -3.6% / -7.4% peak memory (VmHWM
  `x0.978` / `x0.964` / `x0.926`) at 4 / 8 / 16 threads, and with the default batch size at 16 threads
  (16 rounds) at -1.5% wall time (`x0.985`) and -6.9% peak memory (`x0.931`, -5.1 MB). Cases that were
  not faster in wall time: 800 fly cDNAs against 6,600 yeast proteins at 16 threads (16 rounds; +0.3%
  wall time / +10 ms, -12.6% peak memory / -7.5 MB), EDL933 against AMRProt at 16 threads (16 rounds;
  0.0% wall time, -0.1% peak memory), 6 pieces of 60 kb against 595 proteins (`-max_target_seqs 5`) at
  16 threads (6 rounds; 0.0% wall time, -9.7% peak memory / -4.5 MB), and a single-batch 9 kb search
  against 595 proteins (`-use_sw_tback -max_target_seqs 3`) at 4 threads (36 rounds; +0.1% paired /
  -0.3% overall median wall time, +1.7% VmHWM / +0.41 MB).

- BLASTX: faster multi-batch searches with composition-based statistics and lower peak memory across
  concurrent query batches; later query batches no longer wait for earlier batches' composition-based
  redo to drain, and per-thread redo scratch buffers are pinned and reused across batches. Output
  bytes are unchanged. On the workstation (node 1, paired per-round medians across 3-arm interleaved
  runs against `dev`): 200 queries against 40 proteins (`-use_sw_tback`, batch size 40,000, 6 rounds)
  ran at -1.9% / -4.1% / -4.0% wall time (`x0.981` / `x0.959` / `x0.960`) and -3.1% / -5.0% / -5.6%
  peak memory (`x0.969` / `x0.950` / `x0.944`, -1.2 / -2.8 / -3.3 MiB) at 4 / 8 / 16 threads, and
  with the default batch size at 16 threads (16 rounds) at -0.9% wall time (`x0.991`) and -8.1% peak
  memory (`x0.919`, -6.9 MiB). Cases that were not faster in wall time: 800 fly cDNAs against 6,600
  yeast proteins at 16 threads (16 rounds; +0.3% wall time / +10 ms from code-layout alignment shift
  on untouched scan loops while redo loop dropped 5.01 to 3.88 s, -10.6% peak memory / -6.6 MiB),
  EDL933 against AMRProt at 16 threads (16 rounds; +0.3% wall time / +30 ms from the same untouched
  scan-loop alignment shift with -0.03% instructions, +0.2% peak memory inside null +0.3%), 6 pieces
  of 60 kb against 595 proteins (`-max_target_seqs 5`) at 16 threads (6 rounds; 0.14 s wall time
  matching null, -8.6% peak memory / -3.9 MiB), and a single-batch 9 kb search against 595 proteins
  (`-use_sw_tback -max_target_seqs 3`) at 4 threads (36 rounds; +0.6% paired wall time inside bimodal
  null +1.9%, -0.2% peak memory / -0.08 MiB).

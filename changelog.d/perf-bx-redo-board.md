- BLASTX: active composition-redo flows (`LOSAT_X_BXREDOFLOW`, on by default) now share pool threads
  through a run-scoped board (`XRedoBoard`) instead of spawning monolithic per-batch helper tasks,
  balancing unclaimed matches across active batches, yielding the pool to newly spawned query batches,
  allowing a waiting batch owner to help another active batch, and building per-thread redo states
  lazily on first use. Output bytes are unchanged. On the workstation (node 1, 8 rounds): 200 queries
  against 40 proteins (`-use_sw_tback`, batch size 40,000) ran at x0.980 / x0.963 / x0.944 wall time at
  4 / 8 / 16 threads (max RSS x0.973 at 4 threads), default batch size at 16 threads x0.979 wall time,
  and 800 fly cDNAs against 6,600 yeast proteins at 16 threads x0.897 max RSS (-6.4 MB).

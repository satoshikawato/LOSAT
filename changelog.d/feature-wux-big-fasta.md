- Web: a large FASTA input is read in less time and memory, and its card shows how much of it has been
  read (`Reading the records… 46%`, up to `99%` until the records are on the page). Before, a large
  input such as NCBI's `pdbaa` (100.9 MB, 156,894 records, BLASTX Subject) showed the same words for
  the whole read and looked stuck. Against `dev` (`90bc3762c4`), `pdbaa` reaches the record count in
  4.0 s instead of 17.4–17.5 s (4.3x faster), `Accepted` in 10.6 s instead of 32.3–32.6 s (3.1x faster),
  and peaks at 1,254–1,261 MiB instead of 1,790–1,825 MiB (30% lower) in Windows 11 Chrome 158; on
  x86_64 Linux (4 pinned CPUs, 3 runs each, medians), it reaches the record count 1.75x faster in
  Chromium (7.0 s to 4.0 s), 2.20x faster in Firefox (11.4 s to 5.2 s) and 2.61x faster in WebKit
  (10.9 s to 4.2 s), reaches `Accepted` 1.43x–1.88x faster, and lowers peak browser RSS by 24%–28%.

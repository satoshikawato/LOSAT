- LOSAT Web: reading an input takes less memory. The search engine now reads the text from the page as it needs it, instead of
  holding a copy of it beside its records: checking a subject of 2.1 GB of long sequences takes 2.0 GiB of the engine's memory
  (before: 4.0 GiB) and its BLASTN search 2.5 GiB (before: 4.0 GiB), checking 1.9 million short reads (300 MB) 0.7 GiB (before:
  1.0 GiB). The check of the 2.1 GB subject is also faster: 15 s in Chromium (before: 20 s), 13 s in WebKit (18 s) and 16 s in
  Firefox (25 s). An input with many short records left out, one after another, is checked and searched far sooner: with every other one
  of 100,000 records of a 40 MB file left out, the check takes 1 s (before: 15 s).
- LOSAT Web: the rest of the page goes on answering while a large file is checked: a short query typed meanwhile is checked at
  once (before: it could wait 15 s beside a file of 2.1 GB), and removing the file ends its check.
- LOSAT Web: the BLAST archive (`-outfmt 11`) now shows the whole defline of a FASTA record whose line NCBI's reader joins with
  the next one after a tab or another control character (files that mix CR and LF line ends).
- LOSAT Web: Run LOSAT no longer fails with "is still being read" when an Example comes into the form at the moment at which the
  search is about to take its inputs.
- LOSAT Web: a search whose engine loader gets no answer from the site fails after 30 seconds with its reason, instead of waiting
  without end.
- The npm package `losat`: the engine asks its host for the bytes of an input (`losat_host.input_read`; ABI version 24,
  `docs/web/abi_v2.md`), which the package's `BlobSource` reads from Blobs; `InputSource` takes the place of `InputPieces`. New:
  `WorkerInputChecker`, which checks inputs in workers of their own.

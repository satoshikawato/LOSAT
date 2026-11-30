- `losat rpsbproc` holds a long string of its input once, so an input with one title or sequence of many MiB needs far
  less memory, and it reads a BlastOutput XML input with fewer instructions. The query's title and residues move out
  of the archive's Bioseq instead of being copied, and the stream of an XML input no longer keeps the character data
  it has read. The XML reader takes the text that needs no conversion, and the text of a CDATA section, in runs
  instead of one byte at a time, and the characters that it converts (entities, Latin-1 or cp1252 bytes) are no longer
  an allocation each. Outputs do not change. On an archive whose query title is one line of 64 MiB, max RSS falls from
  199 MiB to 136 MiB (NCBI rpsbproc 0.5.1: 161 MiB); the same holds for a title taken from the query's protein
  feature, and a sequence of 64 Mi residues falls from 135 MiB to 71 MiB. On an XML input whose `Iteration_query-def`
  is 64 MiB, max RSS falls from 199 MiB to 135 MiB (NCBI: 160 MiB) and the run takes 0.12 s instead of 0.71 s. An XML
  input of many medium titles or many hits takes 47 to 77 % less time with a max RSS at most 1.4 % higher than before:
  300 titles of 20,000 bytes 14,106 -> 14,114 KiB (69 % less time), of 50,000 bytes 22,906 -> 22,918 KiB (76 % less
  time), 20,000 hits 13,772 -> 13,964 KiB (47 % less time). With an `Iteration_query-def` of 2 MiB, the run takes 0.03
  to 0.24 of the instructions for text in runs (letters, tabs, UTF-8, line ends between them), 0.18 to 0.75 for CDATA
  sections (one long section, sections holding `]`, or many small ones), and 0.55 to 0.89 for text of entities,
  Latin-1 or cp1252 bytes, line ends or NULs. An XML input of ordinary size runs 4 % fewer instructions (13 % with a
  title of 4,000 bytes of UTF-8), one of 5,000 hits or 5,000 queries whose strings are empty 0.1 to 0.3 % fewer, and
  one of 20,000 hits half the instructions. Archive inputs of ordinary size run the same instructions as before
  (within 0.05 %), and an archive of 5,000 queries of one residue 4 % fewer (7 % with a title each).

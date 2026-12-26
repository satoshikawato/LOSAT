- `blastn -db` keeps less memory on databases with long sequences (chromosomes, genome assemblies), for example
  `-task dc-megablast` with cDNAs against a genome: when the alignments of a sequence run past the regions first decoded
  around its hits, LOSAT now decodes the wider regions they can reach instead of the whole sequence.
  A sequence is still decoded whole where a hit extends over identical letters past those regions. Results are unchanged,
  except that such an extension no longer stops early on a database of mostly short sequences, and that with several
  queries hitting one long sequence it stops where it does in NCBI BLAST+.

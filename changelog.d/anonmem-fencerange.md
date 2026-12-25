- `blastn -db` keeps less memory on databases with long sequences (chromosomes, genome assemblies), for example
  `-task dc-megablast` with cDNAs against a genome: when the alignments of a sequence run past the regions first decoded
  around its hits, LOSAT now decodes the wider regions they can reach instead of the whole sequence. Results are unchanged.

- TBLASTN translates a database or `-subject` sequence of 786 kb to 3.1 Mb (many bacterial genomes and long contigs)
  part by part where it is searched, as it already did for longer ones, instead of holding its six reading frames
  whole. Searches of one to three batches of queries use less memory, most with several threads; a `-db` search of
  few queries is also faster. Searches with `-db_soft_mask` or `-db_hard_mask`, `-subject` sequences with lower-case
  letters under `-lcase_masking`, and `-subject` with `-outfmt 11` are as before. Reports do not change ([diagnostics](docs/agents/diagnostics.md)).

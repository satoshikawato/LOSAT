- TBLASTN translates a database or `-subject` sequence of 786 kb to 3.1 Mb (most bacterial genomes and many contigs)
  part by part where it is searched, as it already did for longer ones, instead of holding its six reading frames
  whole. Searches of one to three batches of queries use less memory, most with several threads, and run faster
  with few queries. Reports do not change ([diagnostics](docs/agents/diagnostics.md)).

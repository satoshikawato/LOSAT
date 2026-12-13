- `losat blast_formatter` now writes NCBI BLAST+ 2.17.0's bytes for archives whose alignments
  name a query by an id that several queries of the archive hold, in every output format: the query
  is the one NCBI finds, the first that holds the id itself, else the one NCBI matches the id to (a
  local or general tag's number and its string, a patent's number and application number, and an
  accession with a name or without are told apart as NCBI does). Before, the pairwise,
  query-anchored and SAM formats refused such archives and the XML and JSON formats could show
  another query's hits. Query-anchored reports (`-outfmt 1` to `4`) of an alignment whose query is
  of the other molecule than its subjects are written as NCBI writes them where NCBI finishes them,
  and refused by name where NCBI crashes, stops with an error or does not end. The XML and JSON
  formats (`5`, `13` to `16`) refuse by name a query Bioseq whose best Seq-id is no query's first
  Seq-id, where NCBI crashes, stops with an error or writes an error and leaves that result out.

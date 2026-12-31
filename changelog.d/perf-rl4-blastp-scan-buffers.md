- BLASTP and the first round of PSI-BLAST: a search whose only query is very long takes less memory. LOSAT searches such
  a query in parts, as NCBI BLAST+ does, but first went through the database once with two copies of the whole query and,
  for each thread, a table as long as the query. That pass now holds none of them. Results do not change.

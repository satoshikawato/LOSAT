- BLASTP and the first round of PSI-BLAST: a search with one very long query takes less memory. LOSAT searches such a
  query in parts, as NCBI BLAST+ does, but kept two copies of the whole query to the end and first went through the
  database once with a table as long as the query for each thread. Both are gone. Results do not change.

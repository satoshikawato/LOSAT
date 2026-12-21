- `blastn`: `-window_masker_taxid` together with `-taxids`, `-taxidlist`, `-negative_taxids` or
  `-negative_taxidlist` now stops with NCBI BLAST+'s error `Command line argument error: Argument
  "no_taxid_expansion". The value is excluded by other arguments.` and exit status 1, as NCBI BLAST+
  2.17.0 always does. Before, LOSAT ran the search.

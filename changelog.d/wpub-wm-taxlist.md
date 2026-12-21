- `blastn`: `-window_masker_taxid` together with `-taxids`, `-taxidlist`, `-negative_taxids` or
  `-negative_taxidlist` now stops with NCBI BLAST+'s error `Command line argument error: Argument
  "no_taxid_expansion". The value is excluded by other arguments.` and exit status 1, as NCBI BLAST+
  2.17.0 does. Before, LOSAT ran the search. To use both, name the counts file with
  `-window_masker_db`. LOSAT Web says so in the search form before the run and offers the Counts file.

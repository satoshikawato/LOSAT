- Web engine ABI v1 (`losat_web_run_pair`): TBLASTX with a genetic code that does not exist (`-query_gencode 99`,
  `-db_gencode 99`) gives an error message. It stopped the engine, so that the page had to load it again.

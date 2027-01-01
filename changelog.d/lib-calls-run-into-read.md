- Python (`pylosat`): `run_into` takes the time of `run_to_file` also with large inputs: it reads them
  on the caller's thread, no longer on the search's. A search of 350 MB of subject sequences that
  took 1.37 s takes 1.25 s. An input that cannot be read raises its error before the output is
  flushed.

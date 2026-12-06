- `losat rpsbproc` now matches NCBI `rpsbproc 0.5.1` (exit status 3 with an invalid choice selection error) when a local-id query's defline `User-object` has a `DefLine` field whose `User-field.data` is not a string, instead of refusing with exit status 1.
- `losat rpsbproc` now gives NCBI `rpsbproc 0.5.1`'s output for a query whose residues are NCBIstdaa or NCBI8aa codes
  from 28, instead of refusing it with exit status 1.

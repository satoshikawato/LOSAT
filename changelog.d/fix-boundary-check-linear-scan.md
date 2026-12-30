- `LOSAT/tests/check_pure_rust_runtime_boundary.py` takes about a tenth of the CPU time (240 s to 20 s for the 1,544 source
  files): it no longer copies the rest of the file for every character it reads. Its output is unchanged.

- ci: the checks that compare LOSAT's output with NCBI's frozen bytes spend less time in Python. The mapping of
  NCBI's words to LOSAT's (`LOSAT/tests/losat_wording.py`) tries its rules only where one can apply, about 30
  times as fast with the same bytes, and V-ABI reads its thousands of frozen hashes in a few Python processes
  instead of one each. Every comparison stays; LOSAT itself does not change.

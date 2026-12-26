- rpsblast, rpstblastn and deltablast's domain search need less memory with composition-based
  statistics: each search thread reads a profile's frequency ratios from the bytes of the `.freq`
  file when it needs them, rather than keeping a second copy of them twice that size. The reports
  do not change.

- LOSAT Web: the Dot Plot is drawn where it was while the views above it change (a subject chosen in the
  plot brings its heading and alignment, an HSP chosen with n or p is read, a Range above it is read). In
  WebKit, each change left the plot a fraction of a pixel lower, and the fractions added up (1.25 px after
  two changes); WebKit and Firefox could draw it a pixel lower after one change, and Chromium too where a
  fraction took it past the middle of a pixel. The Range being read in the Alignments and a pressed tab
  also stay on their pixel row. At a display scale of 200 %, WebKit can leave the Range and the tab half a
  pixel off, and Firefox the plot as well, and that half pixel no longer adds up from one change to the next.

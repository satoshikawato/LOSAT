- LOSAT Web: the Dot Plot is drawn where it was while the views above it change (a subject chosen in the
  plot brings its heading and alignment, an HSP chosen with n or p is read, a Range above it is read), and
  so is the Range being read in the Alignments. In WebKit, each change left the plot a fraction of a pixel
  lower, and the fractions added up (1.25 px after two changes); WebKit and Firefox could draw it a pixel
  lower after one change, and Chromium too where a fraction took it past the middle of a pixel.

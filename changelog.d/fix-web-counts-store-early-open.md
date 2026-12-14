- LOSAT Web: after a page load, the line under a typed taxonomy ID says "Looking for saved counts…"
  until this browser's storage has answered for that ID, and offers Download only then; before, it
  read "Downloads wmasker.obinary for 562 from ftp.ncbi.nlm.nih.gov" with Download at once, so a
  saved copy looked missing for as long as the storage took to open (in Firefox on a busy computer,
  up to 18 s). An ID with nothing saved is answered without waiting for the storage's own check.
  Each Example set's line likewise says "Looking for a saved copy…" until this browser's storage has
  looked the set up, also when nothing is saved; a saved set read "Downloads 8.0 MB from
  ftp.ncbi.nlm.nih.gov" without Delete meanwhile.
  Pressing Download, or an Example set, with nothing saved likewise says "Looking for saved counts…"
  (or "Looking for a saved copy…") while the storage is checked again; before, it said "Opening the
  saved counts…" (or "Opening the saved copy…"), which is now said only of a copy that is there.
  While Delete removes a saved copy, its line says "Deleting the saved counts…" (or "Deleting the
  saved copy…") and offers neither Continue, Save nor Delete, and the set's button cannot be
  pressed; before, it went on offering them, and pressing Continue (or the set) meanwhile said
  "Opening the saved counts…" (or "Opening the saved copy…") of the copy being removed.

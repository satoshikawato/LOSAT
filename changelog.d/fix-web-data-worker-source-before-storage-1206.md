- Web: a pasted or opened input is read at once, also while the browser is still opening the storage where the tab
  keeps its results. Before, its reading waited for that storage: about 0.2 s as a rule, but 3-21 s in Firefox on a
  busy disk, with the input on "Reading the records…" meanwhile. The form's describe and the command check, and the
  inflation of a downloaded Example set, no longer wait for it either. Runs, the saved Example sets and counts, and the
  note on where results are kept still wait for the storage, as before; a run started before it has opened waits in
  "Preparing" until it has.
- Web: a finished search, a tool run (makeblastdb, WindowMasker, masking, format) and an inflated session file no longer
  wait for the disk to confirm that their temporary results are written. On a busy disk a search stayed on
  "finalizing" for 5 s and more (each of its outputs, five or six, waited for the disk); now it completes at once. The
  results last as long as the tab, as before. One rare case changes: a write error that the system reports only when it
  writes to the disk later is no longer reported as a failed search.

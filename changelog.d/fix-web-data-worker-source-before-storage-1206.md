- Web: a pasted or opened input is read at once, also while the browser is still opening the storage where the tab
  keeps its results. Before, its reading waited for that storage: about 0.2 s as a rule, but 3-21 s in Firefox on a
  busy disk, with the input on "Reading the records…" meanwhile. Runs, the saved Example sets and counts, and the note
  on where results are kept still wait for the storage, as before.
- Web: a finished search no longer waits for the disk to confirm that its temporary results are written. On a busy
  disk it stayed on "finalizing" for 5 s and more (each of its five outputs waited for the disk); now it completes at
  once. The results last as long as the tab, as before.

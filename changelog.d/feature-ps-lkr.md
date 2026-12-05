- `psiblast` and `deltablast` with several rounds: each round's PSSM word table is built straight into its final cells
  (only a cell of more than three hits keeps a list of its own while the table is built), without the list of hits per
  word that the build made before (0.68 MB of list headers for words of three letters, and a list for each word with a
  hit), and each later round builds its table in the memory of the round before. A run's peak memory no longer moves
  between otherwise identical runs with where earlier small blocks happened to lie. `tblastn -in_pssm` and one-round PSSM
  searches build their table the same way. Reports do not change.

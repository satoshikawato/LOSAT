- blastn / blastp / blastx `-db_soft_mask` and `-db_hard_mask`: reduced masked-report cost on
  40 cDNA queries against 4,000 DUST-masked cDNAs (`-0.150%` instructions, `-0.362%` cycles,
  `-0.108%` wall, `-0.043%` anon peak), BLASTP `-db_soft_mask` (`-0.085%` cycles, `-0.056%` wall,
  `-0.154%` anon peak), and BLASTX `-db_soft_mask` (`-0.152%` cycles, `-0.098%` wall, `-0.093%`
  anon peak) by streaming subject masks directly into `MaskSeek` through a single
  `subject_mask_ranges` iterator, sizing `ordered_key` through a single `OrderedKeySink` writer
  computed once per rank when the first Seq-id equals the Seq-align id, and using `FxHashMap`
  with an all-own early return in `DbRowMasks::new`; added 31 frozen NCBI BLAST+ 2.17.0
  regression fixture rows (`db.kb12e.*`).

- blastn / blastp / blastx `-db_soft_mask` and `-db_hard_mask`: reduced masked-report cost by
  `-0.146%` Callgrind Ir (`-290,931` Ir; `-0.149%` instructions, `-0.263%` cycles, `-0.156%` wall,
  `-397` heap allocations, identical peak heap) on 40 cDNA queries against 4,000 DUST-masked cDNAs
  and `-0.230%` cycles / `-0.389%` wall (`-168` heap allocations) on BLASTP `-db_soft_mask` by
  streaming subject masks directly into `MaskSeek` through a single `subject_mask_ranges` iterator,
  computing one exact-capacity `ordered_key` per rank when the first Seq-id equals the Seq-align
  id, and using `FxHashMap` with an all-own early return in `DbRowMasks::new`; added 31 frozen NCBI
  BLAST+ 2.17.0 regression fixture rows (`db.kb12e.*`).

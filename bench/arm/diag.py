"""diag.py W OUT PART ROUNDS BASE SCALAR NEON: D2-PR6 on aarch64, one core: #2601, the cells with lane by lane masks, with NEON."""
import sys
from pathlib import Path
import bench
W7 = "blastn -task blastn -word_size 7 -xdrop_gap_final 150 -dust no -evalue 1e-15 -max_target_seqs 1 -outfmt 6 -db EDL933 -query "
bench.GROUPS.update({
    "w7": {"w7_50k": W7 + "bx50k.fna", "w7_10k": W7 + "bx10k.fna"},
    "gen": {"dc": bench.MB.format(t="dc-megablast"), "blastn_fly": "blastn -task blastn -query bx10k.fna -db fly -outfmt 6",
            "mega": bench.MB.format(t="megablast")},
    "blastn": {"blastn": bench.MB.format(t="blastn")}})
a = sys.argv[1:]
bench.ab(Path(a[0]).resolve(), Path(a[1]).resolve(), a[2], int(a[3]), [Path(x).resolve() for x in a[4:]])

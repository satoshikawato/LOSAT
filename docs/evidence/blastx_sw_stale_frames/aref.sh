#!/bin/bash
# RL4 s79 C4 probe 2d: case (a) reference without the failed match before: qok1 + 11 no-hit queries vs subj4.faa
set -u
D=$1; N=$2; L=$3; cd "$D"
awk '/^>/{n++} n==1' qok1_w12.fna > aref_w12.fna
for i in 01 02 03 04 05 06 07 08 09 10 11; do awk -v h=">nohit$i CCCCGGGGAACC repeated" '/^>/{n++; if(n==3) print h; next} n==3' qok1_w12.fna >> aref_w12.fna; done
grep -c ">" aref_w12.fna
A=(-subject "$D/subj4.faa" -query "$D/aref_w12.fna" -searchsp 1000 -evalue 1e4 -sum_stats false -use_sw_tback -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe" -num_threads 1)
for t in n1 n2; do env -i PATH=/usr/bin:/bin HOME=$D TMPDIR=$D LC_ALL=C "$N/blastx" "${A[@]}" > o.$t 2> e.$t; echo "$t rc $? out $(wc -c < o.$t) err $(head -c 100 e.$t)"; done
env -i PATH=/usr/bin:/bin HOME=$D TMPDIR=$D LC_ALL=C "$L" blastx "${A[@]}" > o.l 2> e.l; echo "losat rc $? out $(wc -c < o.l) err $(head -c 100 e.l)"

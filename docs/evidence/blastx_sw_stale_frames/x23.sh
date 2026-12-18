#!/bin/bash
# RL4 s79 C4 side check: qok1_rc/sok1 alone crashes NCBI (exception 23's read past the 1-query heap array);
# NCBI on qok1_rc + 11 no-hit queries (padded) vs LOSAT on qok1_rc alone and padded
set -u
D=$1; N=$2; L=$3; cd "$D"
cp _one_qok1_rc.fa x23_w12.fna
for i in 01 02 03 04 05 06 07 08 09 10 11; do awk -v h=">nohit$i CCCCGGGGAACC repeated" '/^>/{n++; if(n==3) print h; next} n==3' qok1_w12.fna >> x23_w12.fna; done
grep -c ">" x23_w12.fna
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe"
for q in x23_w12.fna _one_qok1_rc.fa; do
 A=(-subject "$D/_one_sok1.fa" -query "$D/$q" -searchsp 1000 -evalue 1e4 -sum_stats false -use_sw_tback -outfmt "$F" -num_threads 1)
 for t in n1 n2; do env -i PATH=/usr/bin:/bin HOME=$D TMPDIR=$D LC_ALL=C "$N/blastx" "${A[@]}" > o.$t 2> e.$t; echo "$q $t rc $? out $(wc -c < o.$t) $(head -c 200 o.$t | tr '\n\t' '| ') err $(head -c 80 e.$t)"; done
 env -i PATH=/usr/bin:/bin HOME=$D TMPDIR=$D LC_ALL=C "$L" blastx "${A[@]}" > o.l 2> e.l; echo "$q losat rc $? out $(wc -c < o.l) $(head -c 200 o.l | tr '\n\t' '| ') err $(head -c 80 e.l)"
done

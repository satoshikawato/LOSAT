#!/bin/bash
# Review 1 of PR #2104 (2026-12-18): case (b) of docs/evidence/blastx_sw_stale_frames with a third subject
# `stks` (tks_W's own protein), so the failed match's query tks_W has another hit.
# Run from this dir; needs prc_w12.fna and prc_ref_w12.fna from docs/evidence/blastx_sw_stale_frames/.
# NCBI: official NCBI BLAST+ 2.17.0 release binary (/home/kawato/tools/ncbi-blast-oracle); LOSAT:
# release binary built 2026-12-08 09:19 JST on feature/rg-ff3-6i (head then dedbb90028).
set -u
N=/home/kawato/tools/ncbi-blast-oracle/ncbi-blast-2.17.0+/bin; L=${LOSAT:-/home/kawato/losat-work/.worktrees/rg-ff3-6i1/LOSAT/target/release/losat}
E="env -i PATH=/usr/bin:/bin HOME=$PWD TMPDIR=$PWD LC_ALL=C"
F="6 qseqid sseqid pident length qstart qend sstart send evalue bitscore score qframe"
A=(-subject subj3.faa -searchsp 1000 -evalue 1e4 -sum_stats false -use_sw_tback -outfmt "$F" -num_threads 1)
$E $N/blastx -query prc_w12.fna "${A[@]}" > n.out 2> n.err; echo "ncbi native prc_w12 rc=$? $(wc -c < n.out)"      # 134 (SIGABRT), 0 bytes
$E valgrind -q --log-file=vg3.log $N/blastx -query prc_w12.fna "${A[@]}" > v.out 2> v.err; echo "ncbi valgrind rc=$? $(wc -c < v.out)"  # 0, 164 bytes
$E $N/blastx -query prc_ref_w12.fna "${A[@]}" > r.out 2> r.err; echo "ncbi replaced-query reference rc=$? $(wc -c < r.out)"  # 0, 54 bytes
$E $L blastx -query prc_w12.fna "${A[@]}" > l.out 2> l.err; echo "losat rc=$? $(wc -c < l.out)"                     # 0, 164 bytes = valgrind

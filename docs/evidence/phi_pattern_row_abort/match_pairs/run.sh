#!/bin/bash
# LOSAT only (NCBI's abort is not run: the Owner, 2026-10-10). Subjects whose Seq-id NCBI matches to the query's
# (CSeq_id::Match: an accession without a version matches one with it, a name matches whatever its release, and
# GenBank, EMBL, DDBJ and third-party accessions match across types) under -parse_deflines -phi_pattern.
# Run from LOSAT/ of a checkout: bash ../docs/evidence/phi_pattern_row_abort/match_pairs/run.sh <losat binary> <out dir>
# The letters are qrep.faa's (130 residues, the pattern N-G-L-S-T at 31-35 and 96-100).
set -u; L=$1; O=$2; D=$(dirname "$0"); mkdir -p "$O"; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
"$L" makeblastdb -in "$D/s_ver.faa" -dbtype prot -parse_seqids -out "$T/db_ver" > "$T/mk.log" 2>&1 || { echo "makeblastdb failed"; exit 2; }
"$L" makeblastdb -in "$D/s_unv.faa" -dbtype prot -parse_seqids -out "$T/db_unv" >> "$T/mk.log" 2>&1 || { echo "makeblastdb failed"; exit 2; }
run() { n=$1; shift; prlimit --core=0 --as=8000000000 timeout 300 "$L" psiblast -parse_deflines \
  -phi_pattern tests/fixtures/phi/nglst.pat -num_threads 1 "$@" > "$O/$n.stdout" 2> "$O/$n.stderr"
  echo "$n exit=$?"; }
run unvq_vers_0 -query "$D/q_unv.faa" -subject "$D/s_ver.faa" -outfmt 0
run unvq_vers_1 -query "$D/q_unv.faa" -subject "$D/s_ver.faa" -outfmt 1
run db_unvq_vers_0 -query "$D/q_unv.faa" -db "$T/db_ver" -outfmt 0
run verq_unvs_0 -query "$D/q_ver.faa" -subject "$D/s_unv.faa" -outfmt 0
run db_verq_unvs_0 -query "$D/q_ver.faa" -db "$T/db_unv" -outfmt 0
run sp_tr_0 -query "$D/q_sp.faa" -subject "$D/s_tr.faa" -outfmt 0
run gb_tpg_0 -query "$D/q_gb.faa" -subject "$D/s_tpg.faa" -outfmt 0
run gb_emb_0 -query "$D/q_gb.faa" -subject "$D/s_emb.faa" -outfmt 0

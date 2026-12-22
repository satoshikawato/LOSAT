# d63pv: two PDB records whose Seq-align ids match, apart before a sort (line WQA D63-sh1, DBID pv6)

Rows `db.d63pv.*` (`tests/db_search_manifest/{blastp,blastx,tblastn,blastn,tblastx}.d63pv.tsv`). Each database holds three protein records, in OID order
`pdb|1ABC|` (a blank chain), `gb|JHT00002.1|` and `pdb|1ABC|A`; NCBI's `CPDB_seq_id::Match` takes a blank chain for any
chain, so the first and third records' Seq-align ids match. They are not neighbours in the search's hit list (the gb record
scores between them), so LOSAT does not refuse them (`common::database::refuse_joined_hits`), but `-sorthits 2` and `4`
put them next to each other, and NCBI's description table and alignments join them into one hit.

- `pv6`: the two pdb records have the same letters (DBID's `pdbb/work/p1/pv6.fa`, line DBID, 2026-12-22).
- `pv7`: `pv6` with two letters of `pdb|1ABC|A` changed to the query's (`LWKCLN` -> `LWDCLN`, `RPWMGD` -> `RPQMGD`) and
  six `W` added (length 326), so that each part of the joined hit shows its own record's letters, and the heading the first
  record's length (326). Its best alignment scores higher, so it comes first in the hit list, the gb record still between the
  two pdb records; a change that lowers its score puts it right after `pdb|1ABC|` before the sort, where NCBI joins the two
  and LOSAT refuses them.
- `psort_q.faa`: the query (DBID's `pdbb/work/p1/psort_q.faa`).
- `nv6` (nucleotide) and `nq.fna`: `pv6.fa` and `psort_q.faa` back-translated with one codon per residue, for the rows of
  BLASTX (`nq.fna` against `pv6`), TBLASTN (`psort_q.faa` against `nv6`) and BLASTN (`nq.fna` against `nv6`), whose
  `-sorthits 2` joins the two pdb records as BLASTP's does (`blastx.d63pv.tsv`, `tblastn.d63pv.tsv`, `blastn.d63pv.tsv`).

- `nv8` (nucleotide): `pv7.fa` back-translated as `nv6`, with codon 57 of `gb|JHT00002.1|` (bases 169-171) set to the query's
  (`nq.fna` bases 619-621), for the rows of TBLASTX (`nq.fna` against `nv8`, `tblastx.d63pv.tsv`): JHT's best TBLASTX alignment
  then scores above `pdb|1ABC|`'s, so the unsorted list is `pdb|1ABC|A`, JHT, `pdb|1ABC|` (apart; against `nv6` or a
  back-translated `pv7` the two pdb records are neighbours before the sort, where NCBI joins them and LOSAT refuses them), and
  `-sorthits 2` and `4` put JHT first and the two pdb records next to each other, which NCBI joins.

Made with NCBI BLAST+ 2.17.0: `makeblastdb -in pvN.fa -dbtype prot -parse_seqids -blastdb_version 5 -title pvN -out pvN` (`nv6`, `nv8`: `-dbtype nucl`).

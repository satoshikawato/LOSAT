# d63pv: two PDB records whose Seq-align ids match, apart before a sort (line WQA D63-sh1, DBID pv6)

Rows `db.d63pv.*` (`tests/db_search_manifest/{blastp,blastx,tblastn,blastn,tblastx,psiblast}.d63pv.tsv`). Each database holds three protein records, in OID order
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
  BLASTX (`nq.fna` against `pv6`), TBLASTN (`psort_q.faa` against `nv6`) and BLASTN (`nq.fna` against `nv6`):
  `-sorthits 2` joins the two pdb records in BLASTP only; BLASTX, TBLASTN and BLASTN write them as two hits, each with
  its own record (`blastx.d63pv.tsv`, `tblastn.d63pv.tsv`, `blastn.d63pv.tsv`; `PD-LOSAT-NCBI-DEFECTS #2707`, `#2736` and
  `#2700`).

- `nv8` (nucleotide): `pv7.fa` back-translated as `nv6`, with codon 57 of `gb|JHT00002.1|` (bases 169-171) set to the query's
  (`nq.fna` bases 619-621), for the rows of TBLASTX (`nq.fna` against `nv8`, `tblastx.d63pv.tsv`): JHT's best TBLASTX alignment
  then scores above `pdb|1ABC|`'s, so the unsorted list is `pdb|1ABC|A`, JHT, `pdb|1ABC|` (apart; against `nv6` or a
  back-translated `pv7` the two pdb records are neighbours before the sort, where NCBI joins them and LOSAT refuses them), and
  `-sorthits 2` and `4` put JHT first and the two pdb records next to each other, which NCBI joins.

- `pdb.faa` and `pdb.fna`: the two pdb records of `pv6.fa` and `nv6.fa` alone (`pdb|1ABC|` first), so that they are neighbours
  in a `-subject` set, which NCBI joins into one hit. With `nv6.fa` they are the `-subject` sets of rows of a PSSM query of the
  molecule `other` (the query is `../../fixtures/pssm/d63pv_q_other.asn.gz`): `pdb.fna` of `db.d63pv.tblastn.oth_pdb_s0`,
  `pdb.faa` of `db.d63pv.psiblast.oth_pdb` and `nv6.fa` of `db.d63pv.tblastn.oth_subj_s2`; the rows `db.d63pv.tblastn.oth_s2`
  and `oth_s4` search the database `nv6`. In each, NCBI writes its line in place of each alignment, naming the subject of each
  HSP's own Seq-align.
- `p81` (protein): `pv6.fa` with `pdb|1ABC|`'s title removed (`p81.fa`) and that sequence given the taxid 9606 (`p81.taxmap`), for
  the rows `db.d63pv.blastp.p81*` (`blastp.d63pv.tsv`): with `BLASTDB=tests/blast_formatter/in/6hd_tax81`, whose name for 9606
  NCBI cannot decode, NCBI cannot make that untitled sequence's heading and writes its line in place of each of its alignments;
  after `-sorthits 2` the HSPs of `pdb|1ABC|A` in the joined hit try their own heading, which NCBI makes. Made with
  `makeblastdb -in p81.fa -dbtype prot -parse_seqids -blastdb_version 5 -title p81 -out p81 -taxid_map p81.taxmap`.

Made with NCBI BLAST+ 2.17.0: `makeblastdb -in pvN.fa -dbtype prot -parse_seqids -blastdb_version 5 -title pvN -out pvN` (`nv6`, `nv8`: `-dbtype nucl`).

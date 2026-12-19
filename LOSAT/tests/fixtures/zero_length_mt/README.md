# NCBI's 1-thread output on a database with a sequence of length 0

`<search>.<db>.out` and `.err`: the standard output and standard error of NCBI BLAST+ 2.17.0 (the official Linux x86-64 build),
`-num_threads 1 -outfmt "6 std slen"`, frozen on 2026-11-27 (line RG-D2) from `docs/evidence/zero_length_protein_mt/` (`freeze.sh`):

- Protein (`dba0` = probe `a_0s`: volume `db0` with one sequence of length 0, then volume `dbs` with one sequence):

| File | Search |
|---|---|
| `blastp.dba0.out` | `blastp -query q.fa` |
| `blastp_ug.dba0.out` | `blastp -query q.fa -ungapped -comp_based_stats 0` |
| `blastx.dba0.out` | `blastx -query qn.fa` |
| `blastx_ug.dba0.out` | `blastx -query qn.fa -ungapped -comp_based_stats 0` |
| `psiblast.dba0.out` | `psiblast -query q.fa -num_iterations 2` |

- Nucleotide (`na_0s`: alias of volume `n0` with one sequence of length 0 and volume `ns`; `ns_mid`: single volume of 3 sequences with OID 1 of length 0):

| File | Search |
|---|---|
| `blastn_mega.{na_0s,ns_mid}.out` | `blastn -query qn.fa` |
| `blastn.{na_0s,ns_mid}.out` | `blastn -task blastn -query qn.fa` |
| `tblastn.{na_0s,ns_mid}.out` | `tblastn -query q.fa` |
| `tblastx.{na_0s,ns_mid}.out` | `tblastx -query qn.fa` |

At 2 or more threads NCBI aborts on these databases (PD-LOSAT-NCBI-DEFECTS exception 36, extended to nucleotide databases on 2026-11-28, Q-DBA0-NT=A); the tests `a_protein_of_length_0_keeps_the_one_thread_output_at_any_thread_count` and `a_nucleotide_of_length_0_keeps_the_one_thread_output_at_any_thread_count` in `LOSAT/tests/protein_db_32bit_lengths.rs` check that LOSAT prints these bytes (both streams) at 1, 2 and 4 threads.

#!/usr/bin/env python3
"""Build the databases with parsed Seq-ids of the `db.id.*` rows (line DBID: proteins ID2a, nucleotides ID2b).

NCBI BLAST+ 2.17.0 makeblastdb is the comparison oracle only: it writes the databases from the
records below, and every file it writes is kept (NCBI's formatters find a reported sequence
again through the ISAM or LMDB files, so the frozen NCBI outputs need them; LOSAT reads the
index, sequence and header files and checks that the LMDB file of version 5 exists).

usage: make_ids.py --ncbi-bin DIR [--out LOSAT/tests/db_search/ids]

Records (in this order): `LOSAT/tests/seqid/fasta/prot_ids.fa` (every Seq-id form makeblastdb
writes, Ctrl-A definition lines, GIs, a definition line without a title, `lcl|Subject_` ids),
`prot_extra.fa` (a GI in the second definition line only, 12 titles longer than 60 bytes, an
empty title), `variants.fa` without the records whose Seq-ids another record's lookup would
match (`pdb|1ABC|AA`, `pdb|1ABC|`, `sp|P99999|`, `ref|NP_000002|`: NCBI's formatters could find
the other sequence) and without three records that NCBI's formatters do not find in version 4
(`bbs|`, `gnl|PIG|`, `nat|`; version 5 finds `bbs|` and `nat|`), and `gen.faa` (records whose titles NCBI makes from their Seq-ids: `tpg`
and `tpe` ids with and without titles, `pdb` ids with and without a chain, a patent, RefSeq
NC_/NP_/WP_ accessions without titles, `lcl|Subject_` ids beside other ids). Taxids:
`LOSAT/tests/seqid/fasta/taxmap_prot.txt`.

Outputs: `prot_v4.*` (version 4, every record) and `prot_v5.*` (version 5, without the GI-only
record `gi|1414`, after which NCBI 2.17.0's makeblastdb aborts writing the LMDB file, and without
`lcl|123`, left out while LOSAT refused every local integer id of version 5; NCBI's formatters
find it by its LMDB key unless an earlier sequence holds the key, line DBID N2b).

`refuse_v5.*` (version 5): the records of `refuse.faa` with the taxids of `taxmap_refuse.txt`, each
the subject of its own query `refuse_<case>.faa` (its sequence; `refuse_nf.fna` a back-translation):
`nf` a taxid that the test taxonomy database (`tests/seqdb/taxdb/good`) does not know between two
that it does (NCBI's XML2 and JSON descriptions stop there), `adj` and `tw` titles ending in
`[Homo sapiens]` whose end NCBI rewrites from the taxid (`x_AdjustProteinTitleSuffix`; `adj` with a
definition line without a title, `tw` a `lcl|Subject_` id; LOSAT's refusals until line RG item T5c,
NCBI's rows since), and the refusals of LOSAT: `long` an outfmt 0
description id longer than 65 bytes, `punct` a title that NCBI's `x_CleanAndCompress` reads past
the end of, `disp` a `lcl|777` before `gi|777` (NCBI's formatters find no sequence by the
Seq-align id `gi|777`). The queries hit their own record alone with `-evalue 1e-20` (NCBI's
outfmt 0 of a report that shows `punct` does not end).

Nucleotides (ID2b; every record holds the sequence of `LOSAT/tests/seqid/fasta/nucl_ids.fa`, which the
queries `qnucl.fa` and `qprot.fa` there hit): `nucl_v4.*` and `nucl_v5.*` from `nucl.fna` (the Seq-id forms
of `nucl_ids.fa`, with the GenBank, EMBL and DDBJ accessions each under prefixes of its own partner, so
that NCBI's process-wide Seq-id registry does not print one partner's type for another's (an approved
difference of line DBID, DECISIONS 5 Q2); titles that NCBI makes from the Seq-ids (`tpg` and RefSeq ids
without a title), a GI in the second definition line only, titles longer than 60 bytes, `lcl|Subject_`
beside an accession, a `gnl|ti|` integer tag) with the taxids of `taxmap_nucl.txt`; version 5 without the
GI-only record `gi|1111`. `nrefuse_v5.*` from `nrefuse.fna` (`lcl|777` before `gi|777`: NCBI's formatters
find no sequence by the Seq-align id `gi|777`). `njoined_a.*` and `njoined_b.*` (version 4) from
`njoined_a.fna` and `njoined_b.fna`, read through the alias `njoined.nal`: `gb|AF000040.1|` and
`gb|AF000040|` follow each other in the hits, and NCBI's XML and outfmt 0 take them for one sequence.
`nambig_v4.*` (version 4) from `nambig.fna` (the sequence of the first record of `nucl.fna`, and a copy of it
with runs of N, an R and a Y, so with ambiguity data; `tests/blastn_report_stream.rs` raises its
ambiguity count in a copy, which the traceback of a later batch refuses).

Seq-align ids that NCBI's lookup finds in another record (line DBID N1; the FASTA comes from
`make_found_fasta.py`): `pfound_v5.*` and `pfound_v4.*` from `pfound.faa`, five pairs of unrelated proteins, the
second record of each pair its first's sequence with three substitutions (the query `pfound_q<k>.faa` of pair k
hits both; `pfound_q1.fna` and `pfound_q4.fna` back-translations): `gb|AAA00001.1|` then `gb|AAA00001|` (NCBI
finds the first by `gb|AAA00001|`), `gb|BBB00002.1|` then `emb|BBB00002.1|` (the first by `emb|BBB00002.1|`),
`gb|CCC00003.1|` then `lcl|CCC00003` (no Bioseq by `lcl|CCC00003`), `gb|DDD00004|` then `gb|DDD00004.1|` and
`pdb|2XYZ|` then `pdb|2XYZ|AA` (each finds itself; their Seq-align ids match, so NCBI's XML and outfmt 0 join
them). `pdup_a.*` and `pdup_b.*` (version 5) from `pdup.faa`, the same record `gb|EEE00005.1|` (query
`pdup_q.faa`), read through the alias `pdup_ab.pal`: NCBI finds the first copy by the second's id, which shows the
same; `pdup_c.*` from `pdup_c.faa`, the record with another title, read with `pdup_a` through `pdup_ac.pal`.
`nfound_v5.*` and `nfound_v4.*` from `nfound.fna`: the sequence of `njoined_a.fna` as `gb|AF000050.1|`, then a
copy with three substitutions as `gb|AF000050|`.

Sequences whose only Seq-id is `gnl|BL_ORD_ID|n` (line DBID N2a; the FASTA comes from `make_ord_fasta.py`):
`pord_v5.*` and `pord_v4.*` from `pord.faa`, `pord_x.*` (version 5) from `pord_x.faa`, read after `pord_v5` through
the alias `pord_vx.pal` (which lists `pord_x` first: NCBI orders the volumes of an alias by their base names), and `nord_v5.*` and `nord_v4.*` from `nord.fna`.

Aliases that restrict a database with parsed Seq-ids by `FIRST_OID` and `LAST_OID` (line DBID ordnum):
`pfound_r.pal` (OIDs 1 to 9 of `pfound_v5`), `refuse_r.pal` (OIDs 1 to 5 of `refuse_v5`) and `njoined_r.nal`
(`nfound_v4`, `njoined_a` and `njoined_b`, OIDs 2 and 3 only: the pair of `njoined`), and the list `pfound_nsl.txt`
(AAA00001.1, OID 0 of `pfound_v5`, for `-negative_seqidlist`). The rank of a searched sequence is its OID less the
OIDs left out before it; LOSAT's refusals name the OID.

Seq-align ids that NCBI's formatters look up like any other (line DBID N2b; the FASTA comes from `make_look_fasta.py`):
`plook_v5.*` and `plook_v4.*` from `plook.faa`, `plook_z.*` (version 5) from `plook_z.faa`, read after `plook_v5`
through the alias `plook_vz.pal`, and `nlook_v5.*` and `nlook_v4.*` from `nlook.fna`. A Seq-align id that another
sequence also holds (the same FASTA script): `pshare_v5.*` and `pshare_v4.*` from `pshare.faa`, `pshare_a.*` and
`pshare_b.*` (version 5) from `pshare_a.faa` and `pshare_b.faa`, read through the alias `pshare_ab.pal`, `pshare_c.*`
and `pshare_d.*` (version 5) through `pshare_cd.pal`, and `nshare_v5.*` from `nshare.fna`; the alias `pdup_abc.pal` reads
`pdup_a`, `pdup_b` and `pdup_c`.

Seq-ids that NCBI's scope matches weakly (line DBID N2c; the FASTA comes from `make_weak_fasta.py`): `pweak_v5.*` and
`pweak_v4.*` from `pweak.faa`, `pweak_r_v5.*` and `pweak_r_v4.*` from `pweak_r.faa` (review 1), `nweak_v5.*` and
`nweak_v4.*` from `nweak.fna`. `--weak-only` builds only these, so
that the other databases keep their bytes.

The same record with other taxids (line DBID N1b; `make_found_fasta.py`), all version 5: `pdup_t.*` from `pdup.faa`
with taxid 9606 and `pdup_u.*` without one, read through `pdup_at.pal` (`pdup_a` first: NCBI shows the copy without
a taxid) and `pdup_tu.pal` (`pdup_t` first); `pdup_n.*` and `pdup_o.*` from `pdup.faa`, both with taxid 99990 (the
last entry of `tests/seqdb/taxdb/*`, whose lookup writes the offset error of `offset_last_past_end`), through
`pdup_no.pal`; `pdupe_a.*` and `pdupe_t.*` from `pdupe.faa` (no title) without a taxid and with 9606, through
`pdupe_at.pal`; `ndup_a.*` from `ndup.fna` without a taxid and `ndup_t.*` with taxid 9606, through `ndup_at.nal`.
`--copytaxid-only` builds only these. Line DBID N1b L1 (titles that NCBI can make from the taxids): `ndupe_a.*` and
`ndupe_t.*` from `ndupe.fna` (no title) without a taxid and with 9606, through `ndupe_at.nal`; `nsubj_t.*` from
`nsubj.fna` (lcl|Subject_1, no title) and `nsubjg_t.*` from `nsubjg.fna` (lcl|Subject_3 beside gb|EEN00007.1|) with
9606; `psubj_a.*`, `psubj_t.*` from `psubj.faa` (lcl|Subject_1, no title)
and `psubjb_a.*`, `psubjb_t.*` from `psubjb.faa` (lcl|Subject_2, a title ending in ']'), through `psubj_at.pal` and
`psubjb_at.pal`. `--titlesrc-only` builds only these. Line RG-XT unit U10 (a sequence that only a query after the run's end
reports, which NCBI's reports never show): `ndupg_a.*` and `ndupg_t.*` from `ndupg.fna` (`gi|9006|gb|EEN00096.1|`, no title,
the letters of `bptg/na`'s seq A; a GI, whose lookup does not throw in a list with a database without the accession table)
without a taxid and with 9606, through `ndupg_at.nal`; the query `ndupg_q.faa` is `pdup_q.faa`'s pdq, then `bptg/h2.faa`'s
b3_A. `--titlesrcgi-only` builds only these. Line RG-XT item X7-2h-U12 (the same copies of a protein, rows
`db.runend.bp.src.0` and their twins): `pdupg_a.*` and `pdupg_t.*` from `pdupg.faa` (`gi|9007|gb|EEN00097.1|`, no
title, the letters of `ndupg_q.faa`'s b3_A) without a taxid and with 9606, through `pdupg_at.pal`; `plng_v5.*` from
`plng.faa` and `nlng_v5.*` from `nlng.fna` (one sequence each, the letters of `pdupg.faa` and `ndupg.fna` under a `gnl`
description id longer than 65 bytes, rows `db.runend.*.lng.0`). `--runendgi-only` builds only these. Line DBID H3 (an empty title of a database without parsed
Seq-ids, which NCBI's outfmt 0 makes from the taxid): `nbare_t.*` from `nbare.fna` and `pbare_t.*` from `pbare.faa`
(`>` alone), without -parse_seqids, with taxid 9606. `--emptytitle-only` builds only these. Line DBID tabfields (a
table that reads nothing of the subject prints no id of its title): `ppunct_np.*` (version 4, without -parse_seqids)
from `ppunct.faa`, whose first title `, ,` is punctuation that NCBI's x_CleanAndCompress reads past the end of where
it makes the tabular id. `--tabfields-only` builds only these. Line DBID pfbatch (each batch's prefetch counts its
own Seq-aligns against a positive PRE_FETCH_SEQS_LIMIT): `nordtag_v5.*` from `nordtag.fna`, a sequence whose first id
`gnl|BL_ORD_ID|0` makeblastdb stores with a text tag (NCBI's lookup by that Seq-align id fails, as `pshare`'s) and
another sequence; the queries `nordtag_q.fna` and `nordtag_q.faa` hit one each (`pfb_aba.faa`, `pfb_aab.faa`,
`pfb_aab.fna` and `pfb_s.fna` place it in other batches, see tests/db_search/README.md; `pfb_rc_nambig.fna` and
`pfb_rc_ids_q.fna` are the reverse complements of `nambig.fna` and `ids_q.fna`, for the minus-strand alignments of
`nrefuse_v5`). `--pfbatch-only` builds only these. Line DBID pfwarn (NCBI's prefetch writes `Error pre-fetching
sequence data` where it fails): `ntag_t5.*` from `nordtag.fna`, `nlook_t4.*` (version 4) from `nlook.fna` and
`pshare_t5.*` from `pshare.faa`, every sequence with taxid 99990, whose lookup writes the offset error of
tests/seqdb/taxdb/offset_last_past_end; `pfw_weak_v5.*` from `pfw_weak.faa` (`sp||NAMEY`, `sp|P00042.1|NAMEY`, which
the query `pfw_q6.faa` matches exactly, `gb|FFF00099.1|` and `gnl|BL_ORD_ID|0` with a text tag, whose hit psiblast ranks
last); and `pfw_bad/ntag_t5.*`, a copy of `ntag_t5` whose accession table's leaf page (page 6 of the `.ndb`) has its
flags zeroed, so that the lookup of an accession fails on the file. `--pfwarn-only` builds only these. Line NP
item O4b2-10 (a lookup that throws on its id ends NCBI's prefetch loads in the order of the batch's Seq-id handles):
`ntagx_t5.*` from `nordtagx.fna` (`gnl|BL_ORD_ID|x002`, a packed text tag whose lookup fails, with `gb|FFF00093.1|`,
and `gb|FFF00094.1|`, whose handle comes after it), `ntagc_t5.*` from `nordtagc.fna` (`gb|FFF00010.1|` before
`gnl|BL_ORD_ID|x050`, `gb|FFF00090.1|` after it) with the taxids of `nordtagc.taxid_map` (99990, and 150 for
`gb|FFF00090.1|`: the slot of 99990 in a volume's taxonomy cache), and their protein copies `ptagx_t5.*` from
`pordtagx.faa` and `ptagc_t5.*` from `pordtagc.faa` (`pordtagc.taxid_map`); every other sequence with taxid 99990.
For the loads that a failed lookup leaves to NCBI's data source's cache of 10 (query `pordslot_q.faa`):
`pslot11_t5.*` from `pordslot11.faa` (`gb|FFF00090.1|` taxid 150, the best hit, then `gb|FFF00011.1|` to
`gb|FFF00001.1|` taxid 99990, then the failing `gnl|BL_ORD_ID|x050`, the worst hit), `pslot12_t5.*` and `pslot10_t5.*`
the same with 12 and 10 loads before the failure (`pordslot12.faa`, `pordslot10.faa`), `pslotc_t5.*` the control with
`gb|FFF00050.1|` in place of the failing id (`pordslotc.faa`), and `pslotr_t5.*` and `pslotm_t5.*` (`pordslotr.faa`,
`pordslotm.faa`, the taxids of `pordslot11.taxid_map`) with `gb|FFF00011.1|` and `gb|FFF00001.1|` the best hit, for
the order in which the cache takes them; `ptie_t5.*` and `ptie150_t5.*` from `pordtie.faa` (`gb|FFF00010.1|`,
`gb|FFF00050.1|` of the failing tag's packed number, the failing `gnl|BL_ORD_ID|x050`, `gb|FFF00090.1|` taxid 150),
`gb|FFF00050.1|` with taxid 99990 (`pordtie.taxid_map`) or 150 (`pordtie150.taxid_map`); and the aliases
`pvab_t5.pal` (`pva_t5` from `pordva.faa`: a load before the failing tag and the tag, `pvb_t5` from `pordvb.faa`: a
load after it) and `pvcd_t5.pal` (`pvc_t5`, `pvd_t5` from `pordvc.faa`, `pordvd.faa`: the tag and a load after it, a
load before it), taxid 99990. For the loads of other slots that the cache counts (re-review of item O4b2-10, R2-1):
`pslotmix_t5.*` from `pordslotmix.faa` (as `pslot11_t5`, with `gb|FFF00001.1|` of taxid 9606) and `pslotmix12_t5.*`
from `pordslotmix12.faa` (`gb|FFF00011.1|` of taxid 9606, then `gb|FFF00010.1|` to `gb|FFF00001.1|` of 99990); for a
load of the failure's key after which the cache drops it (R2-2): `pslottie_t5.*` from `pordslottie.faa`
(`gb|FFF00010.1|` to `gb|FFF00001.1|` and `gb|FFF00050.1|` of 99990, the failing `gnl|BL_ORD_ID|x050`); for a scope that
resolves such a load (R2-1): `pslotscope_t5.*` from `pordslotscope.faa` (as `pslotmix_t5`, but `gb|FFF00001.1|` is half
the first query of `pordslotscope_q.faa`, whose only hit it is, so that a batch of that query alone reads it before the
second query's batch); each with the taxids of its `.taxid_map`. `nordtag_rc.fna` is the reverse complement of `nordtag_q.fna` (every BLASTN alignment
on the query's minus strand). `--pfworder-only` builds only these. Line DBID
weakbatch (psiblast's rounds read the sequences before the cut for the next PSSM): `wkb_e3_v5.*` from `wkb_e3.faa`
(`gb|FFF00043.1|`, `gb|ZZZ00001.1|`, then `gb|FFF00043|`, which the lookup finds as the first) and `wkb_p1_v5.*` from
`wkb_p1.faa` (the same with `gb|FFF00043|` a weak hit above -inclusion_ethresh and `gb|WWW00001.1|` before it), for the
query `wkb_qy.faa`. `--weakbatch-only` builds only these. Line DBID pssmrows (psiblast's PSSM rows follow the
Seq-align ids): the databases `psr_*` from the FASTA of the same names (copies of one record, ids that `CSeq_id::Match`
and their controls, for the query `psr_q.faa`) and the aliases `psr_cp.pal`, `psr_cbxp.pal`, `psr_jx.pal`, `psr_cul.pal`,
`psr_cue.pal` and `psr_k.pal`, and the nucleotide database `psr_gimn` from `psr_gimn.fna` (queries `psr_qp.fna`,
`psr_qm.fna`, and `psr_qg.faa`, a part of `gim|456` in frame 3). `--pssmrows-only` builds only these.
Line DBID pssmread (the letters psiblast's PSSM reads by a Seq-align id): `prd_av` (gb|AAA00001| of A, whose lookup
gives gb|AAA00001.1|, an unrelated sequence Y of the same length, first: the PSSM reads Y's letters), `prd_as1` (Y one
letter shorter than A's HSP: NCBI warns and the row is the query's) and its version 4 copy `prd_as1_4`, `prd_ad` (Y as
dbj|AAA00001.1|: read), `prd_ar` (Y as ref|AAA00001.1|, whose ids do not compare equal: the loader keeps none and NCBI
warns), `prd_t2` (A in two HSPs over a short Y: two warnings), from the FASTA of the same names, for the queries
`prd_q.faa`, `prd_q2.faa` (two queries), `prd_q3.faa` (three, the second with an O) and the PSSM query `prd_q.asn.gz`.
Review 1 of that line: `prd_u0y` (Y `gi|777|gb|YYY00001.1|`) and `prd_ua` (`lcl|777` before `gi|777`, so that NCBI's
formatters find no sequence by `gi|777` in its database, and B), read through the alias `prd_unf.pal` (`prd_u0y` first: NCBI reads Y's letters for the
unfetchable subject and does not warn); `prd_zunf0y` (Y `lcl|777` before `gi|777`) and `prd_zunfa` (`gi|777` and B), read
through `prd_zunf.pal` (the lookup gives Y, whose kept definition line does not hold `gi|777`: NCBI warns); `prd_otag`
(`gnl|BL_ORD_ID|0` stored with a text tag, which makes the lookup throw: NCBI warns and goes on) and its version 4 copy
`prd_otag_4`; `prd_wk5` (Y `ref|AAA00001.1|` kept by nothing, C `gb|AAA00001.2|` read first and matched weakly to A) and
`prd_ah4` (Y `lcl|AAA00001.1`, A `gb|AAA00001.1|`, Z `gb|ZZZ00001.1|` with `emb|AAA00001.1|` in its second definition
line: another sequence also holds A's id), with `prd_ahz1` and `prd_aha1` (review 1 of line DBID holdrec, H3: the same shape with
the packed numbers apart, Z `gb|ZZZ00001.1|` before A `gb|AAA00002.1|` in the prefetch's order, so that Z's second line
registers A's id first and NCBI reads Z, and A `gb|AAA00001.1|` before Z `gb|ZZZ00002.1|`, so that A's lookup gives Y and
NCBI warns); `prd_txself` (A itself, `gb|AAA00001.1|`, with taxid 99990 by
`-taxid_map prd_txself.map`, B without; the PSSM's own load reads the taxonomy database).
Review 2 of that line: `prd_xg0y` (Y `gnl|DB|OTHER ^A gnl|DB|SEQA`) and `prd_xga` (A `gnl|DB|SEQA`, B) through
`prd_xg.pal` (NCBI's scope reads Y's second definition line, which holds A's id); `prd_tw0y` (Y
`gb|AAA00002.1|gb|AAA00001.1|`, taxid 99990 by `prd_tw0y.map`) and `prd_twa` (A `gb|AAA00001.1|`, B) through `prd_tw.pal`
(GetBioseq's filter keeps no line of Y: no taxid lookup); `prd_paha` (a copy of `prd_ua`) and `prd_pahc8` (C
`gi|888|gb|CCC00001.1| ^A gi|777`) through `prd_pah.pal` (another holder of `gi|777`; a list is read in the order of
its names); `prd_tu2y` (Y `gi|777|gb|YYY00001.1|` of 20 letters,
taxid 99990 by `prd_tu2y.map`) before `prd_ua` through `prd_tu.pal` (the prefetch reads Y for the unfetchable A); and
the nucleotide `prdn_u0y`/`prdn_ua` (`prdn_u.nal`) and `prdn_z0y`/`prdn_za` (`prdn_z.nal`), the same shapes as
`prd_unf`/`prd_zunf`, for the minus-strand query `prdn_qrc.fna` (BLASTN and TBLASTX prefetch the length of a
minus-strand Seq-align's subject); `prd_mb0ys` (Y `gb|BBB00001.1|`, 100 letters) and `prd_mbab` (A, B `gb|BBB00001|`,
C) through `prd_mb.pal` for `tests/psiblast_pssm_read_order.rs` (the last query's PSSM warning before the epilog).
Review 3 of that line: `prd_np` and its version 4 copy `prd_np_4` from `prd_np.faa` (A and B without `-parse_seqids`,
taxid 99990 by `-taxid 99990`: the PSSM reads them by `gnl|BL_ORD_ID|n` and looks their taxid up), and `prd_tc` (A
`gb|AAA00001.1|` taxid 99990 and B `gb|BBB00001.1|` taxid 150 by `prd_tc.map`, one slot of NCBI's taxonomy cache).
Review 4 of that line (the slot of NCBI's taxonomy cache that 99990 and 150 share, maps of the same names): `prd_m` (A
with the definition lines `gb|AAA00001.1|` taxid 99990, `gb|CCC00001.1|` 150 and `gb|DDD00001.1|` 99990: one load looks
99990 up twice around 150), `prd_m2` (A `gb|AAA00001.1|` 99990 and `gb|CCC00001.1|` 150, then B `gb|BBB00001.1|` 99990)
and `prd_ax` (A `gb|AAA00001.1|` 99990 and X `gb|XXX00001.1|` 150, a random sequence that no PSSM reads).
`--pssmread-only` builds only these.

Where the reports read their subjects one by one (line DBID taxrow, review 3 H2 of pssmread), version 5:
`txr_p` (protein, `txr_p.faa`) and `txr_n` (nucleotide, `txr_n.fna`, the proteins' back-translations), each a decoy
`gb|DDD00001.1|` taxid 9606 without hits, A `gb|AAA00001.1|` taxid 9606 (the best hit of `txr_q.faa` / `txr_q.fna`;
`txr_q2.*` add a query without hits; `txr_q3.faa` is `txr_q.faa`'s query twice) and B `gb|BBB00001.1|` taxid 99990,
whose lookup writes the offset error of `tests/seqdb/taxdb/offset_last_past_end` (`txr.map`), for
`tests/taxonomy_read_order.rs`; `txr_s` (protein,
`txr_s.faa`) and `txr_sn` (nucleotide, `txr_s.fna`) for its `-sorthits` cases (line DBID taxrow2): the decoy, A and F
`gb|FFF00001.1|` taxid 99990 (`txr_s.map`), the first 45 letters of `txr_q.faa` (135 of `txr_q.fna`), whose identities
put it before A with `-sorthits 3` only.
`--taxrow-only` builds only these.

Text Seq-ids that differ only in the case of their letters in two databases (line DBID pircase), version 5, made from
the FASTA of the same names: `pcs_pir_y` (Y `pir||PIRNAME`, the best hit of `pcs_q.faa`) and `pcs_pir_a` (A
`pir||pirname`, B `gb|BBB00001.1|`), `pcs_prf_y` and `pcs_prf_a` (`prf||PRFNAME` and `prf||prfname`), `pcs_piracc_y`
and `pcs_piracc_a` (`pir|ACC01.1|PIRNAME` and `pir|acc01.1|pirname`), `pcs_gb_y` and `pcs_gb_a` (the names alone
`gb||locusy` and `gb||LOCUSY`), the controls `pcs_ctl_y` and `pcs_ctl_a` (`pir||PIRNAME` and `pir||PIRNAMX`),
`pcs_embgb_y` and `pcs_embgb_a` (`gb||locusy` and `emb||LOCUSY`: another alternative) and `pcs_sptr_y` and
`pcs_sptr_a` (`sp||NAMEY` and `tr||namey`: another release), and `pcs_ngb_y` and `pcs_ngb_a` (nucleotide, the
proteins' back-translations, `gb||locusy` and `gb||LOCUSY`, query `pcs_q.fna`). NCBI's scope takes the two ids of a
pair of one alternative and release for one and writes the names of the one it reads first for both; the keys of a name
and of a FASTA text are as written. `--pircase-only` builds only these.

Copies of one record that follow each other in a hit list (line DBID N3; `make_join_fasta.py`), all version 5:
`pjoin_a.*`, `pjoin_b.*`, `pjoin_c.*` and `njoin_a.*`, `njoin_b.*`, `njoin_c.*` from the FASTA of the same names, read
through `pjoin_abc.pal` and `njoin_abc.nal`; `pjoin_bt.*` and `njoin_bt.*` from `pjoin_b.faa` and `njoin_b.fna` with
taxid 9606, read in place of the b databases through `pjoin_abt.pal` and `njoin_abt.nal` (copies with other taxids);
`pjoin_x.*` and `njoin_x.*` from the FASTA of the same names (the definition lines of r1 and r3 with other letters),
read after `pjoin_a` and `njoin_a` through `pjoin_ax.pal` and `njoin_ax.nal`; `njoin_ta.*` and `njoin_tb.*` from
`njoin_t.fna` with taxid 9606, through `njoin_tab.nal`. `--join-only` builds only these.

Copies of one record that only `-sorthits` puts next to each other (line WPUB SORT; `make_sortjoin_fasta.py`), version
5: `psort_a.*`, `psort_b.*` and `nsort_a.*`, `nsort_b.*` from the FASTA of the same names, read through `psort_ab.pal`
and `nsort_ab.nal`; `psort_m1.*`, `psort_m2.*`, `nsort_m1.*` and `nsort_m2.*` (records whose Seq-align ids match but
that are not copies); `psort_so.*` and `nsort_so.*` (two such records next to each other in the search's order);
`nsort_rep.*` (such a pair whose record holds the query `nsort_qr.fna` once and its first 150 nt once more, line WPUB SORT23);
`psort_hs.*` and `nsort_hs.*` (such a pair and a third record whose id matches the second's, line WPUB SORT32);
`psort_h2.*`, `psort_hr.*` and `nsort_h2.*` (the first two of these alone: in this order, the second first, and with
each other's letters), line WPUB S49;
`psort_3p.*`, `psort_fl.*`, and `psort_w0.*` to `psort_w2.*`, `psort_v0.*`, `psort_v1.*`, `psort_y0.*`, `psort_y1.*` and
`psort_z0.*` to `psort_z2.*`, `psort_e0.*`, `psort_e1.*`, `psort_c0.*`, `psort_c1.*` (one accession in two or three
databases), line RG-X, #2201.
`--sortjoin-only` builds only these.

psiblast's PSSM reads that another sequence answers, across the run's queries (line DBID hr-3, review 1), version 5,
from the FASTA of the same names: through `prd_hzhy.pal`, `prd_hz` (Z `gi|8199|ref|XP_819999.1|`), `prd_hh` (H with
the lines `gi|8101|ref|XP_810001.1|`, `ref|NP_100001.1|` and `gi|8199|ref|XP_819999.1|`), `prd_hy` (Y with
`gi|8201|ref|XP_820001.1|` and `gi|8199|ref|XP_819999.1|`), `prd_hs` (S `ref|NP_100001.1|`, B `ref|NP_100000.1|`) and
`prd_hu` (without parsed Seq-ids, so that the lookups of the list fail), for `prd_hq4.faa` (queries of H, Y, S, Z: the
loader's registry gives H for S's id, whose new blob registers `gi|8199` again, so Z's read gets H: H1); through
`prd_mst.pal`, `prd_mo` (O `ref|NP_200001.1|`), `prd_ms` (S `ref|NP_200001.1|` with `ref|NP_300001.1|` on a second
line) and `prd_mt` (T `ref|NP_300001.1|`), for `prd_mq12.faa` (queries of T, S: T's read loads S's blob by T's id, so
S's read gets S by the registry, not the lookup's O: M3); `prd_h1` (H1 with `gi|8301|ref|XP_830001.1|`,
`ref|NP_100001.1|` and `gi|8199|ref|XP_819999.1|`) and `prd_h2` (H2 with `gi|8401|ref|XP_840001.1|`,
`ref|NP_100000.1|` and `gi|8199|ref|XP_819999.1|`), searched after `prd_hz` and before `prd_hy`, `multidb/pP` and
`multidb/pU`, for `prd_hm1.faa` and `prd_hm2.faa` (queries of H1, H2, Y, then S with one of `ref|NP_100001.1|` and
`ref|NP_100000.1|` whole and the other's first 70 letters, then Z: S's two PSSM reads load H1 and H2, whose blobs
register `gi|8199` again in the read order, so Z's read gets the holder read last: review 2, M-A). `--heldread-only`
builds only these.

Assemblies whose contigs share a name (line DBID hr2c3; `make_contig_fasta.py`), version 5: `nctg_a.*`, `nctg_l.*`,
`nctg_g.*`, `nctg_s.*`, `nctg_0t.*`, `nctg_m.*`, `nctg_mg.*`, `nctg_ms.*`, `nctg_0p.*` and `nctg_0pm.*` from the FASTA
of the same names, each one record `lcl|contig_1` (other letters, longer and shorter sequences than `nctg_a`'s and
`nctg_m`'s), searched as `-db "nctg_a nctg_l"` and so on. `--contig-only` builds only these.
"""
import argparse
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEQID = HERE.parents[1] / "seqid" / "fasta"
DROPPED_VARIANTS = (
    "pdb|1ABC|AA",
    "pdb|1ABC|",
    "sp|P99999|",
    "ref|NP_000002|",
    "bbs|123",
    "gnl|PIG|123",
    "nat|NA000001.1|",
)


def records(path: Path) -> list[str]:
    return [">" + record for record in path.read_text().split(">")[1:]]


def build_weak(args: argparse.Namespace) -> None:
    for name, dbtype, extension in (("pweak", "prot", "faa"), ("pweak_r", "prot", "faa"), ("nweak", "nucl", "fna")):
        for version in (5, 4):
            subprocess.run(
                [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{extension}"),
                 "-dbtype", dbtype, "-parse_seqids", "-blastdb_version", str(version),
                 "-title", f"{name}_v{version} (parsed Seq-ids)", "-out", str(args.out / f"{name}_v{version}")],
                check=True, stdout=subprocess.DEVNULL)


def build_copytaxid(args: argparse.Namespace) -> None:
    for name, fasta, dbtype, taxid in (("pdup_t", "pdup.faa", "prot", "9606"), ("pdup_u", "pdup.faa", "prot", None),
                                       ("pdup_n", "pdup.faa", "prot", "99990"), ("pdup_o", "pdup.faa", "prot", "99990"),
                                       ("pdupe_a", "pdupe.faa", "prot", None), ("pdupe_t", "pdupe.faa", "prot", "9606"),
                                       ("ndup_a", "ndup.fna", "nucl", None), ("ndup_t", "ndup.fna", "nucl", "9606")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)]
            + (["-taxid", taxid] if taxid else []),
            check=True, stdout=subprocess.DEVNULL)
    for alias, names, extension in (("pdup_at", "pdup_a pdup_t", "pal"), ("pdup_tu", "pdup_t pdup_u", "pal"),
                                    ("pdup_no", "pdup_n pdup_o", "pal"), ("pdupe_at", "pdupe_a pdupe_t", "pal"),
                                    ("ndup_at", "ndup_a ndup_t", "nal")):
        (args.out / f"{alias}.{extension}").write_text(
            f"#\n# Alias file of line DBID, N1b\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_titlesrc(args: argparse.Namespace) -> None:
    for name, fasta, dbtype, taxid in (("ndupe_a", "ndupe.fna", "nucl", None), ("ndupe_t", "ndupe.fna", "nucl", "9606"),
                                       ("nsubj_t", "nsubj.fna", "nucl", "9606"),
                                       ("nsubjg_t", "nsubjg.fna", "nucl", "9606"),
                                       ("psubj_a", "psubj.faa", "prot", None), ("psubj_t", "psubj.faa", "prot", "9606"),
                                       ("psubjb_a", "psubjb.faa", "prot", None),
                                       ("psubjb_t", "psubjb.faa", "prot", "9606")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)]
            + (["-taxid", taxid] if taxid else []),
            check=True, stdout=subprocess.DEVNULL)
    for alias, names, extension in (("ndupe_at", "ndupe_a ndupe_t", "nal"), ("psubj_at", "psubj_a psubj_t", "pal"),
                                    ("psubjb_at", "psubjb_a psubjb_t", "pal")):
        (args.out / f"{alias}.{extension}").write_text(
            f"#\n# Alias file of line DBID, N1b L1\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_titlesrcgi(args: argparse.Namespace) -> None:
    for name, taxid in (("ndupg_a", None), ("ndupg_t", "9606")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "ndupg.fna"), "-dbtype", "nucl", "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)]
            + (["-taxid", taxid] if taxid else []),
            check=True, stdout=subprocess.DEVNULL)
    (args.out / "ndupg_at.nal").write_text(
        "#\n# Alias file of line RG-XT, unit U10\n#\nTITLE ndupg_at (two databases, parsed Seq-ids)\n"
        "DBLIST ndupg_a ndupg_t\n")


def build_runendgi(args: argparse.Namespace) -> None:
    for name, taxid in (("pdupg_a", None), ("pdupg_t", "9606")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "pdupg.faa"), "-dbtype", "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)]
            + (["-taxid", taxid] if taxid else []),
            check=True, stdout=subprocess.DEVNULL)
    (args.out / "pdupg_at.pal").write_text(
        "#\n# Alias file of line RG-XT, item X7-2h-U12\n#\nTITLE pdupg_at (two databases, parsed Seq-ids)\n"
        "DBLIST pdupg_a pdupg_t\n")
    for name, fasta, dbtype in (("plng_v5", "plng.faa", "prot"), ("nlng_v5", "nlng.fna", "nucl")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def build_emptytitle(args: argparse.Namespace) -> None:
    for name, fasta, dbtype in (("nbare_t", "nbare.fna", "nucl"), ("pbare_t", "pbare.faa", "prot")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-blastdb_version", "5",
             "-taxid", "9606", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def build_tabfields(args: argparse.Namespace) -> None:
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "ppunct.faa"), "-dbtype", "prot", "-blastdb_version", "4",
         "-title", "ppunct_np", "-out", str(args.out / "ppunct_np")],
        check=True, stdout=subprocess.DEVNULL)


def build_pfbatch(args: argparse.Namespace) -> None:
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "nordtag.fna"), "-dbtype", "nucl", "-parse_seqids",
         "-blastdb_version", "5", "-title", "nordtag_v5 (parsed Seq-ids)", "-out", str(args.out / "nordtag_v5")],
        check=True, stdout=subprocess.DEVNULL)


def build_pfwarn(args: argparse.Namespace) -> None:
    for name, fasta, dbtype, version in (("ntag_t5", "nordtag.fna", "nucl", "5"), ("nlook_t4", "nlook.fna", "nucl", "4"),
                                         ("pshare_t5", "pshare.faa", "prot", "5")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", version, "-taxid", "99990", "-title", f"{name} (parsed Seq-ids, taxid 99990)",
             "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "pfw_weak.faa"), "-dbtype", "prot", "-parse_seqids",
         "-blastdb_version", "5", "-title", "pfw_weak_v5 (parsed Seq-ids)", "-out", str(args.out / "pfw_weak_v5")],
        check=True, stdout=subprocess.DEVNULL)
    bad = args.out / "pfw_bad"
    bad.mkdir(exist_ok=True)
    for path in sorted(args.out.glob("ntag_t5.*")):
        data = bytearray(path.read_bytes())
        if path.suffix == ".ndb":
            # The flags of an LMDB page header (8-byte number, 2 bytes of padding, 2 of flags).
            flags = 6 * 4096 + 10
            assert data[flags] != 0, "page 6 of ntag_t5.ndb is no longer the accession table's leaf"
            data[flags] = 0
        (bad / path.name).write_bytes(bytes(data))


def build_pfworder(args: argparse.Namespace) -> None:
    for name, fasta, dbtype, taxids in (("ntagx_t5", "nordtagx.fna", "nucl", None),
                                        ("ntagc_t5", "nordtagc.fna", "nucl", "nordtagc.taxid_map"),
                                        ("ptagx_t5", "pordtagx.faa", "prot", None),
                                        ("ptagc_t5", "pordtagc.faa", "prot", "pordtagc.taxid_map"),
                                        ("pslot11_t5", "pordslot11.faa", "prot", "pordslot11.taxid_map"),
                                        ("pslot12_t5", "pordslot12.faa", "prot", "pordslot12.taxid_map"),
                                        ("pslot10_t5", "pordslot10.faa", "prot", "pordslot10.taxid_map"),
                                        ("pslotc_t5", "pordslotc.faa", "prot", "pordslotc.taxid_map"),
                                        ("pslotr_t5", "pordslotr.faa", "prot", "pordslot11.taxid_map"),
                                        ("pslotm_t5", "pordslotm.faa", "prot", "pordslot11.taxid_map"),
                                        ("ptie_t5", "pordtie.faa", "prot", "pordtie.taxid_map"),
                                        ("ptie150_t5", "pordtie.faa", "prot", "pordtie150.taxid_map"),
                                        ("pslotmix_t5", "pordslotmix.faa", "prot", "pordslotmix.taxid_map"),
                                        ("pslotmix12_t5", "pordslotmix12.faa", "prot", "pordslotmix12.taxid_map"),
                                        ("pslottie_t5", "pordslottie.faa", "prot", "pordslottie.taxid_map"),
                                        ("pslotscope_t5", "pordslotscope.faa", "prot", "pordslotscope.taxid_map"),
                                        ("pva_t5", "pordva.faa", "prot", None), ("pvb_t5", "pordvb.faa", "prot", None),
                                        ("pvc_t5", "pordvc.faa", "prot", None), ("pvd_t5", "pordvd.faa", "prot", None)):
        if taxids is None:
            taxid_args, title = ["-taxid", "99990"], "taxid 99990"
        else:
            # The map's taxids, the largest first ("taxids 99990 and 150", "taxids 99990, 9606 and 150").
            named = sorted({int(line.split()[1]) for line in (HERE / taxids).read_text().splitlines() if line.strip()},
                           reverse=True)
            listed = ", ".join(str(taxid) for taxid in named[:-1]) + f" and {named[-1]}"
            taxid_args, title = ["-taxid_map", str(HERE / taxids)], f"taxids {listed}"
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", *taxid_args, "-title", f"{name} (parsed Seq-ids, {title})",
             "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for alias, names in (("pvab_t5", "pva_t5 pvb_t5"), ("pvcd_t5", "pvc_t5 pvd_t5")):
        (args.out / f"{alias}.pal").write_text(
            f"#\n# Alias file of line NP, item O4b2-10\n#\nTITLE {alias} (two databases, parsed Seq-ids, taxid 99990)\n"
            f"DBLIST {names}\n")


def build_weakbatch(args: argparse.Namespace) -> None:
    for name, fasta in (("wkb_e3_v5", "wkb_e3.faa"), ("wkb_p1_v5", "wkb_p1.faa")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def build_pssmrows(args: argparse.Namespace) -> None:
    for name in ("psr_cpa", "psr_cpb", "psr_cbx", "psr_jm", "psr_jn", "psr_jx1", "psr_jx2", "psr_jctl", "psr_self",
                 "psr_cu", "psr_cl", "psr_ce", "psr_ka", "psr_kb", "psr_gim", "psr_gz", "psr_gimn", "psr_jv", "psr_vm"):
        nucleotides = name == "psr_gimn"
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{'fna' if nucleotides else 'faa'}"),
             "-dbtype", "nucl" if nucleotides else "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for alias, names in (("psr_cp", "psr_cpa psr_cpb"), ("psr_cbxp", "psr_cbx psr_cpb"), ("psr_jx", "psr_jx1 psr_jx2"),
                         ("psr_cul", "psr_cu psr_cl"), ("psr_cue", "psr_cu psr_ce"), ("psr_k", "psr_ka psr_kb")):
        (args.out / f"{alias}.pal").write_text(
            f"#\n# Alias file of line DBID, pssmrows\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_pssmread(args: argparse.Namespace) -> None:
    for name, fasta, version in (("prd_av", "prd_av.faa", "5"), ("prd_as1", "prd_as1.faa", "5"),
                                 ("prd_ad", "prd_ad.faa", "5"), ("prd_ar", "prd_ar.faa", "5"),
                                 ("prd_t2", "prd_t2.faa", "5"), ("prd_as1_4", "prd_as1.faa", "4"),
                                 ("prd_u0y", "prd_u0y.faa", "5"), ("prd_ua", "prd_ua.faa", "5"),
                                 ("prd_zunf0y", "prd_zunf0y.faa", "5"), ("prd_zunfa", "prd_zunfa.faa", "5"),
                                 ("prd_otag", "prd_otag.faa", "5"), ("prd_otag_4", "prd_otag.faa", "4"),
                                 ("prd_wk5", "prd_wk5.faa", "5"), ("prd_ah4", "prd_ah4.faa", "5"),
                                 ("prd_ahz1", "prd_ahz1.faa", "5"), ("prd_aha1", "prd_aha1.faa", "5"),
                                 ("prd_txself", "prd_txself.faa", "5"),
                                 ("prd_xg0y", "prd_xg0y.faa", "5"), ("prd_xga", "prd_xga.faa", "5"),
                                 ("prd_tw0y", "prd_tw0y.faa", "5"), ("prd_twa", "prd_twa.faa", "5"),
                                 ("prd_paha", "prd_paha.faa", "5"), ("prd_pahc8", "prd_pahc8.faa", "5"),
                                 ("prd_tu2y", "prd_tu2y.faa", "5"), ("prd_mb0ys", "prd_mb0ys.faa", "5"),
                                 ("prd_mbab", "prd_mbab.faa", "5"),
                                 ("prdn_u0y", "prdn_u0y.fna", "5"), ("prdn_ua", "prdn_ua.fna", "5"),
                                 ("prdn_z0y", "prdn_z0y.fna", "5"), ("prdn_za", "prdn_za.fna", "5"),
                                 ("prd_tc", "prd_tc.faa", "5"), ("prd_m", "prd_m.faa", "5"),
                                 ("prd_m2", "prd_m2.faa", "5"), ("prd_ax", "prd_ax.faa", "5")):
        maps = {"prd_txself": "prd_txself.map", "prd_tw0y": "prd_tw0y.map", "prd_tu2y": "prd_tu2y.map",
                "prd_tc": "prd_tc.map", "prd_m": "prd_m.map", "prd_m2": "prd_m2.map", "prd_ax": "prd_ax.map"}
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta),
             "-dbtype", "nucl" if fasta.endswith(".fna") else "prot", "-parse_seqids",
             "-blastdb_version", version, "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name)]
            + (["-taxid_map", str(HERE / maps[name])] if name in maps else []),
            check=True, stdout=subprocess.DEVNULL)
    # Without parsed Seq-ids: the PSSM reads by the ordinal id (review 3 of line DBID pssmread, H1).
    for name, version in (("prd_np", "5"), ("prd_np_4", "4")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "prd_np.faa"), "-dbtype", "prot",
             "-taxid", "99990", "-blastdb_version", version, "-title", f"{name} (no parsed Seq-ids)",
             "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for alias, names, extension in (("prd_unf", "prd_u0y prd_ua", "pal"), ("prd_zunf", "prd_zunf0y prd_zunfa", "pal"),
                                    ("prd_xg", "prd_xg0y prd_xga", "pal"), ("prd_tw", "prd_tw0y prd_twa", "pal"),
                                    ("prd_pah", "prd_paha prd_pahc8", "pal"), ("prd_tu", "prd_tu2y prd_ua", "pal"),
                                    ("prd_mb", "prd_mb0ys prd_mbab", "pal"),
                                    ("prdn_u", "prdn_u0y prdn_ua", "nal"), ("prdn_z", "prdn_z0y prdn_za", "nal")):
        (args.out / f"{alias}.{extension}").write_text(
            f"#\n# Alias file of line DBID, pssmread\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_taxrow(args: argparse.Namespace) -> None:
    for name, fasta, taxid_map in (("txr_p", "txr_p.faa", "txr.map"), ("txr_n", "txr_n.fna", "txr.map"),
                                   ("txr_s", "txr_s.faa", "txr_s.map"), ("txr_sn", "txr_s.fna", "txr_s.map")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta),
             "-dbtype", "nucl" if fasta.endswith(".fna") else "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name),
             "-taxid_map", str(HERE / taxid_map)],
            check=True, stdout=subprocess.DEVNULL)


def build_pircase(args: argparse.Namespace) -> None:
    for name, extension in (("pcs_pir_y", "faa"), ("pcs_pir_a", "faa"), ("pcs_prf_y", "faa"), ("pcs_prf_a", "faa"),
                            ("pcs_piracc_y", "faa"), ("pcs_piracc_a", "faa"), ("pcs_gb_y", "faa"), ("pcs_gb_a", "faa"),
                            ("pcs_ctl_y", "faa"), ("pcs_ctl_a", "faa"), ("pcs_embgb_y", "faa"), ("pcs_embgb_a", "faa"),
                            ("pcs_sptr_y", "faa"), ("pcs_sptr_a", "faa"), ("pcs_ngb_y", "fna"), ("pcs_ngb_a", "fna")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{extension}"),
             "-dbtype", "nucl" if extension == "fna" else "prot", "-parse_seqids", "-blastdb_version", "5",
             "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def build_join(args: argparse.Namespace) -> None:
    for name, fasta, dbtype, taxid in (("pjoin_a", "pjoin_a.faa", "prot", None), ("pjoin_b", "pjoin_b.faa", "prot", None),
                                       ("pjoin_c", "pjoin_c.faa", "prot", None), ("pjoin_bt", "pjoin_b.faa", "prot", "9606"),
                                       ("njoin_a", "njoin_a.fna", "nucl", None), ("njoin_b", "njoin_b.fna", "nucl", None),
                                       ("njoin_c", "njoin_c.fna", "nucl", None), ("njoin_bt", "njoin_b.fna", "nucl", "9606"),
                                       ("pjoin_x", "pjoin_x.faa", "prot", None), ("njoin_x", "njoin_x.fna", "nucl", None),
                                       ("njoin_ta", "njoin_t.fna", "nucl", "9606"), ("njoin_tb", "njoin_t.fna", "nucl", "9606")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)]
            + (["-taxid", taxid] if taxid else []),
            check=True, stdout=subprocess.DEVNULL)
    for alias, names, extension in (("pjoin_abc", "pjoin_a pjoin_b pjoin_c", "pal"),
                                    ("pjoin_abt", "pjoin_a pjoin_bt pjoin_c", "pal"),
                                    ("njoin_abc", "njoin_a njoin_b njoin_c", "nal"),
                                    ("njoin_abt", "njoin_a njoin_bt njoin_c", "nal"),
                                    ("pjoin_ax", "pjoin_a pjoin_x", "pal"), ("njoin_ax", "njoin_a njoin_x", "nal"),
                                    ("njoin_tab", "njoin_ta njoin_tb", "nal")):
        count = {2: "two", 3: "three"}[len(names.split())]
        (args.out / f"{alias}.{extension}").write_text(
            f"#\n# Alias file of line DBID, N3\n#\nTITLE {alias} ({count} databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_sortjoin(args: argparse.Namespace) -> None:
    """Line WPUB SORT: copies of one record that only `-sorthits` puts next to each other."""
    for name, fasta, dbtype in (("psort_a", "psort_a.faa", "prot"), ("psort_b", "psort_b.faa", "prot"),
                                ("nsort_a", "nsort_a.fna", "nucl"), ("nsort_b", "nsort_b.fna", "nucl"),
                                ("psort_m1", "psort_m1.faa", "prot"), ("psort_m2", "psort_m2.faa", "prot"),
                                ("nsort_m1", "nsort_m1.fna", "nucl"), ("nsort_m2", "nsort_m2.fna", "nucl"),
                                ("psort_so", "psort_so.faa", "prot"), ("nsort_so", "nsort_so.fna", "nucl"),
                                ("nsort_rep", "nsort_rep.fna", "nucl"),
                                ("psort_hs", "psort_hs.faa", "prot"), ("nsort_hs", "nsort_hs.fna", "nucl"),
                                ("psort_h2", "psort_h2.faa", "prot"), ("nsort_h2", "nsort_h2.fna", "nucl"),
                                ("psort_hr", "psort_hr.faa", "prot"), ("psort_3p", "psort_3p.faa", "prot"),
                                ("psort_fl", "psort_fl.faa", "prot"), ("psort_w0", "psort_w0.faa", "prot"),
                                ("psort_w1", "psort_w1.faa", "prot"), ("psort_w2", "psort_w2.faa", "prot"),
                                ("psort_v0", "psort_v0.faa", "prot"), ("psort_v1", "psort_v1.faa", "prot"),
                                ("psort_y0", "psort_y0.faa", "prot"), ("psort_y1", "psort_y1.faa", "prot"),
                                ("psort_z0", "psort_z0.faa", "prot"), ("psort_z1", "psort_z1.faa", "prot"),
                                ("psort_z2", "psort_z2.faa", "prot"), ("psort_e0", "psort_e0.faa", "prot"),
                                ("psort_e1", "psort_e1.faa", "prot"), ("psort_c0", "psort_c0.faa", "prot"),
                                ("psort_c1", "psort_c1.faa", "prot")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    # makeblastdb writes `#` for a title's byte outside ' ' to '~', so the byte is put into the headers after it.
    headers = args.out / "psort_fl.phr"
    raw = headers.read_bytes()
    assert raw.count(b"record # one") == 1
    headers.write_bytes(raw.replace(b"record # one", b"record \xe9 one"))
    for alias, names, extension in (("psort_ab", "psort_a psort_b", "pal"), ("nsort_ab", "nsort_a nsort_b", "nal")):
        (args.out / f"{alias}.{extension}").write_text(
            f"#\n# Alias file of line WPUB, SORT\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")


def build_contig(args: argparse.Namespace) -> None:
    """Line DBID hr2c3: assemblies whose contigs share a name (`make_contig_fasta.py`), searched together."""
    for name in ("nctg_a", "nctg_l", "nctg_g", "nctg_s", "nctg_0t", "nctg_m", "nctg_mg", "nctg_ms", "nctg_0p",
                 "nctg_0pm"):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.fna"), "-dbtype", "nucl", "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def build_heldread(args: argparse.Namespace) -> None:
    """Line DBID hr-3 (review 1, H1 and M3; review 2, M-A): psiblast's PSSM read that another sequence answers, and
    the run's record."""
    for name, parsed in (("prd_hz", True), ("prd_hh", True), ("prd_hy", True), ("prd_hs", True), ("prd_hu", False),
                         ("prd_mo", True), ("prd_ms", True), ("prd_mt", True), ("prd_h1", True), ("prd_h2", True)):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.faa"), "-dbtype", "prot"]
            + (["-parse_seqids"] if parsed else []) + ["-blastdb_version", "5",
             "-title", f"{name} ({'parsed' if parsed else 'no parsed'} Seq-ids)", "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for alias, names in (("prd_hzhy", "prd_hz prd_hh prd_hy prd_hs prd_hu"), ("prd_mst", "prd_mo prd_ms prd_mt")):
        (args.out / f"{alias}.pal").write_text(
            f"#\n# Alias file of line DBID, hr-3\n#\nTITLE {alias} (parsed Seq-ids)\nDBLIST {names}\n")


def build_lru(args: argparse.Namespace) -> None:
    """Line DBID hr-1 f1 (review 1, M1): CBlastDbDataLoader::m_Ids 1,000-handle LRU eviction."""
    for name in ("lru12x100", "lru9x100", "lru12x1"):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.faa"),
             "-dbtype", "prot", "-parse_seqids", "-blastdb_version", "5",
             "-title", f"{name} (parsed Seq-ids)", "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ncbi-bin", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=HERE)
    ap.add_argument("--weak-only", action="store_true", help="build only the databases of line DBID N2c")
    ap.add_argument("--copytaxid-only", action="store_true", help="build only the databases of line DBID N1b")
    ap.add_argument("--join-only", action="store_true", help="build only the databases of line DBID N3")
    ap.add_argument("--titlesrc-only", action="store_true", help="build only the databases of line DBID N1b L1")
    ap.add_argument("--titlesrcgi-only", action="store_true", help="build only the databases of line RG-XT unit U10")
    ap.add_argument("--runendgi-only", action="store_true", help="build only the databases of line RG-XT item X7-2h-U12")
    ap.add_argument("--emptytitle-only", action="store_true", help="build only the databases of line DBID H3")
    ap.add_argument("--tabfields-only", action="store_true", help="build only the database of line DBID tabfields")
    ap.add_argument("--pfbatch-only", action="store_true", help="build only the database of line DBID pfbatch")
    ap.add_argument("--pfwarn-only", action="store_true", help="build only the databases of line DBID pfwarn")
    ap.add_argument("--pfworder-only", action="store_true", help="build only the databases of line NP item O4b2-10")
    ap.add_argument("--weakbatch-only", action="store_true", help="build only the databases of line DBID weakbatch")
    ap.add_argument("--pssmrows-only", action="store_true", help="build only the databases of line DBID pssmrows")
    ap.add_argument("--pssmread-only", action="store_true", help="build only the databases of line DBID pssmread")
    ap.add_argument("--taxrow-only", action="store_true", help="build only the databases of line DBID taxrow")
    ap.add_argument("--pircase-only", action="store_true", help="build only the databases of line DBID pircase")
    ap.add_argument("--lru-only", action="store_true", help="build only the databases of line DBID hr-1 f1 (m_Ids LRU)")
    ap.add_argument("--heldread-only", action="store_true", help="build only the databases of line DBID hr-3")
    ap.add_argument("--contig-only", action="store_true", help="build only the databases of line DBID hr2c3")
    ap.add_argument("--sortjoin-only", action="store_true", help="build only the databases of line WPUB SORT")
    args = ap.parse_args()
    if args.weak_only:
        build_weak(args)
        return 0
    if args.copytaxid_only:
        build_copytaxid(args)
        return 0
    if args.join_only:
        build_join(args)
        return 0
    if args.titlesrc_only:
        build_titlesrc(args)
        return 0
    if args.titlesrcgi_only:
        build_titlesrcgi(args)
        return 0
    if args.runendgi_only:
        build_runendgi(args)
        return 0
    if args.emptytitle_only:
        build_emptytitle(args)
        return 0
    if args.tabfields_only:
        build_tabfields(args)
        return 0
    if args.pfbatch_only:
        build_pfbatch(args)
        return 0
    if args.pfwarn_only:
        build_pfwarn(args)
        return 0
    if args.pfworder_only:
        build_pfworder(args)
        return 0
    if args.weakbatch_only:
        build_weakbatch(args)
        return 0
    if args.pssmrows_only:
        build_pssmrows(args)
        return 0
    if args.pssmread_only:
        build_pssmread(args)
        return 0
    if args.taxrow_only:
        build_taxrow(args)
        return 0
    if args.pircase_only:
        build_pircase(args)
        return 0
    if args.lru_only:
        build_lru(args)
        return 0
    if args.heldread_only:
        build_heldread(args)
        return 0
    if args.contig_only:
        build_contig(args)
        return 0
    if args.sortjoin_only:
        build_sortjoin(args)
        return 0
    variants = [r for r in records(SEQID / "variants.fa") if r[1:].split()[0] not in DROPPED_VARIANTS]
    all_records = (records(SEQID / "prot_ids.fa") + records(SEQID / "prot_extra.fa") + variants
                   + records(HERE / "gen.faa"))
    work = args.out / "work"
    work.mkdir(exist_ok=True)
    for version, kept in (
        (4, all_records),
        (5, [r for r in all_records if not r.startswith((">gi|1414 ", ">lcl|123 "))]),
    ):
        fasta = work / f"prot_v{version}.fa"
        fasta.write_text("".join(kept))
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(fasta), "-dbtype", "prot", "-parse_seqids",
             "-blastdb_version", str(version), "-title", f"prot_v{version} (parsed Seq-ids)",
             "-taxid_map", str(SEQID / "taxmap_prot.txt"), "-out", str(args.out / f"prot_v{version}")],
            check=True, stdout=subprocess.DEVNULL)
        fasta.unlink()
    work.rmdir()
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "refuse.faa"), "-dbtype", "prot",
         "-parse_seqids", "-blastdb_version", "5", "-title", "refuse_v5 (parsed Seq-ids)",
         "-taxid_map", str(HERE / "taxmap_refuse.txt"), "-out", str(args.out / "refuse_v5")],
        check=True, stdout=subprocess.DEVNULL)
    nucl = records(HERE / "nucl.fna")
    work.mkdir(exist_ok=True)
    for version, kept in ((4, nucl), (5, [r for r in nucl if not r.startswith(">gi|1111 ")])):
        fasta = work / f"nucl_v{version}.fna"
        fasta.write_text("".join(kept))
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(fasta), "-dbtype", "nucl", "-parse_seqids",
             "-blastdb_version", str(version), "-title", f"nucl_v{version} (parsed Seq-ids)",
             "-taxid_map", str(HERE / "taxmap_nucl.txt"), "-out", str(args.out / f"nucl_v{version}")],
            check=True, stdout=subprocess.DEVNULL)
        fasta.unlink()
    work.rmdir()
    for name, version, title in (("nrefuse_v5", 5, "nrefuse_v5 (parsed Seq-ids)"),
                                 ("njoined_a", 4, "njoined_a"), ("njoined_b", 4, "njoined_b"),
                                 ("nambig_v4", 4, "nambig_v4")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / (name.split("_v")[0] + ".fna")),
             "-dbtype", "nucl", "-parse_seqids", "-blastdb_version", str(version), "-title", title,
             "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for name, dbtype, extension in (("pfound", "prot", "faa"), ("nfound", "nucl", "fna")):
        for version in (5, 4):
            subprocess.run(
                [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{extension}"),
                 "-dbtype", dbtype, "-parse_seqids", "-blastdb_version", str(version),
                 "-title", f"{name}_v{version} (parsed Seq-ids)", "-out", str(args.out / f"{name}_v{version}")],
                check=True, stdout=subprocess.DEVNULL)
    for name, fasta in (("pdup_a", "pdup.faa"), ("pdup_b", "pdup.faa"), ("pdup_c", "pdup_c.faa")):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for name, dbtype, extension in (("pord", "prot", "faa"), ("nord", "nucl", "fna")):
        for version in (5, 4):
            subprocess.run(
                [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{extension}"),
                 "-dbtype", dbtype, "-parse_seqids", "-blastdb_version", str(version),
                 "-title", f"{name}_v{version} (parsed Seq-ids)", "-out", str(args.out / f"{name}_v{version}")],
                check=True, stdout=subprocess.DEVNULL)
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "pord_x.faa"), "-dbtype", "prot", "-parse_seqids",
         "-blastdb_version", "5", "-title", "pord_x", "-out", str(args.out / "pord_x")],
        check=True, stdout=subprocess.DEVNULL)
    for name, dbtype, extension in (("plook", "prot", "faa"), ("nlook", "nucl", "fna")):
        for version in (5, 4):
            subprocess.run(
                [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.{extension}"),
                 "-dbtype", dbtype, "-parse_seqids", "-blastdb_version", str(version),
                 "-title", f"{name}_v{version} (parsed Seq-ids)", "-out", str(args.out / f"{name}_v{version}")],
                check=True, stdout=subprocess.DEVNULL)
    subprocess.run(
        [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / "plook_z.faa"), "-dbtype", "prot", "-parse_seqids",
         "-blastdb_version", "5", "-title", "plook_z", "-out", str(args.out / "plook_z")],
        check=True, stdout=subprocess.DEVNULL)
    for name, fasta, dbtype, versions in (("pshare", "pshare.faa", "prot", (5, 4)),
                                          ("nshare", "nshare.fna", "nucl", (5,))):
        for version in versions:
            subprocess.run(
                [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / fasta), "-dbtype", dbtype, "-parse_seqids",
                 "-blastdb_version", str(version), "-title", f"{name}_v{version} (parsed Seq-ids)",
                 "-out", str(args.out / f"{name}_v{version}")],
                check=True, stdout=subprocess.DEVNULL)
    for name in ("pshare_a", "pshare_b", "pshare_c", "pshare_d"):
        subprocess.run(
            [str(args.ncbi_bin / "makeblastdb"), "-in", str(HERE / f"{name}.faa"), "-dbtype", "prot", "-parse_seqids",
             "-blastdb_version", "5", "-title", name, "-out", str(args.out / name)],
            check=True, stdout=subprocess.DEVNULL)
    for alias, names in (("pshare_ab", "pshare_a pshare_b"), ("pshare_cd", "pshare_c pshare_d"),
                         ("pdup_abc", "pdup_a pdup_b pdup_c")):
        count = "three" if alias == "pdup_abc" else "two"
        (args.out / f"{alias}.pal").write_text(
            f"#\n# Alias file of line DBID, N2b\n#\nTITLE {alias} ({count} databases, parsed Seq-ids)\n"
            f"DBLIST {names}\n")
    (args.out / "plook_vz.pal").write_text(
        "#\n# Alias file of line DBID, N2b\n#\nTITLE plook_vz (two databases, parsed Seq-ids)\n"
        "DBLIST plook_v5 plook_z\n")
    (args.out / "pord_vx.pal").write_text(
        "#\n# Alias file of line DBID, N2a\n#\nTITLE pord_vx (two databases, parsed Seq-ids)\n"
        "DBLIST pord_x pord_v5\n")
    for alias, second in (("pdup_ab", "pdup_b"), ("pdup_ac", "pdup_c")):
        (args.out / f"{alias}.pal").write_text(
            f"#\n# Alias file of line DBID, N1\n#\nTITLE {alias} (two databases, parsed Seq-ids)\n"
            f"DBLIST pdup_a {second}\n")
    (args.out / "njoined.nal").write_text(
        "#\n# Alias file of line DBID, ID2b\n#\nTITLE njoined (two volumes, parsed Seq-ids)\n"
        "DBLIST njoined_a njoined_b\n")
    # Line DBID ordnum: aliases whose FIRST_OID leaves the first sequences out, so that the
    # rank of a searched sequence is not its OID (LOSAT's refusals name the OID).
    for alias, ext, title, names, first, last in (
        ("pfound_r", "pal", "OIDs 1 to 9 of pfound_v5", "pfound_v5", 2, 10),
        ("refuse_r", "pal", "OIDs 1 to 5 of refuse_v5", "refuse_v5", 2, 6),
        ("njoined_r", "nal", "njoined after nfound_v4, without it", "nfound_v4 njoined_a njoined_b", 3, 4),
    ):
        (args.out / f"{alias}.{ext}").write_text(
            f"#\n# Alias file of line DBID, ordnum\n#\nTITLE {alias} ({title})\n"
            f"DBLIST {names}\nFIRST_OID {first}\nLAST_OID {last}\n")
    (args.out / "pfound_nsl.txt").write_text("AAA00001.1\n")
    build_weak(args)
    build_copytaxid(args)
    build_join(args)
    build_sortjoin(args)
    build_titlesrc(args)
    build_titlesrcgi(args)
    build_runendgi(args)
    build_emptytitle(args)
    build_tabfields(args)
    build_pfbatch(args)
    build_pfwarn(args)
    build_pfworder(args)
    build_weakbatch(args)
    build_pssmrows(args)
    build_pssmread(args)
    build_lru(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

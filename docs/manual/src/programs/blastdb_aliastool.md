<!-- description: Combine BLAST databases or limit one to GI, seqid, or taxid lists using alias files, and convert GI or seqid lists to binary, with LOSAT blastdb_aliastool. -->

# blastdb_aliastool

`losat blastdb_aliastool` (`blastdb_aliastool` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) creates BLAST database alias files over version 4 and 5 databases without copying data, converts GI and sequence-id text lists into binary lists, and inspects binary seqid lists. Output files, messages and exit statuses match NCBI `blastdb_aliastool` 2.17.0 byte for byte apart from embedded dates (for the inputs LOSAT runs, and except failed writes below); non-UTF-8 bytes in options or `-dblist_file`/`-vdblist_file` lines are preserved verbatim.

## Synopsis

```bash
losat blastdb_aliastool -dblist "DB1 DB2" -dbtype prot -out NAME -title TITLE
losat blastdb_aliastool -db DB -dbtype prot -seqidlist IDS -out NAME
losat blastdb_aliastool -seqid_file_in IDS.txt [-seqid_file_out IDS.bsl] [-seqid_db DB]
losat blastdb_aliastool -gi_file_in GIS.txt [-gi_file_out GIS.bgl]
losat blastdb_aliastool -seqid_file_info IDS.bsl
```

## Modes

| Command | Output |
| --- | --- |
| `-dblist "A B"` or `-dblist_file FILE` with `-dbtype`, `-title`, `-out NAME` | `NAME.pal` (prot) or `NAME.nal` (nucl) combining `A` and `B` (restricted by `-gilist` if given). |
| `-db DB -gilist FILE -out NAME` | `NAME.pal`/`.nal` restricted to GIs in `FILE` (converting a text list to `NAME.p.gil`/`.n.gil`). |
| `-db DB -seqidlist FILE -out NAME` | `NAME.pal`/`.nal` restricted to sequence ids in `FILE` (text, or binary from `-seqid_file_in`). |
| `-db DB -taxidlist FILE -out NAME` | `NAME.pal`/`.nal` restricted to taxonomy ids in `FILE`. |
| `-db DB -oid_masks 1 -out NAME` | `NAME.pal`/`.nal` excluding `makeblastdb -oid_masks 1` sequences (write `-out` in `DB`'s directory). |
| `-num_volumes N -out NAME` | `NAME.pal`/`.nal` referencing `NAME.00` through `NAME.N-1`. |
| `-vdblist "SRR1 SRR2"` or `-vdblist_file FILE` | `NAME.nvl`/`.pvl` SRA (VDB) alias, or `VDBLIST` added to `-dblist` (LOSAT searches do not read VDB data). |
| `-gi_file_in FILE` | Binary GI list at `-gi_file_out` (default `FILE.bgl`). |
| `-seqid_file_in FILE` | Binary seqid list at `-seqid_file_out` (default `FILE.bsl`), titled `-seqid_title` (default: file name); `-seqid_db DB` filters against version 5 `DB` and records `DB`. |
| `-seqid_file_info FILE` | Prints id count, title, date and database of a binary seqid list. |

Alias files hold `NSEQ` and `LENGTH`, the sequences and letters the alias selects, as NCBI counts them when the alias file is opened. A list matching no sequences stops with NCBI's error (`No seqs in GILIST were found in BLAST database`) without leaving an alias file. Run `losat blastdb_aliastool -help` for all options.

## Differences from NCBI BLAST+

When a named output (`-seqid_file_out`, `-gi_file_out`, an alias file, or an unwritable existing `<gi_file_in>.bgl` without `-gi_file_out`), `-logfile`, or standard output (`-seqid_file_info` or `-seqid_file_out /dev/stdout` on a full device or closed pipe) cannot be opened or written, LOSAT ends with `BLAST failed to write output` (exit status 6) instead of status 0 or SIGPIPE ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory), [record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md)).

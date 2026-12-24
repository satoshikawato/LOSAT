- Date: 2026-12-25
- Entry: rpsblast's search units read the database's statistics where its formatter reads the
  database, as rpstblastn's units and every other search do, not where the database opens: an
  empty query and a format that needs a file name end as NCBI BLAST+ 2.17.0 ends them over a
  database whose read of OID 0's length LOSAT refuses (line WQA-LOG item D35-RPSOID0; decisions 1
  to 3 below, Owner-delegated, standing instruction 2026-09-29, restated 2026-10-07; changes the
  place of rpsblast's read in decision 1 of #2207)

## Database search: rpsblast's search units read the statistics at the formatter (`PD-LOSAT-DATABASE-SEARCH #RPSOID0`)

NCBI's rpsblast checks the database's frequency ratios, opens the database, checks `Query is
Empty!`, makes its formatter, checks the formats that need a file name and writes the prolog
(`rpsblast_app.cpp:132/140/155/167/188/191`) before its search units read the database's numbers
(`CLocalRPSBlast::Run`, `rpsblast_local.cpp:374-399`; the setup's read of the length of OID 0 for
a total that is not positive, `blast_setup.c:925-938`). Since #2207 every other search of LOSAT
reads the statistics where NCBI makes its formatter (`FormatterReads`), but rpsblast's search units
read them where the database opened (`statistics_at_open`). So over an alias file of `LENGTH 0`
whose index LOSAT refuses at OID 0 (the offsets of OID 0 past the index's mapped page), an empty
query and `-outfmt 13` or `14` without a file `-out` ended with LOSAT's database error, where NCBI
ends with `Query is Empty!` (exit status 0) or the XInclude error (exit status 1), with the same
bytes as over the same alias file of an index that LOSAT reads (NCBI BLAST+ 2.17.0, probe of the
item, 2026-12-25).

1. One read of the statistics, one owner of the units: rpsblast's units are built in
   `BlastpDatabase::read_at_formatter`, from the statistics that `FormatterReads` reads there
   (`RpsUnits::of`, the owner of rpsblast's and rpstblastn's units); the opening keeps only the
   units' options (`-searchsp`, `-dbsize`), and `statistics_at_open` is removed. A path that asks
   for the units before that read stops with LOSAT's internal error, as one that asks for the
   statistics. What rpsblast sets in the options handle (`CompositionBasedStats` 0 without
   frequency ratios, the database's length of the requests of the archive and of the search
   strategy: `rps_hooks::note_handle_sets`) is set right after that read (`make_formatter`); the
   requests that hold it are written batch by batch, after it. Not taken: the read at the opening
   (decision 1 of #2207), which keeps the refusal before `Query is Empty!`; a case of its own for
   that layout of the index.
2. What moves: LOSAT's refusals of the units' reads (OID 0 of the `-db` name, and over several
   volumes each volume's own OID 0, `RpsUnit::of_volume`) now come after `Query is Empty!`, the
   batch size, the formatter's opening of each name and its database masking, and the XInclude
   error, in NCBI's order, and still before the prolog. A search that goes on reads the same files
   and writes the same bytes: the read is the same one, made later and before the first byte.
   deltablast's domain database builds its units at its own `read_at_formatter`, after its opening
   of each name again, also later than before.
3. Not in this change: a query over such a database. NCBI opens the first unit's RPS files before
   its setup reads OID 0, so without an `.aux` it writes the prolog and exits with status 3
   (`Cannot open RPS-BLAST auxiliary file`), where LOSAT still refuses the read before the prolog
   (exit status 1). That order is rpsblast's part of line RG item T8o (the read of OID 0 at the
   setup of the first batch that NCBI searches), which line WQA-LOG tracks as its own item.

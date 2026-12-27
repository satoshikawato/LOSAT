# NCBI BLAST+'s command in Run details of LOSAT Web

Run details show the command of a search twice: LOSAT's, and under it NCBI BLAST+'s, the same words without `losat`
(`commandWords` and `ncbiCommandWords`, [`web/app/src/domain/argv.ts`](../../../web/app/src/domain/argv.ts)). This folder holds
the check of both lines against the official NCBI BLAST+ 2.17.0 binaries.

- [`web/app/tests/unit/ncbi-command.test.ts`](../../../web/app/tests/unit/ncbi-command.test.ts) builds the commands of fixed
  searches of the six programs as the page does, pins them, and writes them for the script.
- [`check_commands.py`](check_commands.py) checks that every option that the page knows is an option of BLAST+, then runs both
  commands of each search twice: with the run's own output, and with `-outfmt 6`. Its first lines say what each status means.
- [`results.tsv`](results.tsv) is the result, with both commands of each row and the SHA-256 of each output.

What it shows

Run on 2026-12-24 with the official NCBI BLAST+ 2.17.0 and a release build of LOSAT from this branch (its SHA-256 is the
second line of `results.tsv`): 58 commands of 29 searches, 0 unexpected.

- Options: BLAST+ 2.17.0 has every option that the page knows (blastn 60, blastp 54, blastx 58, tblastn 56, tblastx 49,
  psiblast 62), so no option is left out of the NCBI command.
- 26 searches: BLAST+ accepts the command with the run's own output and writes the same files (the first file of results in
  files included), neither command writes over a file that it reads, and its `-outfmt 6` lines are LOSAT's byte for byte.
  Among them: names with a space and a quote, a compressed query (under its plain name), a compressed query whose plain name
  is the subject's or the value of a `-flag=value` word or of `-export_search_strategy ./x_1.fa` or
  `-export_search_strategy /proc/self/cwd/x_1.fa` (under a name of its own),
  a query and a subject that are two files of one name (the subject under a name of its own in both commands), a query named
  `results` with `-outfmt 13 -out results` (as given and compressed), a compressed query `results.gz` with a subject named
  `results` (one name for each file, the same in both commands), a query named as the first report, `results_1.json`, or
  `results_1.xml` with `-outfmt 014`,
  SAM output, results in files (`-outfmt 13 -out`), WindowMasker counts by file and by taxonomy ID, taxonomy ID lists, a
  database in a folder with a space on `BLASTDB`, a PSSM and an MSA.
- `tblastn -db_gencode 4` and `tblastx -db_gencode 5` with a local subject: BLAST+ accepts both commands and gives other lines.
  These are the approved differences of [PD-TLOSAN-LOCAL-GENCODE-32](../../product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md)
  (TBLASTN) and [PD-TBLASTX-LOCAL-SUBJECT-GENCODE](../../product_decisions/PD-TBLASTX-LOCAL-SUBJECT-GENCODE.md) (TBLASTX),
  which the run's difference line already names.
- `tblastn -db_gencode 32`: BLAST+ refuses it, as the page expects (below), and LOSAT searches.

What the page says beside the command, and why

- BLAST+ does not read compressed files, which LOSAT does: the command has the name of the decompressed file, and one sentence
  names the file to decompress and the name to decompress it to (`zstd -d Q.FA.ZST` does not know the suffix, `bunzip2 Q.FA.BZ2`
  writes `Q.FA.BZ2.out`). Where that name is another word of the command (`x.fa.gz` and `x.fa`), the file gets another one
  (`x_1.fa`): under one name, BLAST+ would search one of the two files twice. For the same reason, where the query and the
  subject are two files of one name (`x.fa` from two folders, with other sequences), the subject gets another name in both
  commands and the sentence says to copy it there; one file given twice keeps its name. Where a command writes a file of an
  input's name (`-outfmt 13 -out results` with a query named `results`, or `results_1.json`: BLAST+ 2.17.0 writes one report
  `results_<n>.json` for each query, `.xml` with `-outfmt 14`), the input gets another name in both commands: BLAST+ 2.17.0
  and LOSAT open `-out` first, and the query would then be empty or written over. A name is free where no word of either
  command has it, also as the last part of a word's path (`./x_1.fa`, `/proc/self/cwd/x_1.fa` and `C:\work\x_1.fa` are
  `x_1.fa`: the page does not know the user's folder, so any path may lead into it) and as Windows reads a name (`C:x_1.fa`,
  `x_1.fa.`, `x_1.fa ` and `x_1.fa::$DATA` are `x_1.fa` there), and no command writes it (the number
  of `-outfmt` read as BLAST+ reads it: `014` is 14). The names are chosen once for
  both commands: the sentence says to make the files of both, in one folder, and the check makes them so (each folder gets
  every file of the line, in its order).
- `tblastn -db_gencode 32` ([PD-TLOSAN-LOCAL-GENCODE-32](../../product_decisions/PD-TLOSAN-LOCAL-GENCODE-32.md)): BLAST+ ends
  with an argument error, so there is no command.
- `-window_masker_taxid <n>`: BLAST+ and LOSAT read `<n>/wmasker.obinary` in the folder of `WINDOW_MASKER_PATH`, or in the
  current folder where that is not set. Without the file BLAST+ ends with exit status 3 and `could not open`, so one sentence
  says where both commands look for it.

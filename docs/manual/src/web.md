<!-- description: LOSAT Web runs local BLAST searches, masking, makeblastdb, and archive formatting in your browser; all sequences and databases stay on your computer. -->

# LOSAT Web (Browser GUI)

LOSAT Web runs local sequence searches in your browser on LOSAT's WebAssembly engine (`losat`), following the NCBI Web BLAST layout (Graphic Summary and Descriptions on one page).

Open it at <https://losat.app>. [How LOSAT runs in a browser](how-browser.md) explains how it works.

## Key properties

- **Data stays on your machine.** Queries, subjects, local BLAST databases, file names, headers, alignments and results stay in the browser; local database folders are read in place without copying whole volumes into WebAssembly memory. Only when you ask, fetching a sequence by accession sends that accession to NCBI, EBI, UniProt or CNCB, and downloading WindowMasker counts sends the taxonomy ID to NCBI.
- **Same search engine.** Runs the `losat` npm package, the WebAssembly build of the command line's engine. It receives the same options and whole FASTA records (or local database folders and run files) as the command line, and writes `-outfmt` `0`, `6` and `7` together with any other format asked for (`5`, `8`-`18`, `20`). Pairwise (`-outfmt 0`) and tabular (`-outfmt 6`, `7`) reports use direct engine bytes. A run fails only if the run's own `-outfmt` (default `0`) is refused; another of `0`, `6` and `7` that is refused stays empty and shows its message. **Outputs** lists every program `-outfmt` under **Output format** (`17`/SAM for BLASTN only; `13` and `14` as one ZIP): a format the search did not write is made on **Download** from the search's BLAST archive by `blast_formatter`, with **Command:** showing both CLI steps (if the engine could not write the archive or result storage was full, those formats say why, and where the error is when the engine could not write it). After a `psiblast` `-phi_pattern` search, whose archive `blast_formatter` cannot read, only `0`, `6`, `7`, `11` and the search's own `-outfmt` download; for another format (except `8`, `9` and `12`, which `psiblast` does not write for such a search), run the search again with that `-outfmt`. **Columns**, **Delimiter** and **Tags** customize `6`, `7`, `10`, `17` and `20`; **Download All** lists the same formats.
- **GUI features vs. NCBI output.** Graphic Summary, Descriptions, and job queueing are LOSAT Web features outside NCBI's report formats. Each run shows the `losat` command line that repeats it.
- **NCBI BLAST+ command.** Under the `losat` command, **Run details** show the NCBI BLAST+ command for the same search: the same words without `losat`. BLAST+ does not read compressed files, so a compressed query or subject stands under the name to decompress it to, and a line says which file to decompress to which name. Where the query and the subject are two different files of one name, the subject stands under another name, and the line says to copy it there. With `-window_masker_taxid`, a line says where both commands read the WindowMasker counts. TBLASTN `-db_gencode 32` has no BLAST+ command: BLAST+ refuses that genetic code.
- **Notice for subject genetic codes.** **Run details** of a TBLASTN or TBLASTX search show one line when a local subject (FASTA, not a database) was searched with a genetic code other than 1 (`-db_gencode`), because LOSAT's result can differ from NCBI BLAST+ there ([local `-subject` genetic codes](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)), and for TBLASTN `-db_gencode 32` with a subject or a database, which BLAST+ refuses. [Differences from NCBI BLAST+](differences.md) lists other differences.

## What runs in LOSAT Web

- **Programs:** `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast` (via **PSI-BLAST** under BLASTP's Algorithm radios), plus `windowmasker` (`-mk_counts`, `-convert`, `-ustat`), **Masking** (`dustmasker`, `segmasker`, `convert2blastmask`), **makeblastdb**, and **Format Archive** (`blast_formatter`, `-archive`).
- **Masking (`dustmasker`, `segmasker`, `convert2blastmask`):** full CLI options for low-complexity masking of nucleotide (DustMasker) or protein (SegMasker) sequences and lowercase-FASTA masking (convert2blastmask) from pasted/file FASTA (`.gz`, `.bz2`, `.zst` inflated) or BLAST databases (`-infmt blastdb` under **Run directory** for DustMasker/SegMasker). `-outfmt maskinfo_asn1_bin` and `maskinfo_asn1_text` outputs offer **Use as -mask_data in makeblastdb** (makeblastdb reads masking information in ASN.1 only, as on the command line).
- **makeblastdb:** builds from pasted/file FASTA (`.gz`, `.bz2`, `.zst`), ASN.1, or BLAST databases (`-input_type`) with all `losat makeblastdb` options (`-mask_data`, `-taxid_map`, `-gi_mask`, `-conffile` under **Files of the run**). Downloads individual files or one `.tar`. **Use as Database (-db)** opens Search with that database (keeping the program if molecule types match—BLASTN/TBLASTN/TBLASTX for nucleotide, BLASTP/BLASTX/PSI-BLAST for protein—else switching to BLASTN/BLASTP); **Use as Repeats database (-filtering_db)** opens BLASTN Search with a nucleotide repeats database. WindowMasker `-ustat` outputs also offer **Use as -mask_data in makeblastdb**.
- **Format Archive (`blast_formatter`):** formats `-outfmt 11` archives (file, pasted ASN.1, **Session search**, or **Format archive…** beside **Download** on `-outfmt 11`) into `-outfmt` `0` (default)–`12`, `15`–`18` or `20` (SAM `@PG` `CL:` holds `losat blast_formatter` and its options). For an archive from a `-db` search of this session (**Session search** or **Format archive…**), Format Archive reads that search's database automatically (a `-db` run opened from a session file is not offered there: download its `-outfmt 11` and open that file); for an archive file or pasted ASN.1, open the `-db` files under **Run directory**. `-rid` is refused.
- **Queries:** FASTA (`-query`, up to 2.1 GB of text after decompression); `psiblast` `-in_msa` (`-msa_master_idx`, `-ignore_msa_master`) and `-in_pssm`; `tblastn` `-in_pssm`. LOSAT Web accepts a FASTA input of about 8 million short reads (150 nt) or 3.8 million proteins (350 aa) when the record names are short; fewer fit with longer names or on a computer with little memory. Even within 2.1 GB, a larger input can need more memory than the browser can give (for example, 9 million reads of 150 nt or 4.5 million proteins of 350 aa), and a search needs more memory than reading its input. Split such a query into smaller files. With a FASTA query, `psiblast` also takes a PHI pattern file (`-phi_pattern`, **PHI pattern** under **Task Selection**). Checkpoints (`-out_pssm`, `-out_ascii_pssm`, `-save_pssm_after_last_round`, `-save_each_pssm`) download from Results (**Outputs** and **Download All**) with the command line's bytes.
- **Subjects:** FASTA (`-subject`, up to 2.1 GB of text after decompression; **Make database** on a larger file makes a BLAST database of it to search) and local `-db` folders (multi-file fallback). **Make database** does the same for a single Subject input that needs more memory than the browser can give (see **Queries**), and puts the database into the form (`-db`); when such an input, or a larger file, is one of several Subject inputs, make it in Tools > makeblastdb and choose **Use as Database (-db)**. With a short query and up to 8 threads, one subject sequence in a FASTA input can be up to about 1.9 billion letters in BLASTN, 1.4 billion in TBLASTX and 1.3 billion in TBLASTN ([What LOSAT Web cannot do](how-browser.md#what-losat-web-cannot-do)). Auto-discovers `.nal`/`.pal`, `.nin`/`.pin` and multi-volume databases of the program's molecule type, reads `taxdb.*`, `taxonomy4blast.sqlite3` and [`makeblastdb -gi_mask`](programs/makeblastdb.md#gi-indexed-masks) masks from the database folder or a folder above it (`BLASTDB=dbs losat blastn …`), and groups `-db_soft_mask`/`-db_hard_mask` (mutually exclusive, by ID/name, for programs that support database masks), taxonomy filters (`-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, `-no_taxid_expansion`), and ID lists (`-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, plus `-ipglist`/`-negative_ipglist` on protein databases). Reloading clears browser folder handles and prompts to re-select.
- **Repeats filtering in BLASTN:** `-filtering_db`, `-window_masker_db`, and downloaded or browser-built `-window_masker_taxid` counts (`-subject` and `-db`); with `-no_taxid_expansion` on `-db`, guides WindowMasker to `-window_masker_db` and flags the NCBI incompatibility when `-window_masker_taxid` is also set.
- **Not available in LOSAT Web:** `-remote`, `-entrez_query`, `blast_formatter -rid`; `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `blastdbcmd`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`.

## Keeping searches and sessions

Results stay on the page only until the tab is closed or reloaded.

| To | Use | What it keeps | What it does not keep |
| :--- | :--- | :--- | :--- |
| Use the same options for other sequences | **Save settings**, **Load settings…** (open **Algorithm parameters**; beside **Restore default search parameters**) | Program, options (with a subrange, if set), threads | Sequences, **Job Title**, results; of a database or file, only its name |
| Change a search and run it again | **Edit Search** (in **Results**) | Puts the run's options, **Job Title** and sequences back into the form; asks first if sequences there were not searched | Databases and files no longer in the form: the page names them, choose them again |
| Keep or share finished searches | **Save session**, **Open session…** (beside the heading **Results**) | Every completed search: sequences, options, results | What is in the form but was not searched; searches that did not complete; results of **Tools**; databases; files that options name |
| Run a search saved with `-export_search_strategy` (LOSAT or NCBI BLAST+) | `-import_search_strategy` in **Additional options** | Options, query, and subject or database name | Results, the database itself |

- **Load settings…** replaces the program and all its options in the form; sequences stay. What it cannot set is listed under **Not applied**. Check the subrange when you load settings for another sequence.
- A session file opens on any computer, beside the runs already on the page, without searching again. It contains your sequences; keep that in mind when you share it.
- After a `-db` search, download the subject sequences you need before you close the tab: an opened run cannot give them. Of the output formats it has `0`, `6`, `7`, `11` and the search's own `-outfmt`; for another one, download `11` and format it with the database in Tools > **Format Archive**. It shows descriptions and alignments for 250 subjects per query only (or the number set by `-num_alignments` or `-max_target_seqs`); the others keep their scores. Keep the database; download one that you made on the page.
- To search an opened run again, **Edit Search** asks for its database, its repeats database (`-filtering_db`) and each file that its options name (PSSM, alignment, PHI pattern, ID or taxonomy list, WindowMasker counts, `-conffile`, search strategy). Keep these files.
- For a search strategy file (text form), choose its program, type `-import_search_strategy my.asn` (any name) in **Additional options**, choose the file in the row that appears, and leave Query and Subject empty. Most options set in the form are then not used; the results' warnings name them. If the file names a database, the form says which folder or files to choose. A database under another name, or one the file gives as a path such as `/data/nt`, is searched without the file's taxonomy lists and masks. The file does not hold the lists of `-seqidlist` and `-ipglist`, and LOSAT does not read its GI lists: choose these lists again in the form (they are used, though the warnings name them too). `psiblast` does not take these files ([What LOSAT refuses](refusals.md#all-five-search-programs)).
- To save the Descriptions table, check the subjects you want (or **select all**) in **Results**: no subject is checked at first, and **Download** opens its list only once a subject is checked. Press **Download** under the heading **Sequences producing significant alignments** and choose its last item, **Descriptions Table (CSV)** (the **Download** in **Alignments** does not have it). The file has one row for each checked subject of the query shown, without those that **Filter Results** hides, in the order in which the table is sorted, with the columns Description, Max Score, Total Score, Query Cover, E value, Per. Ident, Length and Subject ID; the page's **#** column is not in it. The description is the whole title, even where the page cuts it off. Where the page cannot show a subject's description, its cell in the file is empty, and the list **Not written** under the button names the subjects (the first 20 for each reason) and says why.

## Threads in the browser

Uses `losat-web-threads.wasm` under cross-origin isolation (`SharedArrayBuffer` enabled):

```text
Cross-Origin-Opener-Policy: same-origin
Cross-Origin-Embedder-Policy: require-corp
```

Otherwise (or if shared address space cannot be reserved), multi-threaded runs fall back to `losat-web-serial.wasm` and set `RuntimeInfo.fallbackReason` ([WebAssembly and Browser](libraries/webassembly.md#what-a-page-must-do)).

## Running LOSAT Web locally from the repository

No pre-built Web GUI bundle is shipped in v0.2.0. Build from a clone (Rust `1.92.0` with `wasm32-wasip1` and `wasm32-wasip1-threads`, Python `3.11+`, Node.js `22.18+`):

```bash
python3 web/adapter/tools/build_reactors.py --target-dir <build directory> --output-dir <modules directory>
cd web && npm ci
LOSAT_WEB_REACTORS=<modules directory> npm run build -w losat
npm run dev -w losat-web
```

`npm run build -w losat-web` outputs static files to `web/app/dist/` (`vite preview --port 4173` serves a local preview).

## See also

- [WebAssembly and Browser](libraries/webassembly.md) (`WasmEngine`), [Platforms and WebAssembly](platforms.md), [gbdraw](https://github.com/satoshikawato/gbdraw)

# LOSAT Web (Browser GUI)

LOSAT Web runs local sequence searches in your browser on LOSAT's WebAssembly engine (`losat`), following the NCBI Web BLAST layout (Graphic Summary and Descriptions on one page).

> **Status: Preview.** Outside the v0.2.0 CLI NCBI parity claim ([Web GUI boundary decision](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md)).

## Key properties

- **Data stays on your machine.** Queries, subjects, local BLAST databases, file names, headers, alignments and results stay in the browser; local database folders are read in place without copying whole volumes into WebAssembly memory.
- **Same search engine.** Runs the `losat` npm package, the WebAssembly build of the command line's engine. It receives the same options and whole FASTA records (or local database folders and run files) as the command line, and writes `-outfmt` `0`, `6` and `7` together with any other format asked for (`5`, `8`-`18`, `20`). Pairwise (`-outfmt 0`) and tabular (`-outfmt 6`, `7`) reports use direct engine bytes. **Outputs** lists every program `-outfmt` under **Output format** (`17`/SAM for BLASTN only; `13` and `14` as one ZIP): a format the search did not write is made on **Download** from the search's BLAST archive by `blast_formatter`, with **Command:** showing both CLI steps (if the engine could not write the archive or result storage was full, those formats say why, and where the error is when the engine could not write it). After a `psiblast` `-phi_pattern` search, whose archive `blast_formatter` cannot read, only `0`, `6`, `7`, `11` and the search's own `-outfmt` download; for another format (except `8`, `9` and `12`, which `psiblast` does not write for such a search), run the search again with that `-outfmt`. **Columns**, **Delimiter** and **Tags** customize `6`, `7`, `10`, `17` and `20`; **Download All** lists the same formats.
- **GUI features vs. NCBI output.** Graphic Summary, Descriptions, and job queueing are LOSAT Web features outside NCBI's report formats. Each run shows the `losat` command line that repeats it.
- **NCBI BLAST+ command.** Under the `losat` command, **Run details** show the NCBI BLAST+ command for the same search: the same words without `losat`. BLAST+ does not read compressed files, so a compressed query or subject stands under the name to decompress it to, and a line says which file to decompress to which name. Where the query and the subject are two different files of one name, the subject stands under another name, and the line says to copy it there. With `-window_masker_taxid`, a line says where both commands read the WindowMasker counts. TBLASTN `-db_gencode 32` has no BLAST+ command: BLAST+ refuses that genetic code.
- **Notice for subject genetic codes.** **Run details** of a TBLASTN or TBLASTX search show one line when a local subject (FASTA, not a database) was searched with a genetic code other than 1 (`-db_gencode`), because LOSAT's result can differ from NCBI BLAST+ there ([local `-subject` genetic codes](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)), and for TBLASTN `-db_gencode 32` with a subject or a database, which BLAST+ refuses. [Differences from NCBI BLAST+](differences.md) lists other differences.

## What runs in LOSAT Web

- **Programs:** `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast` (via **PSI-BLAST** under BLASTP's Algorithm radios), plus `windowmasker` (`-mk_counts`, `-convert`, `-ustat`), **Masking** (`dustmasker`, `segmasker`, `convert2blastmask`), **makeblastdb**, and **Format Archive** (`blast_formatter`, `-archive`).
- **Masking (`dustmasker`, `segmasker`, `convert2blastmask`):** full CLI options for low-complexity masking of nucleotide (DustMasker) or protein (SegMasker) sequences and lowercase-FASTA masking (convert2blastmask) from pasted/file FASTA (`.gz`, `.bz2`, `.zst` inflated) or BLAST databases (`-infmt blastdb` under **Run directory** for DustMasker/SegMasker). `-outfmt maskinfo_asn1_bin` and `maskinfo_asn1_text` outputs offer **Use as -mask_data in makeblastdb** (makeblastdb reads masking information in ASN.1 only, as on the command line).
- **makeblastdb:** builds from pasted/file FASTA (`.gz`, `.bz2`, `.zst`), ASN.1, or BLAST databases (`-input_type`) with all `losat makeblastdb` options (`-mask_data`, `-taxid_map`, `-gi_mask`, `-conffile` under **Files of the run**). Downloads individual files or one `.tar`. **Use as Database (-db)** opens Search with that database (keeping the program if molecule types match—BLASTN/TBLASTN/TBLASTX for nucleotide, BLASTP/BLASTX/PSI-BLAST for protein—else switching to BLASTN/BLASTP); **Use as Repeats database (-filtering_db)** opens BLASTN Search with a nucleotide repeats database. WindowMasker `-ustat` outputs also offer **Use as -mask_data in makeblastdb**.
- **Format Archive (`blast_formatter`):** formats `-outfmt 11` archives (file, pasted ASN.1, **Session search**, or **Format archive…** beside **Download** on `-outfmt 11`) into `-outfmt` `0` (default)–`12`, `15`–`18` or `20` (SAM `@PG` `CL:` holds `losat blast_formatter` and its options). For an archive from a `-db` search of this session (**Session search** or **Format archive…**), Format Archive reads that search's database automatically; for an archive file or pasted ASN.1, open the `-db` files under **Run directory**. `-rid` is refused.
- **Queries:** FASTA (`-query`, up to 2.1 GB of text after decompression); `psiblast` `-in_msa` (`-msa_master_idx`, `-ignore_msa_master`) and `-in_pssm`; `tblastn` `-in_pssm`. LOSAT Web accepts a FASTA input of about 8 million short reads (150 nt) or 3.8 million proteins (350 aa) when the record names are short; fewer fit with longer names or on a computer with little memory. Even within 2.1 GB, a larger input can need more memory than the browser can give (for example, 9 million reads of 150 nt or 4.5 million proteins of 350 aa), and a search needs more memory than reading its input. Split such a query into smaller files. With a FASTA query, `psiblast` also takes a PHI pattern file (`-phi_pattern`, **PHI pattern** under **Task Selection**). Checkpoints (`-out_pssm`, `-out_ascii_pssm`, `-save_pssm_after_last_round`, `-save_each_pssm`) download from Results (**Outputs** and **Download All**) with the command line's bytes.
- **Subjects:** FASTA (`-subject`, up to 2.1 GB of text after decompression; **Make database** on a larger file makes a BLAST database of it to search) and local `-db` folders (multi-file fallback). **Make database** does the same for a single Subject input that needs more memory than the browser can give (see **Queries**), and puts the database into the form (`-db`); when such an input, or a larger file, is one of several Subject inputs, make it in Tools > makeblastdb and choose **Use as Database (-db)**. Auto-discovers `.nal`/`.pal`, `.nin`/`.pin` and multi-volume databases of the program's molecule type, reads `taxdb.*`, `taxonomy4blast.sqlite3` and [`makeblastdb -gi_mask`](programs/makeblastdb.md#gi-indexed-masks) masks from the database folder or a folder above it (`BLASTDB=dbs losat blastn …`), and groups `-db_soft_mask`/`-db_hard_mask` (mutually exclusive, by ID/name, for programs that support database masks), taxonomy filters (`-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, `-no_taxid_expansion`), and ID lists (`-seqidlist`, `-negative_seqidlist`, `-gilist`, `-negative_gilist`, plus `-ipglist`/`-negative_ipglist` on protein databases). Reloading clears browser folder handles and prompts to re-select.
- **Repeats filtering in BLASTN:** `-filtering_db`, `-window_masker_db`, and downloaded or browser-built `-window_masker_taxid` counts (`-subject` and `-db`); with `-no_taxid_expansion` on `-db`, guides WindowMasker to `-window_masker_db` and flags the NCBI incompatibility when `-window_masker_taxid` is also set.
- **Not available in LOSAT Web:** `-remote`, `-entrez_query`, `blast_formatter -rid`; `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `blastdbcmd`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck`, `cleanup-blastdb-volumes.py`.

## Keeping searches and sessions

Runs stay in the browser only while the tab stays open; reloading or closing the tab clears them. Four controls let you reuse parameters, adjust a run, save a session across tabs or computers, or run a search strategy shared with the command line and NCBI BLAST+:

| Control | What it is for | What the file holds | What it does not hold |
| :--- | :--- | :--- | :--- |
| **Save settings** / **Load settings…** (under **Algorithm parameters**, beside **Restore default search parameters**) | Reuse a search setup on new sequences or in another browser | Program, task, options, and threads (one small file) | Sequences, FASTA file names, **Job Title**, results, or the contents of databases and option files |
| **Edit Search** (in **Results**) | Change options or inputs and run a search again | *(No file; fills the form from the run)* | Databases, lists, PSSMs, alignments, and other files the form no longer holds (named to choose again) |
| **Save session** / **Open session…** (on the **Results** heading line) | Keep or share completed searches and inspect results later without searching again | Completed searches: FASTA inputs, commands, run details, and stored outputs byte for byte | Databases, files named by options, outputs made later by `blast_formatter`, tool runs, and searches that did not complete |
| **`-import_search_strategy`** (in **Additional options**) | Run a saved text ASN.1 strategy from `-export_search_strategy` (LOSAT or NCBI BLAST+) | Program, options, query, and subject or database name | Results or database files (a named database must be opened locally) |

- **Save settings** and **Load settings…** keep FASTA sequences in the form and apply the file's options for that program; anything the form cannot apply (such as a file or database not currently open, or more threads than the browser offers) is listed under **Not applied**.
- **Edit Search** returns a search run's program, task, options, threads, **Job Title**, and FASTA sequences to the form (leaving any input box empty that a search strategy file supplied) and asks before replacing unsearched inputs or an unsearched search strategy file in the form. Databases, ID or taxonomy lists, PSSMs, alignments, PHI patterns, WindowMasker counts, `-conffile`, and search strategy files that the form no longer holds are named to be chosen again.
- **Save session** writes completed searches into one file (tool runs and incomplete searches are not saved); **Open session…** adds them to the runs already on the page, on any computer, without searching again, and brings back the stored outputs byte for byte. **Edit Search** works on opened runs too. Because databases are not in the file, an opened `-db` run keeps its stored outputs but cannot make other output formats or download subject sequences; keep the database's files (and download any database made on the page with **makeblastdb**). Files named by options (PSSM, alignment, PHI pattern, ID and taxonomy lists, search strategy, WindowMasker counts) are also left out and must be chosen again to run the search again.
- In `blastn`, `blastp`, `blastx`, `tblastn`, and `tblastx` (not `psiblast`; see [What LOSAT refuses](refusals.md#all-five-search-programs)), entering `-import_search_strategy <name>` in **Additional options** lets you choose a text ASN.1 file from `-export_search_strategy` (LOSAT or NCBI BLAST+). The search runs as it is, taking the file's program, options, query, and subject (or named database); any sequence or database chosen in the form is searched instead of the file's, and where the file names a database, open a database of exactly that name in the form to search it (using the file's lists and masks unless you set filters in the form).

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

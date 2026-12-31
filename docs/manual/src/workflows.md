<!-- description: Run practical LOSAT BLAST workflows for 16S megablast search, Swiss-Prot annotation, tblastx, PSI-BLAST, CDD domains, database masking, and existing tools. -->

# Common workflows

Recipes using NCBI BLAST+ 2.17.0 options. Output is identical at every `-num_threads`.

## Search reads against a reference (`blastn`)

Build a nucleotide database once (e.g., 16S rRNA) and search reads with default `megablast`:

```bash
losat makeblastdb -in 16s_all.fna -dbtype nucl -out 16s_db
losat blastn -query reads.fna -db 16s_db -evalue 1e-5 -max_target_seqs 5 -outfmt 6 -num_threads 16
```

`.gz`, `.bz2`, and `.zst` `-query`/`-subject` files decompress to a temporary file beside the input or in `TMPDIR` ([Environment variables](environment.md#temporary-files)). Pipe into `-query -` to avoid the temporary file. The WASI command (`losat.wasm`) has no temporary directory: it writes the file beside the input or stops with an error, so pipe there when the input's folder is read-only:

```bash
losat blastn -query reads.fna.gz -db 16s_db -outfmt 6 -num_threads 16
gzip -dc reads.fna.gz | losat blastn -query - -db 16s_db -outfmt 6 -num_threads 16
```

## Annotate against Swiss-Prot (`blastp`, `blastx`)

Download `swissprot` ([BLAST databases](databases.md#get-an-ncbi-database)), then search proteins (`blastp`) or six-frame translated contigs/transcripts (`blastx`):

```bash
losat blastp -query proteins.faa -db swissprot \
  -evalue 1e-5 -max_target_seqs 5 -num_threads 16 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore stitle"

losat blastx -query contigs.fna -db swissprot -evalue 1e-5 -outfmt 6 -num_threads 16
```

## Compare genomes with another genetic code (`tblastx`)

Compare six-frame translations using a non-standard code (e.g., code 4 for *Mycoplasma*):

```bash
losat tblastx -query query_genomes.fna -subject subject_genomes.fna \
  -query_gencode 4 -db_gencode 4 -outfmt 6 -num_threads 8
```

With `-subject`, `tblastx` and `tblastn` honor `-db_gencode`, whereas NCBI BLAST+ uses code 1 ([Differences](differences.md#a-local--subject-search-of-tblastx-and-tblastn-uses--db_gencode)).

## Iterative homolog search (`psiblast`)

Run up to three PSI-BLAST rounds (stopping early when a round finds no new sequence), save the final PSSM, and search a nucleotide database in six frames via `tblastn -in_pssm`:

```bash
losat psiblast -query seed.faa -db swissprot \
  -num_iterations 3 -evalue 0.001 -outfmt 6 -num_threads 8 \
  -save_pssm_after_last_round -out_pssm seed.asn -out_ascii_pssm seed_pssm.txt

losat makeblastdb -in genome.fna -dbtype nucl -out genome_db
losat tblastn -in_pssm seed.asn -db genome_db -evalue 1e-5 -outfmt 6 -num_threads 8
```

## Conserved domains (`rpsblast`, `rpstblastn`, `rpsbproc`)

Search proteins (`rpsblast`) or six-frame translations (`rpstblastn`) against NCBI's Conserved Domain Database `Cdd` ([rpsblast](programs/rpsblast.md) says where to download it). Write `-outfmt 11` archives (`rpsblast` or `rpstblastn`) for domain, site, and motif annotation via `losat rpsbproc` using the six CDD data files in `cdd_data` ([rpsbproc](programs/rpsbproc.md)):

```bash
losat rpsblast -query proteins.faa -db Cdd -evalue 0.01 -outfmt 6 -num_threads 8
losat rpstblastn -query contigs.fna -db Cdd -evalue 0.01 -outfmt 6 -num_threads 8

losat rpsblast -query proteins.faa -db Cdd -evalue 0.01 -outfmt 11 -out hits.asn
losat rpsbproc -i hits.asn -d cdd_data -t both -m rep -f -o domains.txt
```

## Mask low-complexity database regions

Embed `dustmasker` intervals with `makeblastdb -mask_data` and search with soft masking (`-db_soft_mask 11`, the DUST mask ID, blocks seed words while allowing extension; `losat blastdbcmd -db genome_db -info` lists mask IDs; [BLAST databases](databases.md#masks)):

```bash
losat dustmasker -in genome.fna -parse_seqids -outfmt maskinfo_asn1_bin -out genome_dust.asnb
losat makeblastdb -in genome.fna -dbtype nucl -mask_data genome_dust.asnb -parse_seqids -out genome_db
losat blastn -query query.fna -db genome_db -db_soft_mask 11 -outfmt 6
```

## Run existing tools on LOSAT (`--install-shims`)

Put LOSAT's shims first on `PATH` ([Coming from NCBI BLAST+](from-ncbi-blast.md) covers `-version` output and collision checks):

```bash
losat --install-shims ~/.local/share/losat-shims
export PATH="$HOME/.local/share/losat-shims:$PATH"
blastp -version
```

In LOSAT's benchmark, 21 complete runs of 14 published tools (ABRicate, AMRFinderPlus, Biopython, BUSCO, Easyfig, ECTyper, Kaptive, mlst, MOB-suite, OrthoFinder, Prokka, pyani ANIb, SISTR, ViPTreeGen) gave the same results as with NCBI BLAST+ 2.17.0, with dates, folder names, version lines and OrthoFinder's orthogroup numbers masked. Where BLAST+'s own output changes with its thread count, as in BUSCO and QIIME 2, LOSAT writes BLAST+'s 1-thread output ([Threads, speed and memory](performance.md#inside-published-tools)).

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

### Compare a pipeline on BLAST+ and LOSAT

To compare your own pipeline on both programs (final results, time and smallest memory limit), wrap it in a script that writes all outputs into the directory given as `$1`. The example below (`pipeline.sh`, executable) runs `blastp` and summarizes its hits; replace it with your own tool or script:

```bash
#!/bin/bash
set -euo pipefail
mkdir -p "$1"
blastp -query proteins.faa -db swissprot -evalue 1e-5 -num_threads 4 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore" > "$1/hits.tsv"
awk -F'\t' '!($1 in n) {best[$1] = $2 "\t" $3 "\t" $6; order[++k] = $1} {n[$1]++}
  END {for (i = 1; i <= k; i++) print order[i] "\t" n[order[i]] "\t" best[order[i]]}' \
  "$1/hits.tsv" > "$1/summary.tsv"
```

Run it once with BLAST+'s `bin` directory (`NCBI_BIN`) and once with LOSAT's shims (`SHIMS`, from `losat --install-shims DIR`), then compare the entire output directories and print wall time and peak memory:

```bash
NCBI_BIN=/path/to/ncbi-blast-2.17.0+/bin
SHIMS=$HOME/.local/share/losat-shims
for arm in ncbi losat; do
  [ $arm = ncbi ] && bin=$NCBI_BIN || bin=$SHIMS
  PATH="$bin:$PATH" blastp -version | head -1
  PATH="$bin:$PATH" /usr/bin/time -v -o $arm.time ./pipeline.sh $arm; echo "$arm: exit $?"
done
diff -r ncbi losat && echo "same results"
grep -E "Elapsed|Maximum resident" ncbi.time losat.time
```

The first line of each run names the program: LOSAT's contains `LOSAT`. `diff -r` checks the final results (`summary.tsv`), not only the BLAST table; mask or ignore dates, version lines and output paths if your tool writes them. `/usr/bin/time -v` reports the largest single process (`Maximum resident set size`), not the sum of all processes in the pipeline.

To find the smallest memory limit of the whole pipeline, you need Linux with systemd and cgroup v2. First print `memory.max` from inside a scope. It must print `1073741824`. Where memory is still under cgroup v1, as in WSL 2 before version 2.5.1, this command fails and `systemd-run` accepts the option without setting a limit:

```bash
systemd-run --user --scope -q -p MemoryMax=1G -p MemorySwapMax=0 \
  sh -c 'cat "/sys/fs/cgroup$(cut -d: -f3- /proc/self/cgroup)/memory.max"'
```

Then step down through limits (adjust the list and the `timeout` cap to your pipeline):

```bash
for arm in ncbi losat; do
  [ $arm = ncbi ] && bin=$NCBI_BIN || bin=$SHIMS
  for mib in 1024 512 256 128 64 32; do
    PATH="$bin:$PATH" systemd-run --user --scope -q -p MemoryMax=${mib}M -p MemorySwapMax=0 \
      timeout 5m ./pipeline.sh $arm.$mib; rc=$?
    [ $rc = 0 ] && diff -rq ncbi $arm.$mib && echo "$arm $mib MiB: finished, same results" \
      || echo "$arm $mib MiB: failed (exit $rc)"
  done
done
```

Each line shows whether the run exited `0` with the same output as the unlimited BLAST+ run. Both checks are needed because some tools continue and exit `0` with different results after one of their processes is killed; keep `timeout` in place because a run near its memory limit can slow down without end.

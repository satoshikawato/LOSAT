# LOSAT

**LOSAT** is a fast, independent Rust reimplementation of the local search programs and database tools of NCBI BLAST+ 2.17.0, and `rpsbproc`, in one standalone executable. It writes the same output as NCBI BLAST+ 2.17.0 on the release test set, apart from [documented differences](https://satoshikawato.github.io/LOSAT/differences.html) such as the version line and `LOSAT` error prefixes—usually in less time and with less memory ([benchmarks and exceptions](https://satoshikawato.github.io/LOSAT/performance.html)).

LOSAT is not affiliated with or endorsed by NCBI, and the BLAST+ developers have not reviewed it.

## What this package installs

This package puts one command, `losat` (`losat.exe` on Windows), in your environment's `bin` folder (`Scripts` on Windows). It is the same executable as in the [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases) archive of the same version. That single binary provides the search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`), database and masking tools (`makeblastdb`, `blastdbcmd`, and others), `blast_formatter`, and `rpsbproc`.

It needs no NCBI BLAST+ installation and has no Python dependencies. There is no Python module to import: for an in-process Python library, use [`pylosat`](https://pypi.org/project/pylosat/).

## A first search

Run a program as `losat <program> [options]` (for example, `losat blastn -help` lists `blastn`'s options):

```bash
# Search one FASTA file against another directly
losat blastn -query query.fna -subject subject.fna -outfmt 6

# Build a BLAST database and search it
losat makeblastdb -in subject.faa -dbtype prot -out subject_db
losat blastp -query query.faa -db subject_db -evalue 1e-5 -outfmt 6 -num_threads 4
```

Search programs accept `-query -` for standard input; both search programs and `makeblastdb` read `.gz`, `.bz2`, and `.zst` FASTA files directly. Search results are identical at every `-num_threads`, `-subject` searches use all requested threads, and databases are interchangeable with NCBI BLAST+.

## NCBI program names

To run existing pipelines without changing their commands, create `blastn`, `blastp`, `makeblastdb`, and the other NCBI program names next to `losat` in the same environment:

```bash
losat --install-shims
```

If you installed the package with `pipx` or `uv tool`, the folder next to `losat` is the tool's own environment and is not on `PATH`; pass a folder that is on your `PATH` instead (`losat --install-shims DIR`). If the target folder already holds NCBI's programs (or other non-LOSAT files) under those names, `losat --install-shims` prints the conflicting paths, changes nothing, and exits with status `1`; you can pass a separate folder (`losat --install-shims DIR`) and place it ahead of NCBI BLAST+ on `PATH`.

On Windows, the names are hard links to `losat.exe` or copies of it, so run `losat --install-shims` again after each upgrade of the package (with the same `DIR` if you used one); on Linux and macOS the names are symbolic links and follow the new version. Uninstalling the package leaves these names behind; delete them by hand. See [Coming from NCBI BLAST+](https://satoshikawato.github.io/LOSAT/from-ncbi-blast.html#install-ncbi-names-losat---install-shims) for details.

## System requirements

The wheels carry the executables from the GitHub release archives:

| Platform | Requirements |
|:---|:---|
| Linux (`x86_64`, `aarch64`) | glibc 2.17 or later (version 0.2.0: glibc 2.34 or later and `libgcc_s.so.1`) |
| macOS (`arm64`, `x86_64`) | macOS 11.0 or later (Apple silicon), 10.12 or later (Intel) |
| Windows (`x64`) | Windows 10 or Windows Server 2016, or later (version 0.2.0 also needs the [Microsoft Visual C++ Redistributable, x64](https://aka.ms/vc14/vc_redist.x64.exe)) |

Wheels work with any Python 3 and a `pip` that knows these platforms (`pip` 20.3 or later). There is no source distribution: on a Linux system that is too old for the wheel, use [Bioconda](https://anaconda.org/bioconda/losat) (glibc 2.17 or later); on other platforms, use `cargo install --locked losat` (see [Installation](https://satoshikawato.github.io/LOSAT/installation.html)).

## Links

- [User manual](https://satoshikawato.github.io/LOSAT/)
- [Source](https://github.com/satoshikawato/LOSAT) and [issues](https://github.com/satoshikawato/LOSAT/issues)
- [LOSAT in the browser](https://losat.app)
- [Differences from NCBI BLAST+](https://satoshikawato.github.io/LOSAT/differences.html)

## License

NCBI's BLAST+ code is in the US public domain. LOSAT's own work is under the MIT License; the third-party notices are in the package.

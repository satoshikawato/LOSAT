# Platforms and WebAssembly

LOSAT runs natively on five platforms, as two WebAssembly (WASI) modules, and as a browser GUI.

## Status at a glance

| Platform | File | Status in v0.2.0 |
|:---|:---|:---|
| Linux x86_64 | `LOSAT-0.2.0-x86_64-unknown-linux-gnu.tar.gz` | Supported (matches NCBI BLAST+ 2.17.0 on the release test set, apart from LOSAT's version line) |
| Linux aarch64 | `LOSAT-0.2.0-aarch64-unknown-linux-gnu.tar.gz` | Supported |
| Windows x86_64 | `LOSAT-0.2.0-x86_64-pc-windows-msvc.zip` | Supported |
| macOS arm64 | `LOSAT-0.2.0-aarch64-apple-darwin.tar.gz` | Supported |
| macOS x86_64 | `LOSAT-0.2.0-x86_64-apple-darwin.tar.gz` | Supported |
| WASI serial (`wasm32-wasip1`) | `LOSAT-0.2.0-wasm32-wasip1.tar.gz` | Supported (matches Linux x86_64 bytes on the release test set) |
| WASI threads (`wasm32-wasip1-threads`) | `LOSAT-0.2.0-wasm32-wasip1-threads.tar.gz` | Supported (tested in CI; outside the release's NCBI parity claim) |
| Web GUI (browser) | not a release file | Preview (outside the release's NCBI parity claim) |

On Linux aarch64, Windows and macOS, 43 cases were checked against platform-local NCBI BLAST+ on Linux aarch64; remaining cases match Linux x86_64 bytes.

## Native platforms

Download your archive from GitHub Releases ([Installation](installation.md)).

### Linux

Built for glibc with no extra dependencies; see [Threads, speed and memory](performance.md) for `-num_threads`.

### macOS

Cross-platform `exp`, `log`, `log10` and `pow` match Linux x86_64 full-precision E-values (`-outfmt 8` and `11`; [decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PLATFORM-LIBM.md)). Binaries are unsigned and unnotarized ([Troubleshooting](troubleshooting.md#macos-blocks-the-downloaded-program)).

### Windows

`.zip` archive with `losat.exe`. `makeblastdb` uses local time like Windows NCBI BLAST+, `losat --install-shims` copies `losat.exe` instead of linking, and `BLASTDB` uses `;`.

### Output differences between platforms

NCBI's Windows, macOS and Linux aarch64 builds can differ slightly from Linux x86_64; LOSAT checks every platform against Linux x86_64 bytes ([decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-NCBI-PLATFORM-VARIANCE.md)).

## WASI: `losat.wasm`

Both WASI archives unpack a WASI preview 1 command module named `losat.wasm`. Pass the program name first (`blastn -query ...`, not `losat blastn -query ...`).

| Module | Threads | Host requirements |
|:---|:---|:---|
| `wasm32-wasip1` (serial) | 1 | WASI preview 1 |
| `wasm32-wasip1-threads` | `-num_threads` | WASI preview 1, shared memory, `wasi` thread-spawn |

### What a WASI host must pass

- **Files:** preopen read/write folders (release tests preopen `/`).
- **Working directory:** `PWD` (default `/`), for relative paths and `makeblastdb`'s `New DB name:`.
- **Time zone:** `TZ` or `/etc/localtime` and `/usr/share/zoneinfo` (else `makeblastdb` uses UTC).
- **Temporary files:** writable input folder for `.gz`, `.bz2` or `.zst` inputs (or pipe to `-query -`), and writable working folder for non-regular queries in `blastx`/`rpstblastn` `-outfmt 5`, `13`–`16` ([Environment variables](environment.md#temporary-files)).
- **Memory:** unsigned 32-bit WASI pointers and lengths past 2 GiB (plain `node:wasi` rejects signed values >= 2 GiB).

### Run with Node.js

The Node.js 24+ runners in `LOSAT/tests` pass `PWD`, `TZ`, `/`, unsigned 32-bit pointers and shared memory. Keep both `losat.wasm` files under separate names or folders:

```bash
git clone https://github.com/satoshikawato/LOSAT.git
node LOSAT/tests/run_losat_wasi.js losat.wasm blastn -query query.fna -subject subject.fna -outfmt 6
node LOSAT/tests/run_losat_wasi_threads.js losat-threads.wasm blastn -query query.fna -subject subject.fna -num_threads 4 -outfmt 6
```

Node's experimental-WASI warning does not affect output. Where NCBI BLAST+ aborts (e.g. failed tabular write), WASI traps; the Node runners exit with abort status 134, while other hosts report traps in their own format.

### Other WASI hosts

Any WASI preview 1 host passing preopened files and `PWD` can run the serial module (only Node.js is tested); the threaded module requires shared memory and WASI threads.

### A Node.js difference with `..`

`node:wasi` resolves `..` lexically before opening files, so `makeblastdb -out gone/../db` and `-query gone/../q.fa` succeed when `gone` is missing, whereas native Linux `losat` and NCBI BLAST+ error.

## Web GUI (Preview)

[LOSAT Web (Browser GUI)](web.md) (`web/app`) runs searches locally in the browser without network uploads, reading local BLAST databases in place and refusing remote NCBI options. Status is **Preview**, outside release files and the release's NCBI parity claim ([boundary decision](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md)). Runs show **Supported** when program, task, options and output formats were fixture-tested in the browser runtime (reflecting build and options, not a live check of your inputs against NCBI), else **Not yet supported**. The same engine powers browser [gbdraw](https://github.com/satoshikawato/gbdraw).

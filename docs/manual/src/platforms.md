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
| WASI serial (`wasm32-wasip1`) | `LOSAT-0.2.0-wasm32-wasip1.tar.gz` | Supported (matches NCBI BLAST+ 2.17.0 on the release test set, apart from LOSAT's version line; the same bytes as Linux x86_64) |
| WASI threads (`wasm32-wasip1-threads`) | `LOSAT-0.2.0-wasm32-wasip1-threads.tar.gz` | Supported (tested in CI; outside the release's NCBI parity claim) |
| Web GUI (browser) | not a release file | Preview (outside the release's NCBI parity claim) |

On Linux aarch64, 43 cases were compared with NCBI BLAST+ on that platform, and every other case gives the same bytes as Linux x86_64. Windows and macOS are Supported on the same terms.

## Native platforms

Download your archive from GitHub Releases ([Installation](installation.md)).

### Linux

The v0.2.1 release archives need glibc 2.17 or later and do not need `libgcc_s.so.1`; v0.2.0 needs glibc 2.34 or later and `libgcc_s.so.1` ([System requirements](installation.md#system-requirements)). For older glibc or Alpine Linux, see [Troubleshooting](troubleshooting.md#losat-does-not-start). See [Threads, speed and memory](performance.md) for `-num_threads`.

### macOS

LOSAT computes `exp`, `log`, `log10` and `pow` on its cross-platform path and writes the same full-precision E-values (`-outfmt 8` and `11`) as Linux x86_64 on the release test set ([retired decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-PLATFORM-LIBM.md)). Binaries are unsigned and unnotarized ([Troubleshooting](troubleshooting.md#macos-blocks-the-downloaded-program)).

### Windows

The v0.2.1 `.zip` archive with `losat.exe` needs Windows 10 or Windows Server 2016, or later, and no other software ([System requirements](installation.md#system-requirements)); v0.2.0 also needs `VCRUNTIME140.dll` ([Troubleshooting](troubleshooting.md#windows-missing-vcruntime140dll)). `makeblastdb` uses local time like Windows NCBI BLAST+, `losat --install-shims` makes hard links to `losat.exe` (v0.2.0: copies), and `BLASTDB` uses `;`.

### Output differences between platforms

NCBI's Windows, macOS and Linux aarch64 builds can differ slightly from Linux x86_64; LOSAT checks every platform against Linux x86_64 bytes ([decision record](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-NCBI-PLATFORM-VARIANCE.md)).

## WASI: `losat.wasm`

Both WASI archives unpack a WASI preview 1 command module named `losat.wasm`. Pass the program name first (`blastn -query ...`, not `losat blastn -query ...`). It runs the same programs as the native `losat`, with the same arguments.

| Module | Threads | Host requirements |
|:---|:---|:---|
| `wasm32-wasip1` (serial) | 1 | WASI preview 1 |
| `wasm32-wasip1-threads` | `-num_threads` | WASI preview 1, shared memory, `wasi` thread-spawn |

### What a WASI host must pass

- **Files:** preopen read/write folders (release tests preopen `/`, so absolute and relative names work as natively).
- **Working directory:** `PWD` (default `/`), for relative paths and `makeblastdb`'s `New DB name:`.
- **Time zone:** `TZ` or `/etc/localtime` and `/usr/share/zoneinfo` (else `makeblastdb` uses UTC).
- **Temporary files:** writable input folder for `.gz`, `.bz2` or `.zst` inputs (or pipe to `-query -`), and writable working folder for non-regular queries in `blastx`/`rpstblastn` `-outfmt 5`, `13`–`16` ([Environment variables](environment.md#temporary-files)).
- **Memory:** unsigned 32-bit WASI pointers and lengths past 2 GiB (`node:wasi` refuses the signed values that the plain WebAssembly interface gives at 2 GiB and above).

### Run with Node.js

The Node.js 24+ runners in `LOSAT/tests` pass the environment (with `TZ`), set `PWD` to the current folder, preopen `/`, and pass unsigned 32-bit pointers and shared memory. Keep both `losat.wasm` files under separate names or folders:

```bash
git clone https://github.com/satoshikawato/LOSAT.git
node LOSAT/tests/run_losat_wasi.js losat.wasm blastn -query query.fna -subject subject.fna -outfmt 6
node LOSAT/tests/run_losat_wasi_threads.js losat-threads.wasm blastn -query query.fna -subject subject.fna -num_threads 4 -outfmt 6
```

Node's experimental-WASI warning does not affect output. Where NCBI BLAST+ aborts (e.g. failed tabular write), WASI traps; the Node runners end with the abort signal (exit status 134 in a shell) after the module's own messages; other hosts report traps in their own way.

### Other WASI hosts

Any WASI preview 1 host passing preopened files and `PWD` can run the serial module (only Node.js is tested); the threaded module requires shared memory and WASI threads; use the Node.js runner unless your host documents that support.

### A Node.js difference with `..`

`node:wasi` resolves `..` lexically before opening files, so `makeblastdb -out gone/../db` and `-query gone/../q.fa` succeed when `gone` is missing, whereas native Linux `losat` and NCBI BLAST+ error.

## Web GUI (Preview)

[LOSAT Web (Browser GUI)](web.md) (`web/app`) runs searches locally in the browser without uploading sequences, reading local BLAST databases in place and refusing remote NCBI options; only when you ask, fetching a sequence by accession sends that accession to NCBI, EBI, UniProt or CNCB, and downloading WindowMasker counts sends the taxonomy ID to NCBI. Status is **Preview**, outside release files and the release's NCBI parity claim ([boundary decision](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/product_decisions/PD-LOSAT-WEB-APP-BOUNDARY.md)). The same engine powers browser [gbdraw](https://github.com/satoshikawato/gbdraw).

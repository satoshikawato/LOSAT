<!-- description: Run LOSAT BLAST in WebAssembly via WASI losat.wasm in Node.js or the repository-built browser package (not on npm), with cross-origin setup for threads. -->

# WebAssembly and Browser

LOSAT builds two WebAssembly forms from the native `losat` source:

1. **WASI command modules (`losat.wasm`):** Serial (`wasm32-wasip1`) and threaded (`wasm32-wasip1-threads`) CLI modules for WASI runtimes such as Node.js, on [GitHub Releases](https://github.com/satoshikawato/LOSAT/releases).
2. **Browser npm package `losat`:** Runs `blastn`, `blastp`, `blastx`, `psiblast`, `tblastn`, and `tblastx` locally in the browser (sequences stay on the user's machine); powers LOSAT Web, while browser [gbdraw](https://github.com/satoshikawato/gbdraw) uses the same WebAssembly engine.

## WASI command modules (`losat.wasm`)

Modules take native `losat` arguments; the `LOSAT/tests` Node.js runners pass host files, working directory, time zone, and memory past 2 GiB:

```bash
# serial module
node LOSAT/tests/run_losat_wasi.js losat.wasm blastn -query query.fna -subject subject.fna -outfmt 6

# threaded module
node LOSAT/tests/run_losat_wasi_threads.js losat-threads.wasm blastn -query query.fna -subject subject.fna -num_threads 4 -outfmt 6
```

See [Platforms and WebAssembly](../platforms.md#wasi-losatwasm) (what a WASI host must pass, WASI limits such as compressed inputs, other hosts) and [Threads, speed and memory](../performance.md#webassembly) (speed vs native).

## The npm package `losat`

Bundles a TypeScript host with `reactors/losat-web-serial.wasm.gzip` (1 thread; any page and Node.js) and `reactors/losat-web-threads.wasm.gzip` (multi-threaded), the two engine modules compressed with gzip.

Searches take CLI `argv` and FASTA sequences (or `-in_pssm`/`-in_msa` files in the run directory; a `-phi_pattern` file, used with a FASTA query, goes there too), writing byte-for-byte CLI `-outfmt 0`, `6`, and `7`, any requested CLI `-outfmt` (`1` to `5`, `8` to `18`, `20`, or custom-field `6`/`7`), and an HSP record per hit. For `-db` and BLASTN `-filtering_db`, the WebAssembly engine, the npm package, and LOSAT Web read local BLAST databases in place from `EngineRunRequest.files` (`files`); `-remote` and `-entrez_query` are refused.

`engine.runTool(argv, options)` runs `windowmasker`, `blast_formatter`, `makeblastdb`, `dustmasker`, `segmasker`, `convert2blastmask`, and `blastdbcmd` on `options.directory`, returning exit status, stdout, stderr, and written files (`makeblastdb` outputs remain in the run directory, dated in the browser's time zone).

### Getting the package

Not published on npm; build from the repository (Node.js 22.18 or later, Python 3.11 or later, Rust 1.92 with `wasm32-wasip1` and `wasm32-wasip1-threads`):

1. `python3 web/adapter/tools/build_reactors.py --target-dir <build directory> --output-dir <modules directory>`
2. `npm ci` in `web/`
3. `LOSAT_WEB_REACTORS=<modules directory> npm run build` in `web/packages/losat` (writes `dist/`; `npm pack` creates an installable archive)

### What a page must do

- **Serve the files as stored:** The host decompresses each file as it arrives (`DecompressionStream`: Chrome and Edge 80, Firefox 113, Safari 16.4 or later; a search in LOSAT Web needs, by MDN's data, at least Chrome and Edge 97, Firefox 114, Safari 16.4; these minimum versions were not tried) and checks the module's SHA-256 before running it. Any `Content-Type` works; send no `Content-Encoding`.
- **Isolate for threads:** `losat-web-threads.wasm` needs `SharedArrayBuffer`, requiring cross-origin isolation headers on the page and scripts:

  ```text
  Cross-Origin-Opener-Policy: same-origin
  Cross-Origin-Embedder-Policy: require-corp
  ```

  On a page that is not isolated, a search that asks for more than one thread runs on `losat-web-serial.wasm` with one thread, and `RuntimeInfo.fallbackReason` says why.
- **Drop discarded outputs:** Failed outputs emit a stream 9 signal (`RunOutputReceiver` `onDiscard` callback); drop prior chunks of that output to preserve CLI byte parity.

See the package [README](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/web/packages/losat/README.md) (`WasmEngine` startup, output streaming, memory reservation, direct serial calls) and the [ABI v2 specification](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/docs/web/abi_v2.md).

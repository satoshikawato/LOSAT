# LOSAT Web: the browsers and systems it was tested on

Every browser test of LOSAT Web, with the real search engine, ran on 2026-12-21 on the combinations below:
[run 50736454353](https://github.com/satoshikawato/LOSAT/actions/runs/50736454353) of `.github/workflows/web.yml`, commit
`91fcfa69de`, on GitHub's hosted runners. No test failed, and none was repeated.

| system | processor | browser | version | tests passed | tests skipped |
|---|---|---|---|---:|---:|
| Windows Server 2025 (10.0.26100) | x64 (AMD, Intel) | Chromium | 159.0.8154.6 | 456 | 38 |
| | | Microsoft Edge | 159.0.4402.55 | 456 | 38 |
| | | Firefox | 159.0 | 442 | 52 |
| macOS 15.8.3 | arm64 (Apple silicon) | WebKit | 27.2 | 430 | 64 |
| | | Chromium | 159.0.8154.6 | 456 | 38 |
| Ubuntu 24.04 | x64 | Chromium | 159.0.8154.6 | 457 | 37 |
| | | Firefox | 159.0 | 442 | 52 |
| | | WebKit | 27.2 | 430 | 64 |

Edge is the one installed on the Windows runner. Chromium, Firefox and WebKit are the builds that Playwright 1.65.1 downloads.
Playwright's WebKit is not Safari.

## What the run showed in each row

- Searches through the page gave the bytes of the `losat` command, built from the same commit for the same system, at 1 to 32
  threads; so did searches whose engine memory was above 2 GiB.
- In a normal window (a profile on disk), a search asked to use 3 or 4 threads ran on them, and its results were kept on disk.
- In a private window of Firefox and WebKit, and where the browser refuses storage to the site, results were kept in memory, and the
  page said so. In a private window of Chromium and Edge the page used the site's storage as in a normal window; Chromium holds that
  storage in memory, so large results fill memory there (Edge was not probed).
- The page fits its window from 320 to 1280 px wide.

Skipped tests are measurements and screen pictures that run only on request, tests for a build without the engine, and tests that need
another browser's or system's tools. Another 12 are skipped in WebKit: they need results on disk, and the windows that Playwright's
WebKit opens for most tests keep them in memory.

## Not tested

- Safari itself, and any iPhone or iPad.
- On Windows and macOS: the small examples, offline use, the self-test ("Test this browser") and "Getting started", which came after
  the commit of the run.
- Any real phone or tablet: the phone sizes and touches in the tests are made by a desktop browser.
- Windows 10 and 11, Windows on Arm, Macs with an Intel processor, and other versions of macOS and Linux.
- Older browser versions.
- The largest inputs that each combination can search: this page gives no sizes.

## What a browser must have

The lowest versions that have what the code needs, from MDN's browser compatibility data (`@mdn/browser-compat-data` 8.1.14,
2026-12-17). An older version lacks the feature named; the versions themselves were not tried.

| for | Chrome, Edge | Firefox | Safari | feature that sets the version |
|---|---|---|---|---|
| any search | 97 | 114 | 16.4 | Chrome, Edge: `'wasm-unsafe-eval'` in the Content-Security-Policy; Firefox: module workers; Safari: `DecompressionStream`, WebAssembly SIMD |
| a search on several threads | 97 | 145 | 16.4 | `Atomics.waitAsync` (Chrome, Edge: from 90) |
| results on disk | 108 | 114 | 16.4 | `FileSystemSyncAccessHandle` with synchronous methods (Firefox: from 111) |
| sequences by accession, the larger example sets, the download of WindowMasker counts, offline use | 100 | 114 | 16.4 | `AbortSignal.throwIfAborted` (Firefox: from 97; Safari: from 15.4) |
| the form's layout | 117 | 121 | 16.4 | CSS `subgrid` (Chrome, Edge), `:has()` (Firefox) |

Without the features for several threads a search runs on one thread, and Run details gives the reason. Without those for results on
disk, results are kept in memory, at most 512 MB in a tab, and the page says so.

## Running it again

`gh workflow run web.yml --ref <branch> -f platforms=true` starts the same tests on all three systems. Each `platforms` job uploads
`results.json`, which has every test's result and, in the annotation `environment`, the browser's version, the system's kernel
version and architecture, and the number of processors; the Linux jobs (`browser-engine`) print them in their logs. The system names and
processor makes of the table (macOS 15.8.3, AMD, Intel) are from the jobs' logs. Write the tables again from such a run, and name the run and its commit.

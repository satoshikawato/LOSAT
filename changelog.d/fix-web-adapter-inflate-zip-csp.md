- LOSAT Web security hardening: `losat-web-adapter` explicitly caps streamed Zstandard frame
  windows at 128 MiB (`ZSTD_MAX_WINDOW_SIZE`, window log 27) before handing frame headers to the
  decoder so crafted multi-GiB `.zst` headers fail cleanly with the standard error sentence instead
  of attempting an unbounded linear-memory allocation; `web/adapter/src/zip.rs` keeps `ZipStream`
  crate-private (and `zip` private on `wasm32`) and bounds-checks end-of-central-directory and
  ZIP64 locator offsets (`try_read`, `try_read_with_comments`) so buffers shorter than 22 bytes
  return `InvalidData` without subtraction underflow; `web/app/eslint.config.js` enables
  `vue/no-v-html` as an error across Vue templates; and `web/app/public/_headers` adds
  `form-action 'none'` to `Content-Security-Policy` alongside
  `Permissions-Policy: camera=(), microphone=(), geolocation=(), payment=(), usb=()`.

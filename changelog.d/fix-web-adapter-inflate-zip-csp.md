- LOSAT Web security hardening: `web/adapter/src/zip.rs` keeps `ZipStream` crate-private (and `zip`
  private on `wasm32`), drops unused `ZipStream::into_inner`, and bounds-checks
  end-of-central-directory and ZIP64 locator offsets (`try_read`, `try_read_with_comments`) so
  buffers shorter than 22 bytes or truncated archives return `InvalidData` without subtraction
  underflow; `web/adapter/tests/inflate.rs` adds regression coverage confirming that `.zst`
  inflation enforces the engine's 128 MiB (`ruzstd` default, window log 27) frame window limit with
  the command line's error sentence before allocating decoder scratch buffers;
  `web/app/eslint.config.js` enables `vue/no-v-html` as an error across Vue templates; and
  `web/app/public/_headers` adds `form-action 'none'` to `Content-Security-Policy` alongside
  `Permissions-Policy: camera=(), microphone=(), geolocation=(), payment=(), usb=()`.

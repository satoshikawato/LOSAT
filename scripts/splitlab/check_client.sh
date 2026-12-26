#!/bin/bash
# Same calls. Preserve the byte message returned by the API instead of
# formatting an anyhow::Error at the Rust program boundary.
set -eu
mkdir -p LOSAT/examples bin
sed -e 's/^fn main() -> anyhow::Result<()>/fn invoke() -> anyhow::Result<()>/' scripts/splitlab/driver.rs > LOSAT/examples/check_driver.rs
cat >> LOSAT/examples/check_driver.rs <<'RS'

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-230
fn main() -> std::process::ExitCode {
    if let Err(error) = invoke() {
        let mut stderr = std::io::stderr();
        if let Some(api) = error.downcast_ref::<losat::api::Error>() {
            let message = api.message();
            stderr.write_all(message).unwrap();
            if !message.ends_with(b"\n") {
                stderr.write_all(b"\n").unwrap();
            }
        } else {
            writeln!(stderr, "{error}").unwrap();
        }
        return std::process::ExitCode::FAILURE;
    }
    std::process::ExitCode::SUCCESS
}
RS
cd LOSAT
cargo build --release --locked --example check_driver
cp target/release/examples/check_driver ../bin/"$1"-api

- Packaging: `cargo install --locked losat` no longer warns that the lockfile holds a yanked
  package. The lockfiles take serde_core and serde_derive 1.0.230 in place of 1.0.229, which
  crates.io has yanked; neither crate is built into LOSAT (they are optional dependencies of jiff
  that LOSAT does not turn on), so the programs do not change.

//! The bodies of the tests that the programs' output format files share. A file `outfmt<N>_<program>.rs`
//! keeps its own `#[test]` functions; each gives the body here its program, files and expected texts.

pub mod archive;
pub mod xml;
pub mod xml2_json;

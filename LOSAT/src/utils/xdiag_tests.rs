use super::*;
use crate::utils::xswitch::{GRADUATED, STRICT_SET};

#[test]
fn the_names_are_distinct_sorted_and_outside_the_switches() {
    assert!(NAMES.windows(2).all(|pair| pair[0] < pair[1]));
    for name in NAMES {
        assert!(
            name.starts_with("LOSAT_") || name.starts_with("BLEMIR_"),
            "{name}"
        );
        assert!(!STRICT_SET.contains(name), "{name} is in STRICT_SET");
        assert!(!GRADUATED.contains(name), "{name} is in GRADUATED");
        assert!(!name.ends_with("SHADOW"), "{name} is a shadow switch");
        assert!(!name.ends_with("VERIFY"), "{name} is a verify switch");
    }
}

/// The block of `docs/agents/diagnostics.md` under "Diagnostic build" names the variables of
/// `NAMES`, one per line, in the same order.
#[test]
fn the_documented_block_lists_the_names() {
    let doc = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../docs/agents/diagnostics.md"
    ));
    let anchor = doc
        .find("The variables of the diagnostic build (")
        .expect("the block's heading in diagnostics.md");
    let block = &doc[anchor..];
    let start = block.find("```text\n").expect("the block") + "```text\n".len();
    let end = start + block[start..].find("```").expect("the end of the block");
    let documented: Vec<&str> = block[start..end]
        .lines()
        .map(|line| line.trim_end_matches('\r'))
        .collect();
    assert_eq!(documented, NAMES);
}

#[test]
fn the_notice_names_the_variable_and_the_docs() {
    assert_eq!(
        notice("LOSAT_TRACE_HSP"),
        "LOSAT_TRACE_HSP is ignored: this losat was built without the diagnostics feature \
             (docs/agents/diagnostics.md, \"Diagnostic build\")"
    );
}

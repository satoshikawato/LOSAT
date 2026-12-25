use super::*;

#[test]
fn a_run_s_arg_exception_is_reported_after_the_usage_with_its_backlog() {
    static TOOL: Tool = Tool {
        program: "p",
        refusal_name: "P",
        help: "USAGE\n  p [-h]\n\nOPTIONAL ARGUMENTS\n -h\n",
        post_prefix: None,
        ncbi_version: "1.0.0",
        components: &[],
        help_full: None,
        short_description: None,
        dry_run: None,
        closed_pipe_ends_run: true,
    };
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, &TOOL);
    let error = ArgException::new("eNoFile", "Argument \"in\". X".to_string());
    assert_eq!(diag.run_arg_exception(error), 1);
    assert_eq!(
        String::from_utf8(stderr).unwrap(),
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        crate::wording::losat_text(&format!(
            "USAGE\n  p [-h]\n\nUse '-help' to print detailed descriptions of command line \
                 arguments\n{}\n\nError: Argument \"in\". X\nError: Application's execution \
                 failed\nError:  (CArgException::eNoFile) Argument \"in\". X\n",
            "=".repeat(72)
        ))
    );
    // `eNoValue` prints no usage.
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, &TOOL);
    diag.run_arg_exception(ArgException::new("eNoValue", "m".to_string()));
    assert_eq!(
        String::from_utf8(stderr).unwrap(),
        crate::wording::losat_text(
            "Error: m\nError: Application's execution failed\nError:  (CArgException::eNoValue) \
                 m\n"
        )
    );
}

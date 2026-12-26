use super::DeltablastArgs;
use crate::cli::Commands;
use crate::report::archive::options::{algorithm_options, RequestKind};

fn parse_deltablast(extra: &[&str]) -> DeltablastArgs {
    let mut argv = vec!["losat", "deltablast", "-db", "db", "-rpsdb", "cdd"];
    argv.extend_from_slice(extra);
    match crate::cli::try_parse_from(argv)
        .expect("parses deltablast args")
        .command
    {
        Commands::Deltablast(args) => args,
        other => panic!("expected Deltablast, got {other:?}"),
    }
}

#[test]
fn into_blastp_args_reuses_psiblast_request_inputs_with_deltablast_overrides() {
    let args = parse_deltablast(&[
        "-evalue",
        "0.01",
        "-threshold",
        "13.5",
        "-seg",
        "yes",
        "-comp_based_stats",
        "D",
        "-pseudocount",
        "7",
        "-inclusion_ethresh",
        "0.005",
        "-domain_inclusion_ethresh",
        "0.125",
        "-num_iterations",
        "3",
    ]);
    let blastp = args.into_blastp_args().expect("converts deltablast args");
    let inputs = blastp
        .request_inputs
        .as_deref()
        .expect("deltablast sets request_inputs");
    assert_eq!(inputs.kind, RequestKind::Deltablast);
    assert_eq!(inputs.task, "deltablast");
    assert_eq!(inputs.domain_inclusion_ethresh, 0.125);
    assert_eq!(inputs.num_iterations, None);
    assert_eq!(inputs.evalue, Some(0.01));
    assert_eq!(inputs.threshold, Some(13));
    assert_eq!(inputs.comp_based_stats, 1);
    assert!(!inputs.unified_p);
    assert_eq!(inputs.pseudocount, 7);
    assert_eq!(inputs.inclusion_ethresh, 0.005);
    assert!(inputs.seg.is_some());

    let names: Vec<&'static str> = algorithm_options(inputs)
        .iter()
        .map(|param| param.name())
        .collect();
    assert!(names.contains(&"DomainInclusionThreshold"));
    assert!(!names.contains(&"Web_StepNumber"));
    assert!(!names.contains(&"IgnoreMsaMaster"));
}

#[test]
fn archive_after_prefetch_matches_iteration_count() {
    for (iters, expected) in [("1", false), ("0", true), ("2", true), ("3", true)] {
        let resolved = parse_deltablast(&["-num_iterations", iters])
            .into_blastp_args()
            .expect("converts")
            .resolve()
            .expect("resolves");
        assert_eq!(
            resolved.archive_after_prefetch(),
            expected,
            "-num_iterations {iters}"
        );
    }

    let psi = match crate::cli::try_parse_from(["losat", "psiblast", "-db", "db"])
        .expect("parses psiblast")
        .command
    {
        Commands::Psiblast(args) => args.into_blastp_args().unwrap().resolve().unwrap(),
        other => panic!("expected Psiblast, got {other:?}"),
    };
    assert!(psi.archive_after_prefetch());

    let bp = match crate::cli::try_parse_from(["losat", "blastp", "-db", "db"])
        .expect("parses blastp")
        .command
    {
        Commands::Blastp(args) => args.resolve().unwrap(),
        other => panic!("expected Blastp, got {other:?}"),
    };
    assert!(!bp.archive_after_prefetch());
}

// LOSAT's refusals name the program the user ran (`ResolvedBlastpArgs::program_name`): deltablast's
// domain search is an rpsblast call (`DeltaOptions::domain`), whose arguments the domain sections of
// `-show_domain_hits` report (`DeltaRun::domain_reports`, the tabular writer's
// `BlastpTabular::program`), and its refusals and theirs name DELTABLAST; rpsblast's name RPSBLAST.
#[test]
fn the_domain_search_and_its_sections_refuse_as_deltablast_and_rpsblast_as_itself() {
    use crate::algorithm::blastp::args::BlastpApp;
    let blastp = parse_deltablast(&["-show_domain_hits"])
        .into_blastp_args()
        .expect("converts deltablast args");
    let domain = blastp
        .delta
        .as_ref()
        .expect("deltablast's options")
        .domain
        .resolve()
        .expect("resolves the domain search's args");
    assert_eq!(domain.app, BlastpApp::Rpsblast);
    assert_eq!(domain.program_name(), "DELTABLAST");
    let rpsblast = match crate::cli::try_parse_from(["losat", "rpsblast", "-db", "cdd"])
        .expect("parses rpsblast args")
        .command
    {
        Commands::Rpsblast(args) => args
            .into_blastp_args()
            .expect("converts rpsblast args")
            .resolve()
            .expect("resolves rpsblast args"),
        other => panic!("expected Rpsblast, got {other:?}"),
    };
    assert_eq!(rpsblast.app, BlastpApp::Rpsblast);
    assert_eq!(rpsblast.program_name(), "RPSBLAST");
}

use super::DeltablastArgs;
use crate::dispatch::Commands;
use crate::report::archive::options::{algorithm_options, RequestKind};

fn parse_deltablast(extra: &[&str]) -> DeltablastArgs {
    let mut argv = vec!["losat", "deltablast", "-db", "db", "-rpsdb", "cdd"];
    argv.extend_from_slice(extra);
    match crate::dispatch::try_parse_from(argv)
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

    let psi = match crate::dispatch::try_parse_from(["losat", "psiblast", "-db", "db"])
        .expect("parses psiblast")
        .command
    {
        Commands::Psiblast(args) => args.into_blastp_args().unwrap().resolve().unwrap(),
        other => panic!("expected Psiblast, got {other:?}"),
    };
    assert!(psi.archive_after_prefetch());

    let bp = match crate::dispatch::try_parse_from(["losat", "blastp", "-db", "db"])
        .expect("parses blastp")
        .command
    {
        Commands::Blastp(args) => args.resolve().unwrap(),
        other => panic!("expected Blastp, got {other:?}"),
    };
    assert!(!bp.archive_after_prefetch());
}

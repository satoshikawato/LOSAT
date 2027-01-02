use super::*;

fn set(keys: &[u32]) -> InclusionSet {
    let mut set = InclusionSet::default();
    for &key in keys {
        set.insert(key, None);
    }
    set
}

// psiblast_iteration.cpp:68-96 (cited at `IterationState`): no convergence before two
// rounds, an empty set after a non-empty one, and every current id among the previous ones
// (two empty sets too).
#[test]
fn has_converged_follows_ncbis_three_rules() {
    let mut state = IterationState::new(0);
    assert!(!state.has_converged());
    state.advance(set(&[]));
    assert!(!state.has_converged(), "one round: never converged");
    state.advance(set(&[]));
    assert!(state.has_converged(), "two empty sets converge");
    let mut state = IterationState::new(0);
    state.advance(set(&[1, 2]));
    assert!(!state.has_converged());
    state.advance(set(&[]));
    assert!(state.has_converged(), "an empty set after a non-empty one");
    let mut state = IterationState::new(0);
    state.advance(set(&[1, 2]));
    state.advance(set(&[2]));
    assert!(state.has_converged(), "a subset of the previous set");
    let mut state = IterationState::new(0);
    state.advance(set(&[1, 2]));
    state.advance(set(&[2, 3]));
    assert!(!state.has_converged(), "a new id");
    assert!(state.go(), "no limit");
}

// psiblast_iteration.cpp:58-65, 113-129: the number of rounds, the round's number and the
// previous set that the report reads.
#[test]
fn the_rounds_run_out_and_number_from_one() {
    let mut state = IterationState::new(2);
    assert!(state.go());
    assert_eq!(state.number(), 1);
    assert!(state.previously_found().is_empty());
    state.advance(set(&[7]));
    assert_eq!(state.number(), 2);
    assert_eq!(state.previously_found(), &set(&[7]));
    assert!(state.go());
    state.advance(set(&[7, 8]));
    assert!(!state.has_more_iterations());
    assert!(!state.go());
    assert!(!state.has_converged());
    let mut state = IterationState::new(2);
    state.advance(set(&[7]));
    state.advance(set(&[7]));
    assert!(state.has_converged(), "converged on the last allowed round");
}

// psi_pssm_input.cpp:442-446 (cited at `ever_found`): the sets of every round before, joined,
// where the previous set is the last one alone.
#[test]
fn every_earlier_set_joins_the_ever_found_ones() {
    let mut state = IterationState::new(0);
    assert!(state.ever_found().is_empty());
    state.advance(set(&[1, 2]));
    state.advance(set(&[3]));
    state.advance(set(&[2, 3, 4]));
    assert_eq!(state.previously_found(), &set(&[2, 3, 4]));
    assert_eq!(state.ever_found(), &set(&[1, 2, 3, 4]));
}

// The union's one reader is a round that follows (`ever_found`): a run of one round gathers no
// union, and the set of the plan's last round adds nothing to it, while the previous set is still
// the last one.
#[test]
fn a_set_after_which_no_round_follows_joins_no_union() {
    let mut state = IterationState::new(1);
    state.advance(set(&[1, 2]));
    assert!(!state.go());
    assert!(state.ever_found().is_empty(), "one round");
    assert_eq!(state.previously_found(), &set(&[1, 2]));
    let mut state = IterationState::new(2);
    state.advance(set(&[1]));
    state.advance(set(&[2, 3]));
    assert!(!state.go());
    assert_eq!(state.ever_found(), &set(&[1]), "the plan's last round");
    assert_eq!(state.previously_found(), &set(&[2, 3]));
}

// psiblast_iteration.cpp:68-131 (cited at `IterationState`): whether a round follows the
// `Advance` of a set, read on the state before it, is `go` of the state that `advance` makes, for
// plans of 0 to 3 rounds, 0 to 2 rounds done and sets that converge or not.
#[test]
fn goes_after_is_go_of_the_advanced_state() {
    let sets = [set(&[]), set(&[1]), set(&[1, 2]), set(&[3])];
    let histories: Vec<Vec<&InclusionSet>> = std::iter::once(Vec::new())
        .chain(sets.iter().map(|first| vec![first]))
        .chain(
            sets.iter()
                .flat_map(|first| sets.iter().map(move |second| vec![first, second])),
        )
        .collect();
    let mut checked = 0;
    for total in 0..=3 {
        for history in &histories {
            let mut state = IterationState::new(total);
            for &earlier in history {
                if state.go() {
                    state.advance(earlier.clone());
                }
            }
            if !state.go() {
                continue;
            }
            for next in &sets {
                let mut after = state.clone();
                after.advance(next.clone());
                assert_eq!(
                    state.goes_after(next),
                    after.go(),
                    "total {total}, history {history:?}, next {next:?}"
                );
                checked += 1;
            }
        }
    }
    assert!(checked > 0);
}

// The round io of a plan of `total` rounds (0: until convergence) with `done` rounds done; the one
// literal of `PsiRoundIo` that the tests of this file build.
fn round_io(total: u32, done: u32, save_last: bool) -> PsiRoundIo {
    let options = PsiblastPssmOptions {
        rounds: Some(total),
        save_pssm_after_last_round: save_last,
        ..PsiblastPssmOptions::default()
    };
    let plan = PsiRoundPlan::of(&options, None).expect("rounds");
    let mut state = IterationState::new(total);
    for round in 0..done {
        state.advance(set(&[round]));
    }
    PsiRoundIo {
        shared: std::sync::Arc::new(PsiRoundShared {
            state,
            save_last: plan.save_last,
            request: plan.request,
            query_id: None,
            fasta_query: true,
            silent: false,
            pssm_letters: None,
            first_round_ancillary: None,
        }),
        extra_result: false,
        later_subject: false,
        scope_letters: None,
        outcome: std::sync::Mutex::new(None),
        follows_query: false,
        follows_section: false,
        domain_loads: None,
        phi_handle: None,
        archive_keys: false,
    }
}

// psiblast_app.cpp:296-310 (cited at `blastp::BlastpReport::resolve_subjects`): a round makes a
// PSSM, which reads its subjects' letters from NCBI's scope, only where another round can follow
// it or the last PSSM is saved (review 3 of line RG-KB item 12, F1).
#[test]
fn a_round_may_make_a_pssm_only_where_a_round_follows_or_the_last_is_saved() {
    let io = round_io;
    assert!(!io(1, 0, false).may_make_next(), "one round");
    assert!(
        io(1, 0, true).may_make_next(),
        "one round whose PSSM is saved"
    );
    assert!(io(2, 0, false).may_make_next(), "round 1 of 2");
    assert!(!io(2, 1, false).may_make_next(), "round 2 of 2");
    assert!(io(0, 3, false).may_make_next(), "until convergence");
    let mut extra = io(0, 0, true);
    extra.extra_result = true;
    assert!(
        !extra.may_make_next(),
        "deltablast extra result never builds a PSSM"
    );
}

// NCBI keeps the Seq-ids of a round's included subjects (`set<CSeq_id_Handle>`,
// psiblast_iteration.hpp:89), LOSAT the sequences: a later round, a call of its own that can read
// another copy of a record first, knows the record again, and a sequence whose id an earlier one
// has is new.
#[test]
fn a_later_round_knows_a_copy_of_a_record_and_no_other_sequence_of_its_id() {
    use crate::algorithm::common::database::EarlierRecords;
    use crate::seqdb::{SeqDb, SeqType};
    // tests/db_search/ids/pweak_v5: 7 `gb|FFF00043|`, 8 `gb|FFF00043.1|`, 4 `gb|FFF00041.1|`; with a
    // second database of the same records after it.
    let ids = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    let copy = std::env::temp_dir().join(format!("losat_psi_copies_{}", std::process::id()));
    std::fs::create_dir_all(&copy).unwrap();
    for file in std::fs::read_dir(&ids).unwrap() {
        let file = file.unwrap();
        if file.file_name().to_string_lossy().starts_with("pweak_v5.") {
            std::fs::copy(file.path(), copy.join(file.file_name())).unwrap();
        }
    }
    let base = ids.join("pweak_v5");
    let one = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let names = format!("{} {}", base.display(), copy.join("pweak_v5").display());
    let db = SeqDb::open(&names, SeqType::Protein).unwrap();
    let second = one.num_oids();
    let subject =
        |ordinal: u32| Arc::new(ParsedSubject::new(db.defline_set(ordinal).unwrap()).unwrap());
    let mut first_round = InclusionSet::default();
    for ordinal in [4, 7] {
        first_round.insert(ordinal, Some(subject(ordinal)));
    }
    let mut records = EarlierRecords::new(&db, first_round.parsed(), "PSIBLAST").unwrap();
    let mut record = |ordinal: u32| records.record_of(ordinal, &subject(ordinal)).unwrap();
    assert_eq!(record(4), 4);
    assert_eq!(record(second + 4), 4, "a copy read first in this round");
    assert_eq!(record(second + 7), 7);
    assert_eq!(record(8), 8, "another sequence whose id matches 7's");
    assert_eq!(record(second + 8), 8, "its copy in the same round");
    let converges = |second_round: [u32; 2]| {
        let mut state = IterationState::new(0);
        state.advance(first_round.clone());
        state.advance(set(&second_round));
        state.has_converged()
    };
    assert!(converges([4, 7]));
    assert!(!converges([4, 8]));
    std::fs::remove_dir_all(&copy).unwrap();
}

// deltablast.cpp:150-166 and psiblast_impl.cpp:114-119,172-181 (cited at `searched_letters`): a
// deltablast round searched the query of its PSSM's Bioseq, in which the domain search's set-up
// made each O an X, so its result has no O message; a psiblast round and every search outside
// the rounds searched the record, whose O letters give it.
#[test]
fn a_deltablast_round_has_no_o_message_of_its_record() {
    let record = b"MKOLAo";
    let io = |pssm_letters: Option<&[u8]>| {
        let mut io = round_io(1, 0, false);
        let shared = std::sync::Arc::get_mut(&mut io.shared).expect("a new round io");
        shared.pssm_letters = pssm_letters.map(std::sync::Arc::from);
        io
    };
    let messages =
        |letters: &[u8]| crate::report::query_warnings::query_messages(letters, true, false, false);
    let o = [
        "One or more O characters replaced by X for alignment score calculations at positions 2, 5",
    ];
    assert_eq!(messages(searched_letters(None, record)), o, "no round");
    assert_eq!(
        messages(searched_letters(Some(&io(None)), record)),
        o,
        "a psiblast round"
    );
    assert!(
        messages(searched_letters(Some(&io(Some(&b"MKXLAX"[..]))), record)).is_empty(),
        "a deltablast round"
    );
}

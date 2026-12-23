use super::*;
use crate::seqid::model::ObjectId;
use crate::seqid::rank::{enter, may_fail, read, GiRank, RunRank};
use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};

/// A run whose `SEQ_ID_PREFER_ACCESSION_OVER_GI` is `junk`: its first rank of a `gi` fails, and
/// every later one ranks a `gi` last.
fn junk_run() -> RunRank {
    RunRank::new(GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err(),
        GiRank::Last,
    ))
}

/// A local id `x` on the first line and the `gi` 111 on the second: the Seq-align id is the
/// `gi` (line 1) with NCBI's default rank and the local id (line 0) with a `gi` ranked last.
fn two_lines() -> (DeflineSet, ParsedSeqId) {
    let local = ParsedSeqId::Local(ObjectId::Str(b"x".to_vec()));
    let line = |id: ParsedSeqId| BlastDefline {
        ids: vec![id],
        ..BlastDefline::default()
    };
    let set = DeflineSet {
        deflines: vec![line(local.clone()), line(ParsedSeqId::Gi(111))],
        utf8: false,
    };
    (set, local)
}

// Line DBID item seqrank-env (review 2 B2): LOSAT's scans of which line NCBI's places hold
// (`Lines::ids`, `held_keys`, `HeaderReader::unrecorded_holders`) rank the Seq-align id with the
// run's settled rank, which reads nothing: the run's first read of an unreadable rank stays for
// the read where NCBI makes it, and the scans see the line that a load after that read sees.
#[test]
fn the_held_line_scans_leave_the_run_rank_unread() {
    let (set, local) = two_lines();
    let _run = enter(junk_run());
    assert_eq!(scanned_alignment_id(&set), Some(&local));
    assert!(may_fail());
    assert_eq!(Lines::Loaded.ids(&set).collect::<Vec<_>>(), vec![&local]);
    assert!(may_fail());
    let held = held_keys(&set);
    assert!(may_fail());
    // The run's own read still fails, and the keys are those of a run that ranks a `gi` last.
    assert!(read().is_err());
    let settled = {
        let _last = enter(RunRank::new(GiRank::Last));
        held_keys(&set)
    };
    assert_eq!(held.loaded, settled.loaded);
    assert_eq!(held.handles, settled.handles);
    assert_eq!(held.unsure, settled.unsure);
}

/// A readable rank gives its own line.
#[test]
fn the_held_line_scans_rank_with_a_readable_rank() {
    let (set, _) = two_lines();
    let _run = enter(RunRank::new(GiRank::Default));
    assert_eq!(scanned_alignment_id(&set), Some(&ParsedSeqId::Gi(111)));
    assert_eq!(
        Lines::Loaded.ids(&set).collect::<Vec<_>>(),
        vec![&ParsedSeqId::Gi(111)]
    );
}

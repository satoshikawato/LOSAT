use std::ffi::OsStr;

use super::{DbUse, HeldIdKinds, IndexRead, MaskUse, TaxonomyRead};
use crate::seqdb::id_list::IdListKind;

/// The use of `program` with the options `options` (a name and its value, `None` for a flag),
/// once they are all read.
fn use_of(program: &str, options: &[(&str, Option<&str>)]) -> DbUse {
    let mut db_use = DbUse::of_program(program);
    for (name, value) in options {
        db_use.note_option(name, value.map(OsStr::new));
    }
    db_use.resolved()
}

/// [`DbUse::reads_id_index`] of the six id index files of a volume that has the files `present`
/// (extensions without the molecule letter), as `(ext, read)`.
fn id_reads(db_use: DbUse, version5: bool, present: &[&str]) -> Vec<(&'static str, IndexRead)> {
    let has = |ext: &str| present.contains(&ext);
    ["si", "sd", "ni", "nd", "ti", "td"]
        .into_iter()
        .map(|ext| (ext, db_use.reads_id_index(ext, version5, &has)))
        .collect()
}

fn reads(rows: &[(&'static str, IndexRead)], want: IndexRead) -> Vec<&'static str> {
    rows.iter()
        .filter(|(_, read)| *read == want)
        .map(|(ext, _)| *ext)
        .collect()
}

// Line WQA D41 (DECISIONS 78, 163): an id index file is opened only where the other file of its
// pair is there. A search (Held) opens a file of a complete pair unless the volume's headers hold
// no id of its kind (`UnlessUnheld`, decided later, for a `-logfile` that names it), and the
// missing file of a half pair only where the headers hold that kind (`IfHeld`, decided later); a
// lookup that an option asks (Asked) opens a file whose mate is there, whether the file is there
// or not. A version 5 volume opens no string index and no trace-id index (but for an alias
// `TILIST`).
#[test]
fn an_id_index_is_opened_only_where_the_other_file_of_its_pair_is_there() {
    use IndexRead::{IfGiMisses, IfHeld, No, UnlessUnheld, Yes};
    let search = use_of("psiblast", &[]);
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    assert_eq!(
        reads(&id_reads(search, false, &complete), UnlessUnheld),
        complete
    );
    assert_eq!(
        reads(&id_reads(search, false, &complete), Yes),
        Vec::<&str>::new()
    );
    // Half pairs: the missing file waits for the headers; the file whose mate is missing is not
    // opened.
    let half = id_reads(search, false, &["sd", "ni", "td"]);
    assert_eq!(reads(&half, IfHeld), ["si", "nd", "ti"]);
    assert_eq!(reads(&half, Yes), Vec::<&str>::new());
    assert_eq!(reads(&half, No), ["sd", "ni", "td"]);
    // No pair: nothing (natural version 4 database without trace ids).
    assert_eq!(reads(&id_reads(search, false, &[]), No), complete);
    // Version 5: only the GI index.
    let v5 = id_reads(search, true, &complete);
    assert_eq!(reads(&v5, UnlessUnheld), ["ni", "nd"]);
    assert_eq!(reads(&id_reads(search, true, &["nd"]), IfHeld), ["ni"]);
    // blastdbcheck and blast_formatter look up what the sequences hold, as a search does.
    for program in ["blastdbcheck", "blast_formatter"] {
        let held = id_reads(use_of(program, &[]), false, &["sd", "ni", "nd"]);
        assert_eq!(reads(&held, IfHeld), ["si"], "{program}");
        assert_eq!(reads(&held, UnlessUnheld), ["ni", "nd"], "{program}");
    }

    // Asked: blastdbcmd's -entry asks the kinds of its ids.
    let accession = use_of("blastdbcmd", &[("entry", Some("n3"))]);
    let rows = id_reads(accession, false, &["sd", "nd", "td"]);
    assert_eq!(reads(&rows, Yes), ["si"]);
    let rows = id_reads(accession, false, &complete);
    assert_eq!(reads(&rows, Yes), ["si", "sd"]);
    assert_eq!(
        reads(&id_reads(accession, false, &[]), Yes),
        Vec::<&str>::new()
    );
    let gi = use_of("blastdbcmd", &[("entry", Some("gi|1001"))]);
    assert_eq!(reads(&id_reads(gi, false, &complete), Yes), ["ni", "nd"]);
    assert_eq!(reads(&id_reads(gi, true, &["ni"]), Yes), ["nd"]);
    // A bare number looks GIs up, and the string index where the database finds it as no GI
    // (DECISIONS 166): decided later, for a `-logfile` that names a file of a string pair, the
    // missing file of a half pair as well as a file of a complete pair.
    let number = use_of("blastdbcmd", &[("entry", Some("1001"))]);
    let rows = id_reads(number, false, &complete);
    assert_eq!(reads(&rows, Yes), ["ni", "nd"]);
    assert_eq!(reads(&rows, IfGiMisses), ["si", "sd"]);
    let rows = id_reads(number, false, &["si", "sd", "nd"]);
    assert_eq!(reads(&rows, Yes), ["ni"]);
    assert_eq!(reads(&rows, IfGiMisses), ["si", "sd"]);
    let rows = id_reads(number, false, &["sd", "ni", "nd"]);
    assert_eq!(reads(&rows, IfGiMisses), ["si"]);
    assert_eq!(reads(&rows, No), ["sd", "ti", "td"]);
    assert_eq!(
        reads(&id_reads(number, true, &complete), IfGiMisses),
        Vec::<&str>::new()
    );
    // A trace id looks the trace-id index up, and the string index where that pair is not
    // complete; a version 5 volume opens neither for it.
    let ti = use_of("blastdbcmd", &[("entry", Some("gnl|ti|7"))]);
    assert_eq!(reads(&id_reads(ti, false, &complete), Yes), ["ti", "td"]);
    assert_eq!(
        reads(&id_reads(ti, false, &["si", "sd", "td"]), Yes),
        ["si", "sd", "ti"]
    );
    assert_eq!(
        reads(&id_reads(ti, true, &complete), Yes),
        Vec::<&str>::new()
    );
    // An ordinal id reads no index.
    let oid = use_of("blastdbcmd", &[("entry", Some("gnl|BL_ORD_ID|3"))]);
    assert_eq!(
        reads(&id_reads(oid, false, &complete), Yes),
        Vec::<&str>::new()
    );

    // An alias file's TILIST opens the trace-id index of a version 5 volume too.
    let mut tilist = DbUse::of_program("psiblast");
    tilist.note_list(IdListKind::Ti);
    let tilist = tilist.resolved();
    let rows = id_reads(tilist, true, &complete);
    assert_eq!(reads(&rows, Yes), ["ti", "td"]);
    assert_eq!(reads(&rows, UnlessUnheld), ["ni", "nd"]);
    assert_eq!(reads(&id_reads(tilist, true, &["ti"]), Yes), ["td"]);
    let mut tilist = DbUse::of_program("blastp");
    tilist.note_list(IdListKind::Ti);
    let rows = id_reads(tilist.resolved(), true, &complete);
    assert_eq!(reads(&rows, Yes), ["ti", "td"]);
    assert_eq!(reads(&rows, No), ["si", "sd", "ni", "nd"]);

    // A tool that none of the others is opens every file.
    assert_eq!(reads(&id_reads(DbUse::TOOL, true, &[]), Yes), complete);
}

// PD-LOSAT-NCBI-DEFECTS fragments 2579, 2700, 2707, 2709 and 2736: blastn, blastp, blastx, rpsblast,
// rpstblastn, tblastn and tblastx write each hit with the record of its own sequence, read by ordinal
// id, so no id index is opened for a hit, its pair complete or half. An id list (an option's, an alias file's, one that an
// imported strategy may hold) keeps its lookups, and rpstblastn looks up the ids of the profiles
// that an alias file's filter leaves out.
#[test]
fn a_search_that_writes_own_records_opens_an_id_index_for_a_list_alone() {
    use IndexRead::{IfHeld, No, UnlessUnheld, Yes};
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    let halves: [&[&str]; 2] = [&["sd", "ni", "td"], &["si", "nd", "ti"]];
    for program in [
        "blastn",
        "blastp",
        "blastx",
        "rpsblast",
        "rpstblastn",
        "tblastn",
        "tblastx",
    ] {
        let search = use_of(program, &[]);
        for version5 in [false, true] {
            let rows = id_reads(search, version5, &complete);
            assert_eq!(reads(&rows, No), complete, "{program}");
            for half in halves {
                let rows = id_reads(search, version5, half);
                assert_eq!(reads(&rows, No), complete, "{program} {half:?}");
            }
        }

        let gis = use_of(program, &[("gilist", Some("gis.txt"))]);
        let rows = id_reads(gis, false, &complete);
        assert_eq!(reads(&rows, Yes), ["ni", "nd"], "{program}");
        assert_eq!(reads(&rows, No), ["si", "sd", "ti", "td"], "{program}");
        let mut gilist = search;
        gilist.note_list(IdListKind::Gi);
        assert_eq!(id_reads(gilist, false, &complete), rows, "{program} GILIST");
        for option in [
            ("seqidlist", Some("ids.txt")),
            ("negative_seqidlist", Some("ids.txt")),
            ("import_search_strategy", Some("s.asn")),
        ] {
            let listed = use_of(program, &[option]);
            let rows = id_reads(listed, false, &complete);
            assert_eq!(reads(&rows, Yes), complete, "{program} {option:?}");
        }
        let mut seqidlist = search;
        seqidlist.note_list(IdListKind::Si);
        let rows = id_reads(seqidlist, false, &complete);
        assert_eq!(reads(&rows, Yes), complete, "{program} SEQIDLIST");

        let mut filtered = search;
        filtered.note_alias_filters();
        let rows = id_reads(filtered, false, &complete);
        let held = id_reads(filtered, false, &["sd", "ni", "td"]);
        if program == "rpstblastn" {
            assert_eq!(reads(&rows, UnlessUnheld), complete);
            assert_eq!(reads(&held, IfHeld), ["si", "nd", "ti"]);
            // Beside an alias file's GI list: that list's index is opened in any case.
            filtered.note_list(IdListKind::Gi);
            let rows = id_reads(filtered, false, &complete);
            assert_eq!(reads(&rows, Yes), ["ni", "nd"]);
            filtered = search;
            filtered.note_list(IdListKind::Gi);
            filtered.note_alias_filters();
            let rows = id_reads(filtered, false, &complete);
            assert_eq!(reads(&rows, Yes), ["ni", "nd"]);
            assert_eq!(reads(&rows, UnlessUnheld), ["si", "sd", "ti", "td"]);
        } else {
            assert_eq!(reads(&rows, No), complete, "{program} filters");
            assert_eq!(reads(&held, No), complete, "{program} filters");
        }
    }
    // The other searches look their hits' ids up, filtered or not.
    for program in ["psiblast", "deltablast"] {
        let mut search = use_of(program, &[]);
        let rows = id_reads(search, false, &complete);
        assert_eq!(reads(&rows, UnlessUnheld), complete, "{program}");
        search.note_alias_filters();
        assert_eq!(id_reads(search, false, &complete), rows, "{program}");
    }
}

#[test]
fn the_held_kinds_open_the_indexes_of_their_ids() {
    let only = |string, gi, ti| HeldIdKinds { string, gi, ti };
    let opened_with = |kinds: HeldIdKinds, ti_pair: bool| -> Vec<&str> {
        ["si", "sd", "ni", "nd", "ti", "td"]
            .into_iter()
            .filter(|ext| kinds.open(ext, ti_pair))
            .collect()
    };
    let opened = |kinds| opened_with(kinds, false);
    assert_eq!(opened(only(true, false, false)), ["si", "sd"]);
    assert_eq!(opened(only(false, true, false)), ["ni", "nd"]);
    // A trace id is looked up in the string index too where the trace-id index is missing, and
    // in the trace-id index alone where its pair is complete (review r1a L1).
    assert_eq!(opened(only(false, false, true)), ["si", "sd", "ti", "td"]);
    assert_eq!(opened_with(only(false, false, true), true), ["ti", "td"]);
    assert_eq!(
        opened_with(only(true, false, true), true),
        ["si", "sd", "ti", "td"]
    );
    assert_eq!(opened(HeldIdKinds::default()), Vec::<&str>::new());
    assert_eq!(opened(HeldIdKinds::ALL).len(), 6);
    assert_eq!(opened_with(HeldIdKinds::ALL, true).len(), 6);
}

// Line WQA D41 step 2 (plan point 3): the use of `-entry_batch FILE` does not read the file: its
// ids ask every kind until `with_entry_batch` gives the kinds read (`PendingRead::EntryBatch`). The
// standard input asks every kind at once (only the run reads it).
#[test]
fn an_entry_batch_file_is_not_read_by_the_use() {
    use IndexRead::Yes;
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    // A file that does not exist: read, it would ask no kind (the run stops before a lookup).
    let mut batch = DbUse::of_program("blastdbcmd");
    batch.note_option(
        "entry_batch",
        Some(OsStr::new("/nonexistent/d41/batch.txt")),
    );
    assert!(batch.has_unread_entry_batch());
    assert_eq!(
        reads(&id_reads(batch.resolved(), false, &complete), Yes),
        complete
    );
    // Its kinds, once read, decide.
    let gi_only = crate::blastdbcmd::entry_lookups(b"gi|1001");
    let read = batch.with_entry_batch(gi_only);
    assert!(!read.has_unread_entry_batch());
    assert_eq!(
        reads(&id_reads(read.resolved(), false, &complete), Yes),
        ["ni", "nd"]
    );
    let none = batch.with_entry_batch(crate::blastdbcmd::EntryLookups::NONE);
    assert_eq!(
        reads(&id_reads(none.resolved(), false, &complete), Yes),
        Vec::<&str>::new()
    );
    // A bare number in a batch looks the string index up before the GI index (but with
    // `-get_dups`, where it looks one line at a time as `-entry` does, the string index only
    // where the database finds the number as no GI: DECISIONS 166).
    let number = crate::blastdbcmd::entry_lookups(b"1001");
    let read = batch.with_entry_batch(number);
    assert_eq!(
        reads(&id_reads(read.resolved(), false, &complete), Yes),
        ["si", "sd", "ni", "nd"]
    );
    let mut dups = batch;
    dups.note_option("get_dups", None);
    let read = dups.with_entry_batch(number);
    let rows = id_reads(read.resolved(), false, &complete);
    assert_eq!(reads(&rows, Yes), ["ni", "nd"]);
    assert_eq!(reads(&rows, IndexRead::IfGiMisses), ["si", "sd"]);
    // The standard input.
    let stdin = use_of("blastdbcmd", &[("entry_batch", Some("-"))]);
    assert!(!stdin.has_unread_entry_batch());
    assert_eq!(reads(&id_reads(stdin, false, &complete), Yes), complete);
    // Another program has no batch.
    let search = DbUse::of_program("blastn");
    assert!(!search.has_unread_entry_batch());
    assert_eq!(search.with_entry_batch(gi_only), search);
}

// Row D35-ORD0: a version 4 lookup stops the run at an id whose simplification throws
// (`gnl|BL_ORD_ID|0`), a version 5 one skips it. Of a version 4 volume the use is the one of the ids
// before it (`DbUse::of_version4`); where the run writes each id's sequences before it looks the
// next one up (`-entry`, `-entry_batch` with `-get_dups`), what those ids find is reached, and an
// `-entry_batch` without `-get_dups`, which looks every id up first, reaches nothing there.
#[test]
fn a_version4_lookup_stops_at_an_id_that_throws() {
    use IndexRead::Yes;
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    let yields = |db_use: DbUse, version5: bool| {
        let has = |ext: &str| complete.contains(&ext);
        db_use.volume_can_yield_entries(version5, true, &has)
    };
    let v4 = |db_use: DbUse| db_use.of_version4().resolved();
    let batch = |ids: &[u8], get_dups: bool| {
        let mut db_use = DbUse::of_program("blastdbcmd");
        db_use.note_option(
            "entry_batch",
            Some(OsStr::new("/nonexistent/ord0/batch.txt")),
        );
        if get_dups {
            db_use.note_option("get_dups", None);
        }
        db_use.with_entry_batch(crate::blastdbcmd::entry_lookups(ids))
    };
    let entry = |ids: &str| {
        let mut db_use = DbUse::of_program("blastdbcmd");
        db_use.note_option("entry", Some(OsStr::new(ids)));
        db_use
    };
    let orders: [&[u8]; 2] = [b"gnl|BL_ORD_ID|0,n3", b"n3,gnl|BL_ORD_ID|0"];
    for ids in orders {
        let text = String::from_utf8_lossy(ids);
        let no_dup = batch(ids, false);
        assert!(!yields(v4(no_dup), false), "no-dup batch {text}: version 4");
        assert!(
            yields(no_dup.resolved(), true),
            "no-dup batch {text}: version 5"
        );
    }
    // The ids before the stop are looked up (and their indexes opened); those after are not.
    let first = v4(batch(b"gnl|BL_ORD_ID|0,n3", false));
    assert!(reads(&id_reads(first, false, &complete), Yes).is_empty());
    let last = v4(batch(b"n3,gnl|BL_ORD_ID|0", false));
    assert_eq!(reads(&id_reads(last, false, &complete), Yes), ["si", "sd"]);
    assert!(!yields(v4(batch(b"gnl|BL_ORD_ID|0,n3", true)), false));
    assert!(yields(v4(batch(b"n3,gnl|BL_ORD_ID|0", true)), false));
    assert!(!yields(v4(entry("gnl|BL_ORD_ID|0,n3")), false));
    assert!(yields(v4(entry("n3,gnl|BL_ORD_ID|0")), false));
    assert!(yields(entry("gnl|BL_ORD_ID|0,n3").resolved(), true));
    // An id that does not throw changes nothing: the version 4 use is the use.
    let n3 = entry("n3");
    assert_eq!(v4(n3), n3.resolved());
    let search = DbUse::of_program("blastn");
    assert_eq!(search.of_version4(), search);
}

// `blastdbcmd -entry`/`-entry_batch` that finds no id in a volume opens neither its header nor
// its sequence file: a volume yields entries where an asked kind has a complete index (or an
// ordinal id in a version 4 volume, or a version 5 volume for string and trace ids, or an index
// header that does not read).
#[test]
fn a_volume_without_an_index_of_the_asked_kinds_yields_no_entries() {
    let yields = |db_use: DbUse, version5: bool, lmdb_known: bool, present: &[&str]| {
        let has = |ext: &str| present.contains(&ext);
        db_use.volume_can_yield_entries(version5, lmdb_known, &has)
    };
    let gi = use_of("blastdbcmd", &[("entry", Some("gi|1001"))]);
    assert!(yields(gi, false, true, &["ni", "nd"]));
    assert!(!yields(gi, false, true, &["nd", "si", "sd"]));
    assert!(yields(gi, false, false, &[]), "index header unread");
    // Version 5 looks `gi|N` up as the accession `N` of its LMDB file where no GI index finds
    // it (review r1a L4); a version 4 volume has no such fallback.
    assert!(
        yields(gi, true, true, &[]),
        "version 5: `N` in the LMDB file"
    );
    assert!(!yields(gi, false, true, &[]));
    let accession = use_of("blastdbcmd", &[("entry", Some("n3"))]);
    assert!(yields(accession, false, true, &["si", "sd"]));
    assert!(!yields(accession, false, true, &["si"]));
    assert!(
        yields(accession, true, true, &[]),
        "version 5: the LMDB file"
    );
    let oid = use_of("blastdbcmd", &[("entry", Some("gnl|BL_ORD_ID|3"))]);
    assert!(yields(oid, false, true, &[]));
    assert!(
        !yields(oid, true, true, &[]),
        "version 5: an ordinal id is no LMDB key (n5-full-ord)"
    );
    assert!(yields(oid, true, false, &[]), "index header unread");
    let oid_and_acc = use_of("blastdbcmd", &[("entry", Some("gnl|BL_ORD_ID|3,n3"))]);
    assert!(
        yields(oid_and_acc, true, true, &[]),
        "the accession asks the LMDB"
    );
    let ti = use_of("blastdbcmd", &[("entry", Some("gnl|ti|7"))]);
    assert!(yields(ti, false, true, &["ti", "td"]));
    assert!(yields(ti, false, true, &["si", "sd"]), "string fallback");
    assert!(!yields(ti, false, true, &["ti"]));
    // `-entry all` and other runs read every volume.
    let all = use_of("blastdbcmd", &[("entry", Some("all"))]);
    assert!(yields(all, false, true, &[]));
    assert!(yields(use_of("blastn", &[]), false, true, &[]));
}

// Line WQA D35 item E1: a search that ends at NCBI's XInclude error (`-outfmt` 13
// or 14 without a file `-out`, `UseXInclude`) reads its opening's files alone: no header, no
// sequence and no lookup of an id that its subjects hold, as LOSAT's engines read those where
// NCBI makes its formatter (`FormatterReads`). The lookups of an id list, an option's or an alias
// file's (noted after the options, as `SeqDb::found_files` does), stay: NCBI's database makes
// them where it is opened, before the error.
#[test]
fn a_search_that_ends_at_the_xinclude_error_reads_only_its_opening() {
    use crate::seqdb::SeqType;
    use IndexRead::{No, UnlessUnheld, Yes};
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    for program in [
        "blastn",
        "blastp",
        "blastx",
        "tblastn",
        "tblastx",
        "psiblast",
        "rpsblast",
        "rpstblastn",
        "deltablast",
    ] {
        for (options, ends) in [
            (&[("outfmt", Some("13"))][..], true),
            (&[("outfmt", Some("14"))], true),
            (&[("outfmt", Some("13")), ("out", Some("-"))], true),
            (&[("out", Some("x")), ("outfmt", Some("14"))], false),
            (&[("outfmt", Some("13")), ("out", Some("x"))], false),
            (&[("outfmt", Some("6"))], false),
            (&[], false),
        ] {
            let what = format!("{program} {options:?}");
            let db_use = use_of(program, options);
            for seqtype in [SeqType::Nucleotide, SeqType::Protein] {
                assert!(db_use.reads_extension("in", seqtype), "{what}");
                assert_eq!(db_use.reads_extension("hr", seqtype), !ends, "{what}");
                assert_eq!(db_use.reads_extension("sq", seqtype), !ends, "{what}");
            }
            // Nor do the searches that write each hit with its own record look a hit's id up.
            let looks_up = ["psiblast", "deltablast"].contains(&program);
            let held = if looks_up && !ends { UnlessUnheld } else { No };
            let rows = id_reads(db_use, false, &complete);
            assert_eq!(reads(&rows, held), complete, "{what}");
            // The profiles that an alias file's filter leaves out of rpstblastn's search: none
            // where the run ends before it.
            let mut filtered = db_use;
            filtered.note_alias_filters();
            let left_out = program == "rpstblastn" && !ends;
            let rows = id_reads(filtered, false, &complete);
            let want = if left_out { UnlessUnheld } else { held };
            assert_eq!(reads(&rows, want), complete, "{what} filters");
            // The RPS files are opened at the search (rpsblast) or with the search's units
            // (rpstblastn), after the XInclude check; rpsblast's check of composition-based
            // statistics only looks whether `.freq` is there, as NCBI's does.
            let rps = matches!(program, "rpsblast" | "rpstblastn");
            for ext in ["rps", "loo", "aux", "freq"] {
                assert_eq!(db_use.reads_rps_file(ext), rps && !ends, "{what} {ext}");
            }
            assert!(!db_use.reads_cdd_delta(), "{what}");
            // The formatter's resolution of a mask option reads the algorithm tables before the
            // XInclude check; the ranges (and a GI-masked database's `.nog`) only the search.
            for mask in ["db_soft_mask", "db_hard_mask"] {
                let mut masked = options.to_vec();
                masked.push((mask, Some("11")));
                let masked = use_of(program, &masked);
                let want = if ends {
                    MaskUse::Algorithms
                } else {
                    MaskUse::Ranges
                };
                assert_eq!(masked.masks(), want, "{what} -{mask}");
                assert_eq!(masked.masks().files(true), (false, true, !ends), "{what}");
            }

            let mut listed = options.to_vec();
            listed.push(("seqidlist", Some("ids.txt")));
            let listed = use_of(program, &listed);
            assert_eq!(listed.reads_extension("hr", SeqType::Protein), !ends);
            let rows = id_reads(listed, false, &complete);
            assert_eq!(reads(&rows, Yes), complete, "{what} -seqidlist");

            let mut alias_list = db_use;
            alias_list.note_list(IdListKind::Gi);
            let rows = id_reads(alias_list, false, &complete);
            assert_eq!(reads(&rows, Yes), ["ni", "nd"], "{what} GILIST");
            assert_eq!(
                reads(&rows, held),
                ["si", "sd", "ti", "td"],
                "{what} GILIST"
            );
        }
    }
}

// Line WQA D35 item E1: NCBI's opening of a database excludes the OIDs of a
// negative taxid list by the taxids of each OID (`.not`) and looks a positive list's taxids' OIDs
// up alone (`.ntf`, `.nto`), so a search that ends at the XInclude error reads `.not` for a
// negative list and for an imported strategy, which may hold one, and not for a positive list.
#[test]
fn a_search_that_ends_at_the_xinclude_error_reads_the_oids_taxids_of_a_negative_list_alone() {
    use crate::seqdb::SeqType;
    for program in ["blastn", "blastp", "deltablast"] {
        for (list, negative) in [
            ("taxids", false),
            ("taxidlist", false),
            ("negative_taxids", true),
            ("negative_taxidlist", true),
            ("import_search_strategy", true),
        ] {
            for (outfmt, out, ends) in [
                ("13", None, true),
                ("14", Some("-"), true),
                ("13", Some("x"), false),
                ("6", None, false),
            ] {
                let mut options = vec![(list, Some("x")), ("outfmt", Some(outfmt))];
                options.extend(out.map(|out| ("out", Some(out))));
                let db_use = use_of(program, &options);
                let what = format!("{program} {options:?}");
                for seqtype in [SeqType::Nucleotide, SeqType::Protein] {
                    assert!(db_use.reads_extension("tf", seqtype), "{what}");
                    assert!(db_use.reads_extension("to", seqtype), "{what}");
                    assert_eq!(
                        db_use.reads_extension("ot", seqtype),
                        !ends || negative,
                        "{what}"
                    );
                }
            }
        }
    }
}

// Line WQA D35 item E1: the databases that the search opens inside it (BLASTN's
// `-filtering_db` at the repeat search, deltablast's `-rpsdb` at its first round) are not opened
// by a search that ends at the XInclude error; the domain database that `-show_domain_hits` opens
// before the formatter is opened there without its RPS files and without the reads of its
// subjects. The uses of the databases opened before the search are kept.
#[test]
fn a_search_that_ends_at_the_xinclude_error_opens_no_database_of_its_search() {
    use crate::seqdb::SeqType;
    use IndexRead::{No, UnlessUnheld};
    let complete = ["si", "sd", "ni", "nd", "ti", "td"];
    let run = |program: &str, options: &[(&str, Option<&str>)]| {
        let mut db_use = DbUse::of_program(program);
        for (name, value) in options {
            db_use.note_option(name, value.map(OsStr::new));
        }
        db_use
    };
    for (options, ends) in [
        (&[("outfmt", Some("13"))][..], true),
        (&[("outfmt", Some("14")), ("out", Some("-"))], true),
        (&[("outfmt", Some("13")), ("out", Some("x"))], false),
        (&[("outfmt", Some("6"))], false),
        (&[], false),
    ] {
        let what = format!("{options:?}");
        let blastn = run("blastn", options);
        let repeats = DbUse::REPEATS.opened_by(blastn);
        assert_eq!(repeats.opens_database(), !ends, "{what}");
        let delta = run("deltablast", options);
        let domain = DbUse::CDD_DELTA_SEARCH.opened_by(delta);
        assert_eq!(domain.opens_database(), !ends, "{what}");
        if !ends {
            assert_eq!(repeats, DbUse::REPEATS, "{what}");
            assert_eq!(domain, DbUse::CDD_DELTA_SEARCH, "{what}");
        }

        let mut shown = options.to_vec();
        shown.push(("show_domain_hits", None));
        let domain = DbUse::CDD_DELTA_SEARCH.opened_by(run("deltablast", &shown));
        assert!(domain.opens_database(), "{what}");
        // Item E2: the reports of such a run look the names of the domains up with those of `-db`.
        let names = if ends {
            TaxonomyRead::None
        } else {
            TaxonomyRead::Names
        };
        assert_eq!(domain.database_taxonomy(), names, "{what}");
        assert!(domain.reads_extension("in", SeqType::Protein), "{what}");
        for ext in ["hr", "sq"] {
            assert_eq!(
                domain.reads_extension(ext, SeqType::Protein),
                !ends,
                "{what}"
            );
        }
        for ext in ["rps", "loo", "aux", "freq"] {
            assert_eq!(domain.reads_rps_file(ext), !ends, "{what} {ext}");
        }
        assert_eq!(domain.reads_cdd_delta(), !ends, "{what}");
        let held = if ends { No } else { UnlessUnheld };
        assert_eq!(
            reads(&id_reads(domain, false, &complete), held),
            complete,
            "{what}"
        );

        for kept in [DbUse::SEQUENCES, DbUse::TOOL, blastn, delta] {
            assert_eq!(kept.opened_by(blastn), kept, "{what}");
            assert_eq!(kept.opened_by(delta), kept, "{what}");
        }
    }
}

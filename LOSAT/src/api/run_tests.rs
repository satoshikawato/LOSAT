use super::alone::{archive_end_group, joined_archives};
use super::*;
use crate::api::{validate, Program};

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

fn one_protein() -> (Vec<FastaRecord>, Vec<FastaRecord>) {
    (
        vec![FastaRecord::new("Query_1", b"q", PROTEIN)],
        vec![FastaRecord::new("Subject_1", b"s", PROTEIN)],
    )
}

#[test]
fn the_strand_is_ncbis_rule_and_the_ranges_are_half_open_on_the_plus_strand() {
    assert_eq!(strand(true, 9, 1), None);
    assert_eq!(strand(false, 1, 9), Some(Strand::Plus));
    assert_eq!(strand(false, 9, 1), Some(Strand::Minus));
    // A row of one letter: `(s_start - s_end) > 0` is false.
    assert_eq!(strand(false, 5, 5), Some(Strand::Plus));
    let (query, subject) = one_protein();
    let search = validate(Program::Blastp, &[]).unwrap();
    let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6"]).unwrap();
    let mut hsp = outcome.hsps[0].clone();
    (hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end) = (3, 9, 9, 3);
    assert_eq!(hsp.query_range(), 2..9);
    assert_eq!(hsp.subject_range(), 2..9);
    (hsp.s_start, hsp.s_end) = (5, 5);
    assert_eq!(hsp.subject_range(), 4..5);
}

#[test]
fn groups_follow_the_hit_list_sizes() {
    let inputs = Inputs::new(&[], &[]);
    let plain = validate(Program::Blastp, &[])
        .unwrap()
        .command_alone(inputs)
        .unwrap();
    assert_eq!(search_groups(&plain, &[6, 0, 7], None), vec![vec![0, 1, 2]]);
    // -num_alignments changes the pairwise formats' hit list size only: two searches, the
    // tabular formats first.
    let split = validate(Program::Blastp, &["-num_alignments", "1"])
        .unwrap()
        .command_alone(inputs)
        .unwrap();
    assert_eq!(
        search_groups(&split, &[0, 6, 7], None),
        vec![vec![1, 2], vec![0]]
    );
    // -max_target_seqs sets every format's size.
    let same = validate(Program::Blastp, &["-max_target_seqs", "5"])
        .unwrap()
        .command_alone(inputs)
        .unwrap();
    assert_eq!(search_groups(&same, &[0, 6], None), vec![vec![0, 1]]);
}

// No NCBI counterpart: the command line writes one format per run.
#[test]
fn the_searches_of_the_rps_programs() {
    let groups = |program, options: &[&str], formats: &[&str]| {
        let command = validate(program, options)
            .unwrap()
            .command_alone(Inputs::database(&[], "db"))
            .unwrap();
        let numbers: Vec<i32> = formats
            .iter()
            .map(|format| format.split(' ').next().unwrap().parse().unwrap())
            .collect();
        call_groups(&command, formats, &numbers)
    };
    let again = [
        "0",
        "1",
        "2",
        "3",
        "4",
        "5",
        "6",
        "7",
        // A delimiter with the default fields: outfmt 7 (`TabularSpec::of_app`).
        "7 delim=, std",
        "13",
        "14",
        "15",
        "16",
    ];
    let all = |formats: &[&str]| vec![(0..formats.len()).collect::<Vec<usize>>()];
    assert_eq!(groups(Program::Rpsblast, &[], &again), all(&again));
    let kept = ["6 qseqid", "7 std qseq", "8", "9", "10", "12", "20"];
    assert_eq!(groups(Program::Rpsblast, &[], &kept), all(&kept));
    // The archive and the organism report keep the uncut hit lists (`BlastpApp::list_cut`).
    assert_eq!(
        groups(Program::Rpsblast, &[], &["18", "11"]),
        vec![vec![0, 1]]
    );
    assert_eq!(
        groups(Program::Rpsblast, &[], &["0", "8", "11", "18"]),
        vec![vec![0], vec![1], vec![2, 3]]
    );
    // The first format's search comes first, each in the call's order.
    let mixed = ["8", "0", "6 qseqid", "6"];
    assert_eq!(
        groups(Program::Rpsblast, &[], &mixed),
        vec![vec![0, 2], vec![1, 3]]
    );
    assert_eq!(groups(Program::Blastp, &[], &mixed), all(&mixed));
    // rpstblastn's hits keep one count for every format; only the archive and the organism report,
    // whose lists the formatter does not cut, are a search of their own.
    assert_eq!(
        groups(
            Program::Rpstblastn,
            &[],
            &["6 qseqid", "8", "0", "11", "18", "9"]
        ),
        vec![vec![0, 1, 2, 5], vec![3, 4]]
    );
    // After the split by the hit list sizes, which puts the tables first.
    assert_eq!(
        groups(
            Program::Rpsblast,
            &["-num_alignments", "1"],
            &["0", "6", "8"]
        ),
        vec![vec![1], vec![2], vec![0]]
    );
}

// The archive that shares the search of a psiblast call with rounds, or with one round that saves
// its PSSM, fails alone (`FormatRefusal::FailsAlone`: the engine stops it where its own run may
// differ, and the call goes on with the other formats), and any other archive of one round keeps
// failing the call (`FailsCall`; a FailsCall archive at a stop would fail the call).
// `joined_archives` decides it from the group alone, on either state of the switch, for every
// archive of the group alike.
#[test]
fn the_joined_archive_of_a_search_with_rounds_fails_alone() {
    let inputs = Inputs::new(&[], &[]);
    let command = |program, options: &[&str]| {
        validate(program, options)
            .unwrap()
            .command_alone(inputs)
            .unwrap()
    };
    let joins = crate::utils::xswitch::on("LOSAT_X_PSIARCH");
    let archive_of = |command: &Commands, formats: &[&str]| -> Vec<usize> {
        let numbers: Vec<i32> = formats.iter().map(|f| f.parse().unwrap()).collect();
        let groups = search_groups(command, &numbers, None);
        groups
            .iter()
            .flat_map(|group| joined_archives(command, formats, group))
            .collect()
    };
    let none: Vec<usize> = Vec::new();
    let rounds = command(Program::Psiblast, &["-num_iterations", "3"]);
    let expected = |positions: &[usize]| match joins {
        true => positions.to_vec(),
        false => Vec::new(),
    };
    assert_eq!(archive_of(&rounds, &["6", "11"]), expected(&[1]));
    assert_eq!(archive_of(&rounds, &["0", "6", "7", "11"]), expected(&[3]));
    assert_eq!(archive_of(&rounds, &["7", "11", "0"]), expected(&[1]));
    // A repeated archive joins as the first: every archive of the group is treated alike.
    assert_eq!(archive_of(&rounds, &["6", "11", "11"]), expected(&[1, 2]));
    // The archive first, or with the organism report (a format that cuts before the PSSM), has its
    // own search.
    assert_eq!(archive_of(&rounds, &["11", "6"]), none);
    assert_eq!(archive_of(&rounds, &["11"]), none);
    assert_eq!(archive_of(&rounds, &["6", "11", "18"]), none);
    // Until convergence is rounds too.
    let until = command(Program::Psiblast, &["-num_iterations", "0"]);
    assert_eq!(archive_of(&until, &["6", "11"]), expected(&[1]));
    // One round: the archive joins (FailsCall) and is not a joined archive of rounds.
    for options in [&[][..], &["-num_iterations", "1"][..]] {
        let one = command(Program::Psiblast, options);
        assert_eq!(archive_of(&one, &["6", "11"]), none, "{options:?}");
    }
    // The rounds' PSSM files are not a term of the rule: the archive joins as without them.
    let pssm_file = command(
        Program::Psiblast,
        &["-num_iterations", "3", "-out_pssm", "p.asn"],
    );
    assert_eq!(archive_of(&pssm_file, &["6", "11"]), expected(&[1]));
    // A pattern: the rule refuses, the archive has its own search.
    let pattern = validate(Program::Psiblast, &["-num_iterations", "3"])
        .unwrap()
        .command_alone(inputs.phi_pattern(b"PA G"))
        .unwrap();
    assert_eq!(archive_of(&pattern, &["6", "11"]), none);
    // After the organism report the archive shares its search whatever the rule, and fails alone:
    // where the rule refuses, the engine stops it before round 1 (`ArchiveShare::Alone`), at one
    // round that saves its PSSM too; one round that makes no PSSM is shared whole.
    let saved_round = command(
        Program::Psiblast,
        &["-out_pssm", "p.asn", "-save_pssm_after_last_round"],
    );
    let one_round = command(Program::Psiblast, &["-out_pssm", "p.asn"]);
    assert_eq!(archive_of(&one_round, &["18", "11"]), none);
    assert_eq!(archive_of(&saved_round, &["6", "11"]), none);
    for command in [&rounds, &pssm_file, &pattern, &saved_round] {
        assert_eq!(archive_of(command, &["18", "11"]), expected(&[1]));
        assert_eq!(archive_of(command, &["7", "18", "11"]), expected(&[2]));
    }
    // Not psiblast.
    assert_eq!(
        archive_of(&command(Program::Blastp, &[]), &["6", "11"]),
        none
    );
}

// Review of PS15b-1, S1: psiblast's XML cuts each round's results before the round's PSSM, and
// psiblast's archive keeps the uncut lists (`BlastpApp::list_cut`), so these formats take a
// search of their own, the first requested format's first; but the archive after a format that
// cuts a copy of the lists after the PSSM shares its search, which keeps the uncut lists for it
// (LOSAT_X_PSIARCH, `BlastpApp::search_cuts`) where the options allow it
// (`BlastpArgs::archive_joins`). The groups of the archive are checked on the switch's state, so
// the test holds with `LOSAT_X_PSIARCH=0` too (each format's own cut).
#[test]
fn groups_follow_the_cuts_of_the_hit_lists() {
    let inputs = Inputs::new(&[], &[]);
    let command = |program, options: &[&str]| {
        validate(program, options)
            .unwrap()
            .command_alone(inputs)
            .unwrap()
    };
    let joins = crate::utils::xswitch::on("LOSAT_X_PSIARCH");
    let joined = |on: Vec<Vec<usize>>, off: Vec<Vec<usize>>| if joins { on } else { off };
    let psiblast = command(Program::Psiblast, &[]);
    assert_eq!(
        search_groups(&psiblast, &[6, 11], None),
        joined(vec![vec![0, 1]], vec![vec![0], vec![1]])
    );
    assert_eq!(
        search_groups(&psiblast, &[0, 6, 7, 11], None),
        joined(vec![vec![0, 1, 2, 3]], vec![vec![0, 1, 2], vec![3]])
    );
    assert_eq!(
        search_groups(&psiblast, &[11, 6], None),
        vec![vec![0], vec![1]]
    );
    assert_eq!(
        search_groups(&psiblast, &[6, 11, 18], None),
        vec![vec![0], vec![1, 2]]
    );
    assert_eq!(
        search_groups(&psiblast, &[8, 5], None),
        vec![vec![0], vec![1]]
    );
    assert_eq!(
        search_groups(&psiblast, &[6, 5, 7, 11, 8, 9, 10], None),
        joined(
            vec![vec![0, 2, 3, 4, 5, 6], vec![1]],
            vec![vec![0, 2, 4, 5, 6], vec![1], vec![3]]
        )
    );
    // With the hit list sizes: the tabular formats first, then by cut; the archive joins the
    // tabular format before it.
    let split = command(Program::Psiblast, &["-num_alignments", "1"]);
    assert_eq!(
        search_groups(&split, &[0, 5, 6, 11], None),
        joined(
            vec![vec![1], vec![2, 3], vec![0]],
            vec![vec![1], vec![2], vec![3], vec![0]]
        )
    );
    assert_eq!(
        search_groups(&split, &[0, 11, 5], None),
        vec![vec![1], vec![2], vec![0]]
    );
    // The rule's options: the archive joins the search at any number of rounds (Q-PSIARCH-ROUNDS=A,
    // the Owner's answer of 2026-12-15), those that write PSSM files too, keeps its own search
    // with a pattern and where one round saves its PSSM (which has no boundary check), and joins
    // the pairwise format 0 as outfmt 6 with `-line_length` (it saves the handler's lines of
    // `-outfmt 11` alone, Q-PSIARCH-H=A).
    let rounds = command(Program::Psiblast, &["-num_iterations", "2"]);
    assert_eq!(
        search_groups(&rounds, &[6, 11], None),
        joined(vec![vec![0, 1]], vec![vec![0], vec![1]])
    );
    let pssm_file = command(
        Program::Psiblast,
        &["-num_iterations", "2", "-out_pssm", "p.asn"],
    );
    assert_eq!(
        search_groups(&pssm_file, &[6, 11], None),
        joined(vec![vec![0, 1]], vec![vec![0], vec![1]])
    );
    let pattern = validate(Program::Psiblast, &["-num_iterations", "2"])
        .unwrap()
        .command_alone(inputs.phi_pattern(b"PA G"))
        .unwrap();
    let saved_round = command(
        Program::Psiblast,
        &["-out_pssm", "p.asn", "-save_pssm_after_last_round"],
    );
    for command in [&pattern, &saved_round] {
        assert_eq!(
            search_groups(command, &[6, 11], None),
            vec![vec![0], vec![1]]
        );
    }
    // The organism report (outfmt 18) keeps the lists as the archive does: the archive after it
    // shares its search whatever the rule (where the search makes a PSSM and the rule refuses, the
    // engine stops it before round 1 and the call runs it alone, `ArchiveShare::Alone`); an archive
    // first, and one round, share too. The groups are those of `=0`.
    let organisms = [
        (&rounds, &[18, 11][..], vec![vec![0, 1]]),
        (&pssm_file, &[18, 11], vec![vec![0, 1]]),
        (&pattern, &[18, 11], vec![vec![0, 1]]),
        (&saved_round, &[18, 11], vec![vec![0, 1]]),
        (&pattern, &[18, 11, 11], vec![vec![0, 1, 2]]),
        (&pattern, &[7, 18, 11], vec![vec![0], vec![1, 2]]),
        (&pattern, &[11, 18], vec![vec![0, 1]]),
        (&pattern, &[11, 18, 11], vec![vec![0, 1, 2]]),
    ];
    for (command, numbers, groups) in organisms {
        assert_eq!(search_groups(command, numbers, None), groups, "{numbers:?}");
    }
    // LOSAT Web takes its searches of the same producer (`web_adapter::search_groups`), its argv's
    // format leading its search: the archive after the organism report has its cut. The lead is
    // first in its search, and the cuts are taken in that order: the Web's psiblast run of format
    // 0 (its formats tabular first, the archive after 6 and 7) is one search where the archive
    // joins, and an archive given before format 0 joins format 0's search where format 0 leads,
    // where without a lead it comes first and keeps its own.
    {
        use crate::web_adapter::search_groups as web_groups;
        assert_eq!(
            web_groups(&pattern, &[18, 11, 11], Some(0)),
            vec![vec![0, 1, 2]]
        );
        assert_eq!(web_groups(&rounds, &[18, 11], Some(0)), vec![vec![0, 1]]);
        assert_eq!(web_groups(&pattern, &[11, 18], Some(0)), vec![vec![0, 1]]);
        assert_eq!(
            web_groups(&psiblast, &[6, 7, 11, 0], Some(3)),
            joined(vec![vec![3, 0, 1, 2]], vec![vec![3, 0, 1], vec![2]])
        );
        assert_eq!(
            web_groups(&psiblast, &[11, 0], Some(1)),
            joined(vec![vec![1, 0]], vec![vec![0], vec![1]])
        );
        assert_eq!(
            web_groups(&psiblast, &[11, 0], None),
            vec![vec![0], vec![1]]
        );
    }
    let one_round = command(
        Program::Psiblast,
        &["-num_iterations", "1", "-out_pssm", "p.asn"],
    );
    assert_eq!(search_groups(&one_round, &[18, 11], None), vec![vec![0, 1]]);
    let line_length = command(Program::Psiblast, &["-line_length", "80"]);
    for first in [0, 6] {
        assert_eq!(
            search_groups(&line_length, &[first, 11], None),
            joined(vec![vec![0, 1]], vec![vec![0], vec![1]]),
            "-line_length 80, [{first}, 11]"
        );
    }
    // BLASTP's lists are not cut: one search.
    let blastp = command(Program::Blastp, &[]);
    assert_eq!(
        search_groups(&blastp, &[6, 11, 5], None),
        vec![vec![0, 1, 2]]
    );
}

// The end of an archive that joined a search at rounds (its error, or its run alone) comes where
// `LOSAT_X_PSIARCH=0` runs the archive's own search: after the searches of the formats searched
// before it there (XML's between), and not before the search it joined (an archive before the
// first format that cuts keeps its own search, which runs first).
#[test]
fn the_joined_archives_end_where_their_own_search_runs() {
    let inputs = Inputs::new(&[], &[]);
    let command = |options: &[&str]| {
        validate(Program::Psiblast, options)
            .unwrap()
            .command_alone(inputs)
            .unwrap()
    };
    let rounds: &[&str] = &["-num_iterations", "2"];
    let split: &[&str] = &["-num_iterations", "2", "-num_alignments", "1"];
    // The options, the formats, the joined groups, the group joined, the archive, and the group
    // after which the archive ends.
    let cases: [(&[&str], &[i32], Vec<Vec<usize>>, usize, usize, usize); 6] = [
        (rounds, &[6, 11], vec![vec![0, 1]], 0, 1, 0),
        (rounds, &[6, 5, 11], vec![vec![0, 2], vec![1]], 0, 2, 1),
        (rounds, &[6, 11, 5], vec![vec![0, 1], vec![2]], 0, 1, 0),
        (
            rounds,
            &[6, 5, 7, 11, 8, 9, 10],
            vec![vec![0, 2, 3, 4, 5, 6], vec![1]],
            0,
            3,
            1,
        ),
        (rounds, &[11, 6, 11], vec![vec![0], vec![1, 2]], 1, 2, 1),
        (
            split,
            &[0, 5, 6, 11],
            vec![vec![1], vec![2, 3], vec![0]],
            1,
            3,
            1,
        ),
    ];
    for (options, numbers, groups, joined, archive, after) in cases {
        assert_eq!(
            archive_end_group(&command(options), numbers, &groups, joined, archive),
            after,
            "{options:?} {numbers:?}"
        );
    }
}

// Review of PS15b-1, S1: each report of a call of psiblast formats of other cuts is the command
// line's for its format alone, on the case of the rows `db.ps15b.pk.mts2.{5,8,9}` (NCBI BLAST+
// 2.17.0: outfmt 5 stops after round 2, where 8 has a round 3). The paths are the rows', from the
// package's directory (the tests' working directory).
#[test]
fn psiblast_formats_of_other_cuts_are_each_the_command_lines() {
    let options = [
        "-num_iterations",
        "3",
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    let search = validate(Program::Psiblast, &options).unwrap();
    let query_name = "tests/fasta/psiblast/ps5_pk.faa";
    let bytes = std::fs::read(query_name).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &bytes, b"").unwrap();
    let inputs = Inputs::database(&records, "tests/db_search/paja").named(query_name, "ignored");
    let alone = |outfmt: &str| {
        run_collect(&search, inputs, &[outfmt])
            .unwrap()
            .reports
            .remove(0)
            .bytes
    };
    // The command line's bytes: NCBI's frozen rows, with LOSAT's version (`losat_output_bytes`).
    for outfmt in ["5", "8"] {
        let ncbi = std::fs::read(format!(
            "tests/fixtures/db_search/db.ps15b.pk.mts2.{outfmt}.out"
        ))
        .unwrap();
        assert!(
            alone(outfmt) == crate::wording::losat_output_bytes(&ncbi).as_ref(),
            "-outfmt {outfmt} alone"
        );
    }
    for formats in [["6", "11"], ["11", "6"], ["8", "5"]] {
        let outcome = run_collect(&search, inputs, &formats).unwrap();
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            assert!(
                report.bytes == alone(outfmt),
                "{formats:?}: -outfmt {outfmt}"
            );
        }
    }
}

// The archive of a psiblast search of rounds that joins the search of the format before it
// (Q-PSIARCH-ROUNDS=A) writes NCBI BLAST+ 2.17.0's bytes, on the cases of the rows
// `db.html.ps.plain.f11` (NCBI ignores its `-html`: the bytes of the plain run),
// `db.ps15b.ploop.it3.11` (two queries: two rounds of the first, one of the second) and
// `db.sw.r2.fmt11`, after outfmt 6 and after format 0; the other report is its format's alone.
// The groups follow the switch's state, so the test holds with `LOSAT_X_PSIARCH=0` too.
#[test]
fn psiblast_archive_joined_over_rounds_is_ncbis() {
    let joined = if crate::utils::xswitch::on("LOSAT_X_PSIARCH") {
        vec![vec![0, 1]]
    } else {
        vec![vec![0], vec![1]]
    };
    let tk = "tests/fasta/psiblast/tk.faa";
    for (row, query_name, options) in [
        ("db.html.ps.plain.f11", tk, &["-num_iterations", "2"][..]),
        (
            "db.ps15b.ploop.it3.11",
            "tests/fasta/psiblast/ps15b_ploop_rnd.faa",
            &[
                "-num_iterations",
                "3",
                "-inclusion_ethresh",
                "0.005",
                "-evalue",
                "1",
            ],
        ),
        (
            "db.sw.r2.fmt11",
            tk,
            &["-num_iterations", "2", "-use_sw_tback"],
        ),
    ] {
        let search = validate(Program::Psiblast, options).unwrap();
        let (records, _) =
            crate::api::read_inputs(&search, &std::fs::read(query_name).unwrap(), b"").unwrap();
        let inputs =
            Inputs::database(&records, "tests/db_search/paja").named(query_name, "ignored");
        let ncbi = std::fs::read(format!("tests/fixtures/db_search/{row}.out")).unwrap();
        let ncbi = crate::wording::losat_output_bytes(&ncbi);
        let command = search.command_alone(inputs).unwrap();
        for (first, number) in [("6", 6), ("0", 0)] {
            let case = format!("{row}, [{first}, 11]");
            assert_eq!(
                search_groups(&command, &[number, 11], None),
                joined,
                "{case}"
            );
            let outcome = run_collect(&search, inputs, &[first, "11"]).unwrap();
            let alone = run_collect(&search, inputs, &[first])
                .unwrap()
                .reports
                .remove(0)
                .bytes;
            assert!(outcome.reports[0].bytes == alone, "{case}: -outfmt {first}");
            assert!(
                outcome.reports[1].bytes == ncbi.as_ref(),
                "{case}: the archive"
            );
        }
    }
}

// Review 3 of line DBID's a11 + s7dl merge, S1: blastn, tblastn and tblastx check each format of a
// call by its own command line's prefetch (`common::database::FormatBatches`), as blastp's
// formats are checked. The archive (outfmt 11), which NCBI writes in place of the prefetch, came
// after outfmt 6, whose batches prefetch, and took outfmt 6's: it was refused (its record
// `gb||LOCUSZ`, listed as `emb||LOCUSZ`, taken for loaded as itself). Outfmt 6 after the
// archive took the archive's batches, read one by one, and was refused (review 3's observation
// of the Web's groups, which write the argv's archive first). Each format alone is written, and
// each call's reports are the formats' own.
#[test]
fn each_format_of_a_call_is_checked_by_its_own_prefetch() {
    // `PROTEIN`, one codon for each residue.
    let nucleotide: Vec<u8> = PROTEIN
        .iter()
        .flat_map(|residue| match residue {
            b'A' => b"GCT",
            b'D' => b"GAT",
            b'E' => b"GAA",
            b'F' => b"TTT",
            b'G' => b"GGT",
            b'H' => b"CAT",
            b'I' => b"ATT",
            b'K' => b"AAA",
            b'L' => b"CTG",
            b'M' => b"ATG",
            b'N' => b"AAT",
            b'P' => b"CCG",
            b'Q' => b"CAG",
            b'R' => b"CGT",
            b'S' => b"TCT",
            b'T' => b"ACC",
            b'V' => b"GTT",
            b'Y' => b"TAT",
            other => unreachable!("{}", char::from(*other)),
        })
        .copied()
        .collect();
    let nucleotide = String::from_utf8(nucleotide).unwrap();
    let subject = format!(">emb||LOCUSZ e\n{nucleotide}\n>gb||LOCUSZ g\n{nucleotide}\n");
    let protein = format!(">q1\n{}\n", std::str::from_utf8(PROTEIN).unwrap());
    let nucleotide = format!(">q1\n{nucleotide}\n");
    for (program, query) in [
        (Program::Blastn, &nucleotide),
        (Program::Tblastn, &protein),
        (Program::Tblastx, &nucleotide),
    ] {
        let search = validate(program, &["-parse_deflines"]).unwrap();
        let (queries, subjects) =
            crate::api::read_inputs(&search, query.as_bytes(), subject.as_bytes()).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        let alone = |outfmt: &str| {
            run_collect(&search, inputs, &[outfmt])
                .unwrap_or_else(|error| panic!("{program:?} -outfmt {outfmt}: {error}"))
                .reports
                .remove(0)
                .bytes
        };
        for formats in [["6", "11"], ["11", "6"]] {
            let outcome = run_collect(&search, inputs, &formats)
                .unwrap_or_else(|error| panic!("{program:?} {formats:?}: {error}"));
            for (report, outfmt) in outcome.reports.iter().zip(formats) {
                assert!(
                    !report.bytes.is_empty(),
                    "{program:?} {formats:?}: {outfmt}"
                );
                assert!(
                    report.bytes == alone(outfmt),
                    "{program:?} {formats:?}: -outfmt {outfmt}"
                );
            }
        }
    }
}

/// A query of the case of `psiblast_formats_of_other_cuts_are_each_the_command_lines` whose
/// sequence has a hyphen and a digit: the reader's posts (`FastaRecord::warnings`) that the
/// first format of a search writes once and the archive keeps of its queries.
fn query_with_posts(path: &str) -> Vec<u8> {
    let text = std::fs::read(path).unwrap();
    let line = text.iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut posted = text[..line].to_vec();
    posted.extend_from_slice(b"M-1");
    posted.extend_from_slice(&text[line..]);
    posted
}

// LOSAT_X_PSIARCH: psiblast's archive after a format that cuts a copy of the lists after the
// round's PSSM shares that format's search, which keeps the lists before the cut for it. Each
// report of such a call is the one of its format alone (its own search), the archive included,
// at one, two and three rounds, where the cut drops subjects (`-max_target_seqs 2`), and with a
// query whose reader posts the first format writes.
#[test]
fn psiblast_archive_beside_formats_that_cut_after_the_pssm_is_its_own_searchs() {
    let query_name = "tests/fasta/psiblast/ps5_pk.faa";
    for (query, posts) in [
        (std::fs::read(query_name).unwrap(), false),
        (query_with_posts(query_name), true),
    ] {
        for iterations in ["1", "2", "3"] {
            let options = [
                "-num_iterations",
                iterations,
                "-inclusion_ethresh",
                "5",
                "-max_target_seqs",
                "2",
            ];
            let search = validate(Program::Psiblast, &options).unwrap();
            let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
            assert_eq!(!records[0].warnings.is_empty(), posts, "the reader's posts");
            let inputs =
                Inputs::database(&records, "tests/db_search/paja").named(query_name, "ignored");
            let alone = |outfmt: &str| {
                run_collect(&search, inputs, &[outfmt])
                    .unwrap()
                    .reports
                    .remove(0)
                    .bytes
            };
            for formats in [
                &["6", "11"][..],
                &["0", "11"],
                &["0", "6", "7", "11"],
                &["7", "11", "0"],
            ] {
                let outcome = run_collect(&search, inputs, formats).unwrap();
                for (report, outfmt) in outcome.reports.iter().zip(formats) {
                    assert!(
                        report.bytes == alone(outfmt),
                        "-num_iterations {iterations}, posts {posts}, {formats:?}: -outfmt {outfmt}"
                    );
                }
            }
        }
    }
}

/// Asserts that each report of `run_collect(search, inputs, formats)` for each list of `formats`
/// is the one of its format alone.
pub(super) fn each_report_is_its_formats_alone(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&[&str]],
    case: &str,
) {
    let alone = |outfmt: &str| {
        run_collect(search, inputs, &[outfmt])
            .unwrap()
            .reports
            .remove(0)
            .bytes
    };
    for &formats in formats {
        let outcome = run_collect(search, inputs, formats).unwrap();
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            assert!(
                report.bytes == alone(outfmt),
                "{case}, {formats:?}: -outfmt {outfmt}"
            );
        }
    }
}

// The rule of LOSAT_X_PSIARCH (`BlastpArgs::archive_joins`) on each side: the archive alone
// writes the handler's warning of `-line_length` or `-sorthits` for formats above 4, which format
// 0's handler does not, to the diagnostics and its messages (review rvP1a H1); after format 0 or
// outfmt 6 it joins their search at one round and saves that warning as alone
// (`HandlerLines`, Q-PSIARCH-H=A); at two rounds it shares the search while its own run would make
// the same PSSMs and runs alone from the first round boundary where it may not
// (`api::alone`). Each report is the one of its format alone.
#[test]
fn psiblast_archive_joins_where_the_rule_allows_and_each_report_stays_its_formats() {
    let joined = if crate::utils::xswitch::on("LOSAT_X_PSIARCH") {
        vec![vec![0, 1]]
    } else {
        vec![vec![0], vec![1]]
    };
    let query_name = "tests/fasta/psiblast/ps5_pk.faa";
    let query = std::fs::read(query_name).unwrap();
    let cut = ["-inclusion_ethresh", "5", "-max_target_seqs", "2"];
    for (options, warning) in [
        (
            &["-line_length", "80"][..],
            Some(&b"-line_length is not applicable"[..]),
        ),
        (
            &["-sorthits", "1"],
            Some(b"-sorthits is ignored for output formats > 4"),
        ),
        (&["-num_iterations", "2"], None),
    ] {
        let options: Vec<&str> = options.iter().chain(&cut).copied().collect();
        let search = validate(Program::Psiblast, &options).unwrap();
        let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
        let inputs =
            Inputs::database(&records, "tests/db_search/paja").named(query_name, "ignored");
        // The archive joins the search of format 0 and of outfmt 6 (the groups follow the
        // switch's state).
        let command = search.command_alone(inputs).unwrap();
        for first in [0, 6] {
            assert_eq!(
                search_groups(&command, &[first, 11], None),
                joined,
                "{options:?}, [{first}, 11]"
            );
        }
        if let Some(warning) = warning {
            let holds = |bytes: &[u8]| bytes.windows(warning.len()).any(|window| window == warning);
            let archive = run_collect(&search, inputs, &["11"]).unwrap();
            // The ASN.1 text breaks the message's long string over two lines (the line break
            // before a space), so the archive is read with its line breaks taken out.
            let unbroken: Vec<u8> = archive.reports[0]
                .bytes
                .iter()
                .copied()
                .filter(|&byte| byte != b'\n')
                .collect();
            assert!(
                holds(&unbroken),
                "{options:?}: the archive alone saves the handler's warning"
            );
            assert!(
                holds(&archive.diagnostics),
                "{options:?}: the archive alone writes the handler's warning"
            );
            let pairwise = run_collect(&search, inputs, &["0"]).unwrap();
            assert!(
                !holds(&pairwise.diagnostics),
                "{options:?}: format 0's handler writes no such warning"
            );
        }
        each_report_is_its_formats_alone(
            &search,
            inputs,
            &[&["0", "11"], &["6", "11"], &["0", "6", "7", "11"]],
            &format!("{options:?}"),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
// The archive that shares a psiblast search at rounds (LOSAT_X_PSIARCH) stops where its own run
// reads another next PSSM than the search's first format (`psi_round::archives_at_boundary`): on `xpP vpP`, the runs of outfmt 8 and of the archive load
// one by one, where gi|5201|ref|NP_100001.1| answers vpP's ref|NP_100001| weakly, and outfmt 6's
// and 0's prefetch gives each its own sequence, so after round 1 the formats of the runs that read
// another next PSSM search the later rounds as a line of their own (`psi_round::RoundLine`), the
// archive leaving with outfmt 8 or alone, beside outfmt 6 or 0, and also with outfmt 8 in the
// first line (`[8, 6, 11]`). Each report of the call, the archive first in the list too (a search of its own),
// is the one of its format alone, at two rounds and three, with one query and two; the archive stops
// at round 1's boundary and runs alone (`psi_round`'s test
// `an_archive_stops_where_its_own_run_makes_another_pssm`).
#[test]
fn psiblast_archive_of_a_line_of_rounds_apart_is_its_formats_alone() {
    let database = "tests/db_search/multidb/xpP tests/db_search/multidb/vpP";
    for iterations in ["2", "3"] {
        let search = validate(Program::Psiblast, &["-num_iterations", iterations]).unwrap();
        for query_name in [
            "tests/db_search/multidb/pq_1.faa",
            "tests/db_search/multidb/pq_11.faa",
        ] {
            let query = std::fs::read(query_name).unwrap();
            let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
            let inputs = Inputs::database(&records, database).named(query_name, "ignored");
            each_report_is_its_formats_alone(
                &search,
                inputs,
                &[
                    &["11", "6"],
                    &["6", "11"],
                    &["6", "8", "11"],
                    &["8", "6", "11"],
                    &["6", "11", "8"],
                    &["0", "6", "7", "11"],
                ],
                &format!("-num_iterations {iterations}, {query_name}"),
            );
        }
    }
}

// review rvP1a H2: a psiblast archive of a PSSM round without a database (`-subject`, rounds after
// the first) is an error; the archive shares the search of the other formats (Q-PSIARCH-ROUNDS=A)
// and fails alone at round 2 (`FormatRefusal::FailsAlone`, `api::alone`), so the other formats
// of the call run to their end and write the bytes of their format alone, the archive holds the
// bytes of its round 1 that its own run writes before the error, and the call fails with the
// archive's error. The case of the rows `ps.subj.it.it3.tk.*`.
#[test]
fn psiblast_archive_that_fails_leaves_the_other_formats_whole() {
    let search = validate(Program::Psiblast, &["-num_iterations", "3"]).unwrap();
    let (query_name, subject_name) = ("tests/fasta/psiblast/tk.faa", "tests/fasta/PajaWSV.faa");
    let (queries, subjects) = crate::api::read_inputs(
        &search,
        &std::fs::read(query_name).unwrap(),
        &std::fs::read(subject_name).unwrap(),
    )
    .unwrap();
    let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
    let error = run_collect(&search, inputs, &["11"]).unwrap_err();
    let six = run_collect(&search, inputs, &["6"])
        .unwrap()
        .reports
        .remove(0)
        .bytes;
    let (mut tabular, mut archive, mut diagnostics) = (Vec::new(), Vec::new(), Vec::new());
    let joined_error = run(
        &search,
        inputs,
        &mut [("6", &mut tabular), ("11", &mut archive)],
        &mut diagnostics,
    )
    .unwrap_err();
    assert_eq!(joined_error.to_string(), error.to_string());
    assert!(tabular == six, "the tabular report is -outfmt 6's alone");
    // What the archive's own run writes before its error is round 1's archive.
    let (mut archive_alone, mut alone_diagnostics) = (Vec::new(), Vec::new());
    let alone_error = run(
        &search,
        inputs,
        &mut [("11", &mut archive_alone)],
        &mut alone_diagnostics,
    )
    .unwrap_err();
    assert_eq!(alone_error.to_string(), error.to_string());
    assert!(
        archive == archive_alone,
        "the archive holds the bytes of its own run's round 1"
    );
}

// The archive of a `-subject` search at two rounds shares the search of the other formats
// (Q-PSIARCH-ROUNDS=A). With two subjects (the row `db.ps15b.subj.tk.it2.11`, NCBI's exit status
// 3) it fails alone at round 2: the call's error is the archive's (NCBI's, in LOSAT's words), the
// other formats are whole, and the archive holds the bytes of its own run, NCBI's archive of
// round 1. Where round 1 finds nothing there is no round 2: the call ends without an error, and
// each report is its format's alone.
#[test]
fn psiblast_archive_joined_against_subjects_at_two_rounds() {
    let search = validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    let (query_name, subject_name) = (
        "tests/fasta/psiblast/tk.faa",
        "tests/fasta/psiblast/ps5_subj_two.faa",
    );
    let (queries, subjects) = crate::api::read_inputs(
        &search,
        &std::fs::read(query_name).unwrap(),
        &std::fs::read(subject_name).unwrap(),
    )
    .unwrap();
    let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
    let (mut archive_alone, mut diagnostics) = (Vec::new(), Vec::new());
    let error = run(
        &search,
        inputs,
        &mut [("11", &mut archive_alone)],
        &mut diagnostics,
    )
    .unwrap_err()
    .to_string();
    let row = "tests/fixtures/db_search/db.ps15b.subj.tk.it2.11";
    let ncbi_error = std::fs::read_to_string(format!("{row}.err")).unwrap();
    assert_eq!(
        error,
        crate::wording::losat_text(&ncbi_error),
        "NCBI's error, in LOSAT's words"
    );
    let ncbi = std::fs::read(format!("{row}.out")).unwrap();
    assert!(
        archive_alone == crate::wording::losat_output_bytes(&ncbi).as_ref(),
        "the archive alone: NCBI's archive of round 1"
    );
    for formats in [&["6", "11"][..], &["0", "6", "7", "11"]] {
        let mut writers: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
        let joined_error = {
            let mut reports: Vec<(&str, &mut (dyn Write + Send))> = formats
                .iter()
                .copied()
                .zip(writers.iter_mut())
                .map(|(outfmt, writer)| (outfmt, writer as &mut (dyn Write + Send)))
                .collect();
            run(&search, inputs, &mut reports, &mut Vec::new()).unwrap_err()
        };
        assert_eq!(joined_error.to_string(), error, "{formats:?}");
        for (bytes, &outfmt) in writers.iter().zip(formats) {
            let own = match outfmt {
                "11" => archive_alone.clone(),
                _ => {
                    run_collect(&search, inputs, &[outfmt])
                        .unwrap()
                        .reports
                        .remove(0)
                        .bytes
                }
            };
            assert!(*bytes == own, "{formats:?}: -outfmt {outfmt}");
        }
    }
    let search = validate(
        Program::Psiblast,
        &["-num_iterations", "2", "-evalue", "1e-50"],
    )
    .unwrap();
    let (query_name, subject_name) = ("tests/fasta/psiblast/rnd.faa", "tests/fasta/PajaWSV.faa");
    let (queries, subjects) = crate::api::read_inputs(
        &search,
        &std::fs::read(query_name).unwrap(),
        &std::fs::read(subject_name).unwrap(),
    )
    .unwrap();
    let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
    let outcome = run_collect(&search, inputs, &["6"]).unwrap();
    assert!(outcome.hsps.is_empty(), "round 1 finds nothing");
    each_report_is_its_formats_alone(
        &search,
        inputs,
        &[&["6", "11"], &["7", "11"]],
        "round 1 finds nothing",
    );
}

// review P2 L3 (D-F1-3): the archive of a PSSM query (`-in_pssm`) or of an alignment's master
// (`-in_msa`) against `-subject` is an error at one round too (the rows `db.ps15b.pssm.tk.sub.11`
// and `db.ps15b.msa.sub.11`), so it keeps its own search (`BlastpArgs::archive_joins`) on either
// state of the switch: outfmt 6 runs to its end, each writer of `run` with [6, 11] holds the bytes
// of its format alone, and the call's error is the archive's own.
#[test]
fn psiblast_archive_of_a_pssm_query_against_subjects_keeps_its_own_search() {
    // Removed with the PSSM when the test ends, passed or failed.
    let dir = crate::utils::test_dir::TempDir::unique("run-tests-pssm");
    let pssm = dir.join("ps4_tk_paja.asn");
    let mut inflated = Vec::new();
    std::io::Read::read_to_end(
        &mut flate2::read::GzDecoder::new(
            std::fs::read("tests/fixtures/pssm/ps4_tk_paja.asn.gz")
                .unwrap()
                .as_slice(),
        ),
        &mut inflated,
    )
    .unwrap();
    std::fs::write(&pssm, inflated).unwrap();
    let msa = std::path::Path::new("tests/fixtures/msa/ps6_b_db_0.aln");
    let subject_name = "tests/fasta/PajaWSV.faa";
    let subjects = crate::api::read_fasta(
        Program::Psiblast,
        crate::api::Role::Subject,
        &std::fs::read(subject_name).unwrap(),
    )
    .unwrap();
    let search = validate(Program::Psiblast, &[]).unwrap();
    for (inputs, case) in [
        (Inputs::pssm(&pssm, &subjects), "-in_pssm"),
        (Inputs::msa(msa, &subjects), "-in_msa"),
    ] {
        let inputs = inputs.named("ignored", subject_name);
        let command = search.command_alone(inputs).unwrap();
        assert_eq!(
            search_groups(&command, &[6, 11], None),
            vec![vec![0], vec![1]],
            "{case}: two searches"
        );
        let alone = |outfmt: &str| {
            let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
            let result = run(
                &search,
                inputs,
                &mut [(outfmt, &mut report)],
                &mut diagnostics,
            );
            (report, result.map_err(|error| error.to_string()))
        };
        let (tabular_alone, tabular_result) = alone("6");
        assert_eq!(tabular_result, Ok(()), "{case}: -outfmt 6 alone");
        assert!(
            !tabular_alone.is_empty(),
            "{case}: -outfmt 6 alone has rows"
        );
        let (archive_alone, archive_result) = alone("11");
        assert!(archive_result.is_err(), "{case}: -outfmt 11 alone fails");
        let (mut tabular, mut archive, mut diagnostics) = (Vec::new(), Vec::new(), Vec::new());
        let result = run(
            &search,
            inputs,
            &mut [("6", &mut tabular), ("11", &mut archive)],
            &mut diagnostics,
        );
        assert_eq!(
            result.map_err(|error| error.to_string()),
            archive_result,
            "{case}: the call's error is the archive's"
        );
        assert!(tabular == tabular_alone, "{case}: -outfmt 6 is its alone");
        assert!(archive == archive_alone, "{case}: -outfmt 11 is its alone");
    }
}

// review P2 L4: joined calls of ranges, `-query_loc` against a database and `-query_loc` with
// `-subject_loc` against `-subject`, where the cut drops subjects (`-max_target_seqs 2`): the
// search shifts the copy of the lists that the archive writes into the records' coordinates as it
// shifts the cut lists (`shift_hsp_to_records`), so each report of [6, 11] is its format's alone.
#[test]
fn psiblast_archive_joined_with_ranges_is_its_formats_alone() {
    let joined = if crate::utils::xswitch::on("LOSAT_X_PSIARCH") {
        vec![vec![0, 1]]
    } else {
        vec![vec![0], vec![1]]
    };
    let query_name = "tests/fasta/psiblast/ps5_pk.faa";
    let database = validate(
        Program::Psiblast,
        &["-query_loc", "101-600", "-max_target_seqs", "2"],
    )
    .unwrap();
    let (queries, _) =
        crate::api::read_inputs(&database, &std::fs::read(query_name).unwrap(), b"").unwrap();
    let database_inputs =
        Inputs::database(&queries, "tests/db_search/paja").named(query_name, "ignored");
    let (subject_query_name, subject_name) =
        ("tests/fasta/psiblast/tk.faa", "tests/fasta/PajaWSV.faa");
    let subject = validate(
        Program::Psiblast,
        &[
            "-query_loc",
            "21-380",
            "-subject_loc",
            "51-400",
            "-max_target_seqs",
            "2",
        ],
    )
    .unwrap();
    let (subject_queries, subjects) = crate::api::read_inputs(
        &subject,
        &std::fs::read(subject_query_name).unwrap(),
        &std::fs::read(subject_name).unwrap(),
    )
    .unwrap();
    let subject_inputs =
        Inputs::new(&subject_queries, &subjects).named(subject_query_name, subject_name);
    for (search, inputs, case) in [
        (&database, database_inputs, "-query_loc, -db"),
        (
            &subject,
            subject_inputs,
            "-query_loc -subject_loc, -subject",
        ),
    ] {
        let command = search.command_alone(inputs).unwrap();
        assert_eq!(search_groups(&command, &[6, 11], None), joined, "{case}");
        each_report_is_its_formats_alone(search, inputs, &[&["6", "11"]], case);
    }
}

// A call that writes outfmt 5 beside the pairwise report, under a `-query_loc` range that skips no
// input record: the database sequence `gi|91008|lcl|kcd8` of `kb12c/kcp`, whose display id is the
// second batch's query `lcl|kcd8`, has its own title on outfmt 0's description line, as alone.
#[test]
fn blastp_outfmt_0_beside_5_names_a_hit_itself_not_a_later_batchs_query() {
    let search = validate(
        Program::Blastp,
        &[
            "-evalue",
            "1e-10",
            "-parse_deflines",
            "-query_loc",
            "11-120",
        ],
    )
    .unwrap();
    // A first record of 10,200 letters fills blastp's first batch (10,000 letters), so the
    // query of `qpp_disp_1.faa` (160 letters) is the second batch's; no record is shorter than
    // the range's start.
    let amino = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = 2011u32;
    let filler: Vec<u8> = (0..10_200)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            amino[(state >> 16) as usize % amino.len()]
        })
        .collect();
    let mut query = b">lcl|kcfill filler\n".to_vec();
    for line in filler.chunks(60) {
        query.extend_from_slice(line);
        query.push(b'\n');
    }
    query.extend_from_slice(&std::fs::read("tests/db_search/kb12c/qpp_disp_1.faa").unwrap());
    let (queries, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
    assert_eq!(queries.len(), 2);
    let inputs =
        Inputs::database(&queries, "tests/db_search/kb12c/kcp").named("qpp_fill.faa", "ignored");
    let command = search.command_alone(inputs).unwrap();
    assert_eq!(search_groups(&command, &[0, 5], None), vec![vec![0, 1]]);
    let outcome = run_collect(&search, inputs, &["0", "5"]).unwrap();
    let pairwise = String::from_utf8_lossy(&outcome.reports[0].bytes);
    assert!(
        pairwise.contains("\nkcd8 kc12c disp subject "),
        "the description line of gi|91008|lcl|kcd8 is the sequence's own: {pairwise}"
    );
    each_report_is_its_formats_alone(&search, inputs, &[&["0", "5"]], "blastp -query_loc");
}

// NCBI's scope of a query batch holds the records that `-query_loc` skips
// (`blast_fasta_input.cpp:395, 450-453`), so the description line of `gi|91008|lcl|kcd8`, whose
// display id is the skipped record `lcl|kcd8`, takes that record's title in PSIBLAST
// (`SeenRun::skipped`), but not in BLASTN, BLASTP (rows `db.x73.bp.disp.skip.ql.*`), BLASTX,
// TBLASTN and TBLASTX, whose lines show the sequence's own title.
#[test]
fn programs_describe_a_sequence_by_the_query_record_that_the_range_skips_or_as_itself() {
    // The title of the database sequence (`tests/db_search/x76/{kcp,kcn}.fa`, the same records).
    const OWN: &str = "\nkcd8 kc12c disp subject ";
    for (program, range, query, database, line) in [
        (Program::Blastx, "41-400", "qnn_skip_1.fna", "kcp", OWN),
        (Program::Tblastn, "11-120", "qpp_skip_1.faa", "kcn", OWN),
        (Program::Blastn, "41-400", "qnn_skip_1.fna", "kcn", OWN),
        (Program::Tblastx, "41-400", "qnn_skip_1.fna", "kcn", OWN),
    ] {
        let options = ["-evalue", "1e-10", "-parse_deflines", "-query_loc", range];
        let search = validate(program, &options).unwrap();
        let query = format!("tests/db_search/kb12c/{query}");
        let (queries, _) =
            crate::api::read_inputs(&search, &std::fs::read(&query).unwrap(), b"").unwrap();
        let database = format!("tests/db_search/kb12c/{database}");
        let inputs = Inputs::database(&queries, &database).named(&query, "ignored");
        let outcome = run_collect(&search, inputs, &["0"]).unwrap();
        let pairwise = String::from_utf8_lossy(&outcome.reports[0].bytes);
        assert!(pairwise.contains(line), "{program:?}: {pairwise}");
    }
}

// Several queries searched by two threads, and a PHI-BLAST search (whose archive keeps its own
// search, `BlastpArgs::archive_joins`): each report of a call with the archive is the one of its
// format alone.
#[test]
fn psiblast_archive_beside_other_formats_of_several_queries_and_of_a_pattern() {
    let options = ["-max_target_seqs", "2", "-num_threads", "2"];
    let search = validate(Program::Psiblast, &options).unwrap();
    let query_name = "tests/fasta/psiblast/q4c_tk_pol.faa";
    let (queries, _) =
        crate::api::read_inputs(&search, &std::fs::read(query_name).unwrap(), b"").unwrap();
    assert!(queries.len() > 1, "several queries");
    let inputs = Inputs::database(&queries, "tests/db_search/paja").named(query_name, "ignored");
    each_report_is_its_formats_alone(
        &search,
        inputs,
        &[&["6", "11"], &["0", "6", "7", "11"]],
        "two threads",
    );
    // The case of the rows `db.ak.ps.phi.ds55.long.*`.
    let search = validate(Program::Psiblast, &["-max_target_seqs", "1"]).unwrap();
    let query_name = "tests/db_search/aliaskeys/q_hba_long.faa";
    let (queries, _) =
        crate::api::read_inputs(&search, &std::fs::read(query_name).unwrap(), b"").unwrap();
    let pattern = std::fs::read("tests/fixtures/phi/gkvg.pat").unwrap();
    let inputs = Inputs::database(&queries, "tests/db_search/taxfilter/tfp")
        .named(query_name, "ignored")
        .phi_pattern(&pattern);
    each_report_is_its_formats_alone(&search, inputs, &[&["6", "11"]], "-phi_pattern");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712
// Line WUX's WUX-PHI-QIDX (decision D-78-Q1): a record without letters before a query joins its
// PHI-BLAST batch, whose results NCBI's reports name by that record (rows `db.phi.e1.*`: `Query=
// e1 empty`, `Length=0`, outfmt 6's `qseqid` e1). Each record names the query of its outfmt 6 row,
// with that query's length, and counts its rank among that query's records. At the default E value
// the batch has HSPs (`db.phi.e1.10f`: 27 rows of e1); with `-evalue 1e-3` (`db.phi.e1.0`) it has
// none.
#[test]
fn a_phi_batch_has_its_records_under_its_first_query() {
    let search = validate(Program::Psiblast, &["-num_iterations", "1"]).unwrap();
    let query_name = "tests/fasta/psiblast/ps8_e1_q3.faa";
    let (queries, _) =
        crate::api::read_inputs(&search, &std::fs::read(query_name).unwrap(), b"").unwrap();
    assert_eq!(queries.len(), 4);
    assert!(queries[0].seq().is_empty(), "e1 has no letters");
    let pattern = std::fs::read("tests/fixtures/phi/c2c.pat").unwrap();
    let inputs = Inputs::database(&queries, "tests/db_search/paja")
        .named(query_name, "ignored")
        .phi_pattern(&pattern);
    let outcome = run_collect(&search, inputs, &["6"]).unwrap();
    let rows: Vec<&[u8]> = outcome.reports[0]
        .bytes
        .split(|&byte| byte == b'\n')
        .filter(|line| line.contains(&b'\t'))
        .collect();
    assert_eq!(rows.len(), outcome.hsps.len());
    for (record, row) in outcome.hsps.iter().zip(&rows) {
        let qseqid = row.split(|&byte| byte == b'\t').next().unwrap();
        assert_eq!(
            record.query_id.as_bytes(),
            qseqid,
            "record {}",
            record.index
        );
        assert_eq!(record.query_id.as_bytes(), queries[record.q_idx].shown_id());
        assert_eq!(record.query_length, queries[record.q_idx].seq().len());
        assert!(record.occurrence.is_some(), "record {}", record.index);
    }
    let first = outcome.hsps.iter().filter(|record| record.q_idx == 0);
    assert!(first.clone().count() > 0, "e1's batch has HSPs");
    assert!(first.clone().all(|record| record.query_length == 0));
    assert!(outcome.hsps.iter().all(|record| record.q_idx != 1));
    for q_idx in 0..queries.len() {
        let ranks: Vec<usize> = outcome
            .hsps
            .iter()
            .filter(|record| record.q_idx == q_idx)
            .map(|record| record.rank)
            .collect();
        assert_eq!(ranks, (0..ranks.len()).collect::<Vec<_>>(), "query {q_idx}");
    }
    // With `-query_loc` the length of each record is the interval's as given, as its `qlen`: 100
    // for e1 too, which has no letters (NCBI BLAST+ 2.17.0 writes 100). The first two records alone:
    // letters 1 to 100 of the third do not hold the pattern, which ends the run with an error.
    let search = validate(
        Program::Psiblast,
        &["-num_iterations", "1", "-query_loc", "1-100"],
    )
    .unwrap();
    let inputs = Inputs::database(&queries[..2], "tests/db_search/paja")
        .named(query_name, "ignored")
        .phi_pattern(&pattern);
    let outcome = run_collect(&search, inputs, &["6 qseqid qlen"]).unwrap();
    let report = std::str::from_utf8(&outcome.reports[0].bytes).unwrap();
    let rows: Vec<&str> = report.lines().filter(|line| line.contains('\t')).collect();
    let records: Vec<String> = outcome
        .hsps
        .iter()
        .map(|record| {
            let id = String::from_utf8_lossy(record.query_id.as_bytes());
            format!("{id}\t{}", record.query_length)
        })
        .collect();
    assert_eq!(rows, records);
    assert!(outcome.hsps.iter().any(|record| record.q_idx == 0));
    assert!(outcome.hsps.iter().all(|record| record.query_length == 100));
}

#[test]
fn a_self_search_gives_one_hsp_with_its_rows_and_sections() {
    let (query, subject) = one_protein();
    let search = validate(Program::Blastp, &[]).unwrap();
    let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6", "0"]).unwrap();
    assert_eq!(outcome.reports.len(), 2);
    assert_eq!(outcome.reports[0].outfmt, "6");
    assert_eq!(outcome.reports[1].outfmt, "0");
    assert!(
        outcome.diagnostics.is_empty(),
        "{:?}",
        String::from_utf8_lossy(&outcome.diagnostics)
    );
    assert_eq!(outcome.hsps.len(), 1);
    let hsp = &outcome.hsps[0];
    assert_eq!((hsp.index, hsp.q_idx, hsp.s_idx, hsp.rank), (0, 0, 0, 0));
    assert_eq!(
        (hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end),
        (1, 66, 1, 66)
    );
    assert!(hsp.bit_score > 100.0);
    assert!(hsp.e_value < 1e-30);
    assert_eq!(
        hsp.query_aligned.as_deref(),
        Some(std::str::from_utf8(PROTEIN).unwrap())
    );
    // The row in outfmt 6 is the report's one line; the section in outfmt 0 starts at
    // the score line and the heading at the defline.
    let row = outcome.reports[0].spans[0].clone().unwrap();
    let tabular = &outcome.reports[0].bytes;
    assert_eq!(&tabular[row.clone()], tabular.as_slice());
    assert!(tabular.ends_with(b"\n"));
    assert_eq!(tabular.iter().filter(|&&b| b == b'\n').count(), 1);
    let section = outcome.reports[1].spans[0].clone().unwrap();
    let pairwise = &outcome.reports[1].bytes;
    assert!(pairwise[section].starts_with(b" Score ="));
    let heading = outcome.reports[1].subject_headings[0].clone().unwrap();
    assert!(pairwise[heading].starts_with(b">"));
    assert!(outcome.reports[0].subject_headings[0].is_none());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1941-1984
// Line WQA item D63-sh1, L4 of review R-2271g: an alignment whose heading throws leaves NCBI's
// `previousId`, so the next one whose id `Match`es that of the one shown before it has no heading:
// its range is that of the heading above it, not the empty one of the subject that threw (as it
// was).
#[test]
fn an_hsp_without_a_heading_after_one_not_shown_has_the_range_of_the_heading_above_it() {
    let subject = |id: &[u8], title: &[u8], length: usize| {
        [b">", id, b" ", title, b"\n", &PROTEIN[..length], b"\n"].concat()
    };
    let query = [b">q\n", PROTEIN, b"\n"].concat();
    let search = validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let subjects = [
        subject(b"pdb|1ABC|A", b"one", 66),
        subject(b"gb|AB999998.1|", b"Bad \x81 name", 58),
        subject(b"pdb|1ABC|", b"three", 50),
    ]
    .concat();
    let (queries, subjects) = crate::api::read_inputs(&search, &query, &subjects).unwrap();
    let outcome = run_collect(&search, Inputs::new(&queries, &subjects), &["0"]).unwrap();
    let shown: Vec<usize> = outcome.hsps.iter().map(|hsp| hsp.s_idx).collect();
    assert_eq!(shown, [0, 1, 2]);
    let report = &outcome.reports[0];
    let skipped = report.spans[1].clone().unwrap();
    assert!(report.bytes[skipped].ends_with(b"...alignment skipped\n"));
    assert!(report.subject_headings[1].clone().unwrap().is_empty());
    for hsp in [0, 2] {
        assert!(report.bytes[report.spans[hsp].clone().unwrap()].starts_with(b" Score ="));
    }
    let heading = report.subject_headings[0].clone().unwrap();
    assert_eq!(&report.bytes[heading], b">1ABC_A one\nLength=66\n\n");
    assert_eq!(report.subject_headings[2], report.subject_headings[0]);
}

// The same in BLASTP, which shows every subject as itself: `pdb|1ABC|` is another record than
// `pdb|1ABC|A`, with a heading of its own.
#[test]
fn a_subject_after_one_not_shown_has_the_range_of_its_own_heading() {
    let subject = |id: &[u8], title: &[u8], length: usize| {
        [b">", id, b" ", title, b"\n", &PROTEIN[..length], b"\n"].concat()
    };
    let query = [b">q\n", PROTEIN, b"\n"].concat();
    let search = validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subjects = [
        subject(b"pdb|1ABC|A", b"one", 66),
        subject(b"gb|AB999998.1|", b"Bad \x81 name", 58),
        subject(b"pdb|1ABC|", b"three", 50),
    ]
    .concat();
    let (queries, subjects) = crate::api::read_inputs(&search, &query, &subjects).unwrap();
    let outcome = run_collect(&search, Inputs::new(&queries, &subjects), &["0"]).unwrap();
    let shown: Vec<usize> = outcome.hsps.iter().map(|hsp| hsp.s_idx).collect();
    assert_eq!(shown, [0, 1, 2]);
    let report = &outcome.reports[0];
    let skipped = report.spans[1].clone().unwrap();
    assert!(report.bytes[skipped].ends_with(b"...alignment skipped\n"));
    assert!(report.subject_headings[1].clone().unwrap().is_empty());
    for hsp in [0, 2] {
        assert!(report.bytes[report.spans[hsp].clone().unwrap()].starts_with(b" Score ="));
    }
    let heading = report.subject_headings[0].clone().unwrap();
    assert_eq!(&report.bytes[heading], b">1ABC_A one\nLength=66\n\n");
    let own = report.subject_headings[2].clone().unwrap();
    let own = String::from_utf8_lossy(&report.bytes[own]);
    assert!(
        own.starts_with(">1ABC") && own.ends_with(" three\nLength=50\n\n"),
        "{own}"
    );
}

#[test]
fn two_searches_give_each_format_its_own_report_and_records_from_the_first() {
    let (query, subject) = one_protein();
    let search = validate(Program::Blastp, &["-num_alignments", "1"]).unwrap();
    let outcome = run_collect(&search, Inputs::new(&query, &subject), &["0", "6"]).unwrap();
    assert_eq!(outcome.reports[0].outfmt, "0");
    assert_eq!(outcome.reports[1].outfmt, "6");
    assert_eq!(outcome.hsps.len(), 1);
    // The records come from the tabular search: a row in report 1, no section in report
    // 0 (another search).
    assert!(outcome.reports[1].spans[0].is_some());
    assert_eq!(outcome.reports[0].spans, [None]);
    // The same bytes as the formats searched alone.
    let alone = run_collect(&search, Inputs::new(&query, &subject), &["0"]).unwrap();
    assert_eq!(alone.reports[0].bytes, outcome.reports[0].bytes);
}

#[test]
fn the_run_writes_to_the_callers_outputs_and_the_errors_are_the_command_lines() {
    let (query, subject) = one_protein();
    let search = validate(Program::Blastp, &[]).unwrap();
    let mut report = Vec::new();
    let mut diagnostics = Vec::new();
    run(
        &search,
        Inputs::new(&query, &subject),
        &mut [("6", &mut report)],
        &mut diagnostics,
    )
    .unwrap();
    let collected = run_collect(&search, Inputs::new(&query, &subject), &["6"]).unwrap();
    assert_eq!(report, collected.reports[0].bytes);
    assert!(diagnostics.is_empty());
    // A format the command line rejects fails before any search, as does a call without one.
    let error = run_collect(&search, Inputs::new(&query, &subject), &["99"]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    let error = run_collect(&search, Inputs::new(&query, &subject), &[]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    // An engine error is the command line's message.
    let empty: Vec<FastaRecord> = Vec::new();
    let error = run_collect(&search, Inputs::new(&query, &empty), &["6"]).unwrap_err();
    assert!(matches!(error, Error::Search(_)), "{error}");
    assert!(error.to_string().contains("Empty sequence list"), "{error}");
}

/// `PROTEIN` back-translated, one codon per residue: a nucleotide sequence for the programs whose
/// query or subjects are nucleotides.
fn coding_sequence() -> Vec<u8> {
    PROTEIN
        .iter()
        .flat_map(|residue| -> &[u8] {
            match residue {
                b'A' => b"GCT",
                b'R' => b"CGT",
                b'N' => b"AAT",
                b'D' => b"GAT",
                b'Q' => b"CAA",
                b'E' => b"GAA",
                b'G' => b"GGT",
                b'H' => b"CAT",
                b'I' => b"ATT",
                b'L' => b"CTG",
                b'K' => b"AAA",
                b'M' => b"ATG",
                b'F' => b"TTT",
                b'P' => b"CCG",
                b'S' => b"TCT",
                b'T' => b"ACC",
                b'V' => b"GTT",
                b'Y' => b"TAT",
                other => panic!("no codon for {}", char::from(*other)),
            }
            .as_slice()
        })
        .copied()
        .collect()
}

/// A query and a subject of `program`, each the AsnA part (`PROTEIN`) or its coding sequence.
fn self_pair(program: Program) -> (Vec<FastaRecord>, Vec<FastaRecord>) {
    let dna = coding_sequence();
    let (query, subject): (&[u8], &[u8]) = match program {
        Program::Blastn | Program::Tblastx => (&dna, &dna),
        Program::Blastx => (&dna, PROTEIN),
        Program::Tblastn => (PROTEIN, &dna),
        _ => (PROTEIN, PROTEIN),
    };
    (
        vec![FastaRecord::new("Query_1", b"q", query)],
        vec![FastaRecord::new("Subject_1", b"s", subject)],
    )
}

/// The addresses of the letters of `rows`.
fn letters_at<'a>(rows: impl IntoIterator<Item = &'a Option<String>>) -> Vec<*const u8> {
    rows.into_iter()
        .map(|row| row.as_ref().expect("an aligned row").as_ptr())
        .collect()
}

// A record's aligned rows are the hit's own letters, not a copy: `run_collect` and `run_batches`
// hold the rows of an HSP once when they make the records. For that the search must have dropped
// its own reference to the hit list when it ends, in each of the six programs.
#[test]
fn the_records_take_the_rows_of_the_hit_lists() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ] {
        let name = program.name();
        let (query, subject) = self_pair(program);
        let inputs = Inputs::new(&query, &subject).subject_rows(true);
        let search = validate(program, &[]).unwrap();
        let mut diagnostics: Vec<u8> = Vec::new();
        let mut start =
            CallStart::new(&search, inputs, &["6", "0"], None, &mut diagnostics).unwrap();
        let mut log = start.take_log();
        let (_, threads, _, queries) = searches(
            &search,
            inputs,
            &["6", "0"],
            &start,
            &mut log,
            &mut diagnostics,
            || Ok(()),
        )
        .unwrap();
        let inputs = queries.of(inputs);
        let mut searched = CallStart::with_pool(start.enter(), threads, name, || {
            let sink = log.sink(&mut diagnostics, true);
            let command = start.command();
            let formats: (&[&str], &[usize], &[&str]) = (&["6", "0"], &[0, 1], &[]);
            let calls = (&[][..], None);
            let (searched, result) =
                collect_one(command, inputs, formats, &mut start, sink, None, calls)?;
            result.unwrap();
            Ok::<_, Error>(searched)
        })
        .unwrap();
        for list in &mut searched.hits {
            let list = Arc::get_mut(list).expect("the search has dropped its hit list");
            // With room, of which the records keep none.
            list.reserve(16);
            for hit in list.iter_mut() {
                // Without spare room, which the records give back (`taken_row`).
                hit.query_seq.as_mut().unwrap().shrink_to_fit();
                hit.subject_seq.as_mut().unwrap().shrink_to_fit();
            }
        }
        let hits = || searched.hits.iter().flat_map(|list| list.iter());
        let query_rows = letters_at(hits().map(|hit| &hit.query_seq));
        let subject_rows = letters_at(hits().map(|hit| &hit.subject_seq));
        assert!(!query_rows.is_empty(), "{name}: no HSP");
        let (finished, table) = std::mem::replace(&mut searched.recorder.parts, Parts::new(false))
            .finish_with_rows(
                program,
                inputs,
                std::mem::take(&mut searched.hits),
                searched.query_range,
                searched.ordinals.as_deref(),
                0,
            )
            .unwrap();
        let hsps = &finished.hsps;
        assert_eq!(hsps.capacity(), hsps.len(), "{name}: room in the records");
        let taken = letters_at(hsps.iter().map(|hsp| &hsp.query_aligned));
        assert_eq!(taken, query_rows, "{name}: query rows");
        let taken = letters_at(hsps.iter().map(|hsp| &hsp.subject_aligned));
        assert_eq!(taken, subject_rows, "{name}: subject rows");
        assert_eq!(table.len(), 1, "{name}: one subject's row of the table");
    }
}

// Line RG item T4a2: only the pairwise report reads `-html`'s links (`blastinput::app::html_links`),
// so a call of outfmt 6 then 0 has them for its second format: that report is the HTML report of
// outfmt 0 alone, in each of the five programs.
#[test]
fn the_html_links_reach_outfmt_0_in_any_place() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ] {
        let (query, subject) = self_pair(program);
        let search = validate(program, &["-html"]).unwrap();
        let alone = run_collect(&search, Inputs::new(&query, &subject), &["0"]).unwrap();
        assert!(
            alone.reports[0].bytes.starts_with(b"<HTML>"),
            "{program}: {}",
            String::from_utf8_lossy(&alone.reports[0].bytes)
        );
        let second = run_collect(&search, Inputs::new(&query, &subject), &["6", "0"]).unwrap();
        assert_eq!(
            String::from_utf8_lossy(&second.reports[1].bytes),
            String::from_utf8_lossy(&alone.reports[0].bytes),
            "{program}"
        );
    }
}

// Line RG item T4b: formats 0 to 4 read `-html`'s links (`blastinput::app::formats_link_ids`), so
// in a call of several formats each format's report is its report alone, the query-anchored ones
// (outfmt 1 to 4) and the organism report (outfmt 18) among them, in each of the five programs
// (review a S3; LOSAT Web calls the library with several formats). Their posts with a registry
// file that posts (`FMTCFG`), against the command line's: `tests/library_html_posts.rs`
// (`later_formats_post_as_their_runs_alone`, in a child process that gets the environment; review
// b N3).
#[test]
fn each_html_report_of_a_call_of_several_formats_is_its_report_alone() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ] {
        let (query, subject) = self_pair(program);
        let search = validate(program, &["-html"]).unwrap();
        let alone = |format: &str| {
            run_collect(&search, Inputs::new(&query, &subject), &[format])
                .unwrap()
                .reports
                .remove(0)
                .bytes
        };
        assert!(
            alone("1").starts_with(b"<HTML>"),
            "{program}: {}",
            String::from_utf8_lossy(&alone("1"))
        );
        for formats in [
            &["6", "1"][..],
            &["0", "1"],
            &["1", "18"],
            &["3", "0", "4", "2"],
        ] {
            let together = run_collect(&search, Inputs::new(&query, &subject), formats).unwrap();
            for (at, &format) in formats.iter().enumerate() {
                assert_eq!(
                    String::from_utf8_lossy(&together.reports[at].bytes),
                    String::from_utf8_lossy(&alone(format)),
                    "{program} {formats:?}: outfmt {format}"
                );
            }
        }
    }
}

/// The query and subject inputs of a search of `program` whose queries post on read (hyphens,
/// a protein query's digits: `tests/fasta/outfmt11`).
fn queries_that_post(program: Program) -> (Search, Vec<FastaRecord>, Vec<FastaRecord>) {
    queries_that_post_with(program, &[])
}

/// `queries_that_post` of a search with the options `options` (psiblast: blastp's files).
fn queries_that_post_with(
    program: Program,
    options: &[&str],
) -> (Search, Vec<FastaRecord>, Vec<FastaRecord>) {
    let (query, subject) = match program {
        Program::Blastp | Program::Psiblast => ("arch_bp_warn.faa", "arch_bp_s.faa"),
        Program::Blastn => ("arch_tbx_warn.fna", "arch_tbx_s.fna"),
        Program::Blastx => ("arch_tbx_warn.fna", "arch_bx_s.faa"),
        Program::Tblastn => ("arch_bp_warn.faa", "arch_tbn_s.fna"),
        _ => ("arch_tbx_warn.fna", "arch_tbx_s.fna"),
    };
    let read = |name: &str| {
        std::fs::read(format!(
            "{}/tests/fasta/outfmt11/{name}",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap()
    };
    let search = validate(program, options).unwrap();
    let (queries, subjects) =
        crate::api::read_inputs(&search, &read(query), &read(subject)).unwrap();
    assert!(
        queries.iter().any(|query| !query.warnings.is_empty()),
        "{program:?}: the reader's posts"
    );
    (search, queries, subjects)
}

const POSTING_PROGRAMS: [Program; 5] = [
    Program::Blastp,
    Program::Blastn,
    Program::Blastx,
    Program::Tblastn,
    Program::Tblastx,
];

// The archive of a search with other formats, after them, saves the messages that the archive
// of the search alone saves: the reader's posts of its queries, which the first format writes
// with the archive's handle muted (`ArchiveHandle::at_query`), and not the first format's own
// posts (its queries' result warnings, `Posts::first_format`). The other format's report and the
// diagnostics are those of the format alone.
#[test]
fn an_archive_after_other_formats_saves_the_messages_of_the_archive_alone() {
    for program in POSTING_PROGRAMS {
        let (search, queries, subjects) = queries_that_post(program);
        let inputs = Inputs::new(&queries, &subjects);
        let alone = run_collect(&search, inputs, &["11"]).unwrap();
        for first in ["6", "0"] {
            let before = run_collect(&search, inputs, &[first]).unwrap();
            let both = run_collect(&search, inputs, &[first, "11"]).unwrap();
            assert!(
                both.reports[1].bytes == alone.reports[0].bytes,
                "{program:?} [{first}, 11]: the archive"
            );
            assert!(
                both.reports[0].bytes == before.reports[0].bytes,
                "{program:?} [{first}, 11]: -outfmt {first}"
            );
            assert!(
                both.diagnostics == before.diagnostics,
                "{program:?} [{first}, 11]: the diagnostics"
            );
        }
    }
}

/// A writer whose every write fails, as a closed stream.
struct ClosedWriter;

impl Write for ClosedWriter {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe))
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A writer each of whose writes ends with the value of the function.
struct EndingWriter(fn() -> std::io::Result<usize>);

impl Write for EndingWriter {
    fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
        (self.0)()
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// A report's writer that fails ends the call with the writer's own text and the exit status of the
// command line's failed write, 6, in every program and format that writes to it, alone and beside
// another format (`Session::run` has the same entry, `run_in`): a closed one, one whose error has a
// cause, and a full one (`Ok(0)`, as a `&mut [u8]` without room), which has `write_all`'s error. A
// write that was interrupted is no failure (`write_all` writes again).
#[test]
fn a_callers_writer_that_fails_has_the_exit_status_of_a_failed_write() {
    let closed = std::io::Error::from(std::io::ErrorKind::BrokenPipe).to_string();
    let writers: [(fn() -> std::io::Result<usize>, &str); 3] = [
        (|| Err(std::io::ErrorKind::BrokenPipe.into()), &closed),
        (
            || {
                let quota = anyhow::anyhow!("the quota is used up");
                Err(std::io::Error::other(quota.context("the upload failed")))
            },
            "the upload failed: the quota is used up",
        ),
        (|| Ok(0), "failed to write whole buffer"),
    ];
    let mut failed = Vec::new();
    for program in POSTING_PROGRAMS {
        let (search, queries, subjects) = queries_that_post(program);
        let inputs = Inputs::new(&queries, &subjects);
        for outfmt in ["0", "5", "6", "7", "10", "11", "15", "16"] {
            let (mut first, mut diagnostics) = (Vec::new(), Vec::new());
            let mut whole = Vec::new();
            let mut report: [(&str, &mut (dyn Write + Send)); 1] = [(outfmt, &mut whole)];
            crate::api::run(&search, inputs, &mut report, &mut diagnostics).unwrap();
            // A table without rows writes nothing, so its writer fails nothing.
            if whole.is_empty() {
                assert!(matches!(outfmt, "6" | "10"), "{program:?} {outfmt}");
                continue;
            }
            for (write, text) in writers {
                let mut ending = EndingWriter(write);
                let mut reports: [(&str, &mut (dyn Write + Send)); 2] =
                    [("6", &mut first), (outfmt, &mut ending)];
                for from in [1, 0] {
                    let reports = &mut reports[from..];
                    let result = crate::api::run(&search, inputs, reports, &mut diagnostics);
                    let ended = result
                        .as_ref()
                        .map_err(|error| (error.to_string(), error.exit_status()));
                    if ended != Err((text.to_owned(), 6))
                        || !matches!(result, Err(Error::Search(_)))
                    {
                        failed.push(format!("{program:?} {outfmt} from {from}: {ended:?}"));
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
    let interrupted = CallersWriteFailure::of(std::io::ErrorKind::Interrupted.into());
    assert_eq!(interrupted.kind(), std::io::ErrorKind::Interrupted);
}

// A format after the archive that fails (its writer closed) ends the call the same way whichever
// format came first: the archive written after another format (`[6, 11, 7]`) gives the bytes of
// the archive that came first (`[11, 7]`), its posts held and saved where it reached its queries,
// with the same end, in every program.
#[test]
fn a_format_that_fails_after_the_archive_leaves_the_archive_of_the_archive_first() {
    for program in POSTING_PROGRAMS {
        let (search, queries, subjects) = queries_that_post(program);
        let inputs = Inputs::new(&queries, &subjects);
        let mut archives = Vec::new();
        for formats in [&["11", "7"][..], &["6", "11", "7"]] {
            let mut archive: Vec<u8> = Vec::new();
            let mut first: Vec<u8> = Vec::new();
            let mut closed = ClosedWriter;
            let mut diagnostics: Vec<u8> = Vec::new();
            let mut reports: Vec<(&str, &mut (dyn Write + Send))> = match formats.len() {
                2 => vec![("11", &mut archive), ("7", &mut closed)],
                _ => vec![("6", &mut first), ("11", &mut archive), ("7", &mut closed)],
            };
            let result = crate::api::run(&search, inputs, &mut reports, &mut diagnostics);
            drop(reports);
            archives.push((result.map_err(|error| error.to_string()), archive));
        }
        assert!(
            archives[0] == archives[1],
            "{program:?}: {:?} vs {:?}",
            archives[0].0,
            archives[1].0
        );
    }
}

// The archive of a BLASTP search with other formats (one search: BLASTP cuts no list) saves the
// messages of its queries that the archive of a search of its own saves: the reader's posts that
// the first format writes to the diagnostics with the archive muted (`ArchiveHandle::at_query`),
// and not the result warning of a query without a valid context, which the archive's format does
// not write.
#[test]
fn blastp_archive_beside_other_formats_keeps_its_queries_messages() {
    let search = validate(Program::Blastp, &[]).unwrap();
    let mut query =
        b">q1 hyphen\nMKTAYIAKQ-RQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n"
            .to_vec();
    query.extend_from_slice(
        b">q2 digit\nMKTAYIAKQRQIS1FVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKAL\n",
    );
    query.extend_from_slice(b">q3 x\nXXXXXXXXXXXXXXXXXXXX\n");
    let (queries, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
    assert!(
        queries[0].warnings.len() + queries[1].warnings.len() > 0,
        "the reader's posts"
    );
    let (_, subjects) = one_protein();
    let inputs = Inputs::new(&queries, &subjects);
    let alone = run_collect(&search, inputs, &["11"])
        .unwrap()
        .reports
        .remove(0)
        .bytes;
    for formats in [&["0", "6", "7", "11"][..], &["6", "11"]] {
        let outcome = run_collect(&search, inputs, formats).unwrap();
        assert!(
            outcome.reports.last().unwrap().bytes == alone,
            "{formats:?}: the archive"
        );
    }
}

/// The formatting handler's options and the warning that each writes for the formats it does not
/// apply to (blast_args.cpp:2947-2989): above 4 for `-line_length` and `-sorthits`, other than 0
/// for `-sorthsps`.
const HANDLER_WARNINGS: [(&[&str], &[u8]); 3] = [
    (&["-line_length", "80"], b"-line_length is not applicable"),
    (
        &["-sorthits", "1"],
        b"-sorthits is ignored for output formats > 4",
    ),
    (
        &["-sorthsps", "1"],
        b"-sorthsps is ignored for output formats != 0",
    ),
];

/// The times `warning` is in `bytes` read without their line breaks (the ASN.1 text of an
/// archive breaks a long string before a space).
fn times_unbroken(bytes: &[u8], warning: &[u8]) -> usize {
    let unbroken: Vec<u8> = bytes
        .iter()
        .copied()
        .filter(|&byte| byte != b'\n')
        .collect();
    unbroken
        .windows(warning.len())
        .filter(|&window| window == warning)
        .count()
}

/// The archive of a call of the formats of each list in `lists` (the archive last) is the
/// archive of `-outfmt 11` alone, which writes `warning` and saves it once, and the call's other
/// reports and diagnostics are those of the list without the archive: the cases that differ are
/// added to `failed`, so that a run shows every case.
fn each_archive_keeps_the_handlers_lines(
    search: &Search,
    inputs: Inputs<'_>,
    warning: &[u8],
    lists: &[&[&str]],
    case: &str,
    failed: &mut Vec<String>,
) {
    let alone = run_collect(search, inputs, &["11"]).unwrap();
    assert_eq!(
        times_unbroken(&alone.reports[0].bytes, warning),
        1,
        "{case}: the archive alone saves the handler's warning once"
    );
    assert!(
        times_unbroken(&alone.diagnostics, warning) > 0,
        "{case}: the archive alone writes the handler's warning"
    );
    for &formats in lists {
        let (archive, others) = formats.split_last().unwrap();
        assert_eq!(*archive, "11");
        let before = run_collect(search, inputs, others).unwrap();
        let all = run_collect(search, inputs, formats).unwrap();
        if all.reports.last().unwrap().bytes != alone.reports[0].bytes {
            failed.push(format!("{case} {formats:?}: the archive"));
        }
        for (report, earlier) in all.reports.iter().zip(&before.reports) {
            if report.bytes != earlier.bytes {
                failed.push(format!("{case} {formats:?}: -outfmt {}", report.outfmt));
            }
        }
        if all.diagnostics != before.diagnostics {
            failed.push(format!("{case} {formats:?}: the diagnostics"));
        }
    }
}

// WUX-3 M7: the formatting handler writes the lines of the run's first format (NCBI's single
// `-outfmt`); the archive of a call of several formats saves the lines of `-outfmt 11` alone
// (`HandlerLines::saved`), once, whichever format comes first: format 0 writes no warning for
// these options, format 5 the archive's.
#[test]
fn an_archive_after_other_formats_saves_the_handlers_lines_of_the_archive_alone() {
    let mut failed = Vec::new();
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Psiblast,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        for (options, warning) in HANDLER_WARNINGS {
            let (search, queries, subjects) = queries_that_post_with(program, options);
            let inputs = Inputs::new(&queries, &subjects);
            each_archive_keeps_the_handlers_lines(
                &search,
                inputs,
                warning,
                &[&["0", "6", "7", "11"], &["5", "0", "6", "7", "11"]],
                &format!("{program:?} {options:?}"),
                &mut failed,
            );
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

// Formats of two searches: `-num_alignments 3` gives format 0 a hit list of its own
// (`search_groups`: `[[6, 7, 11], [0]]`), and psiblast's format 18 keeps the search's lists with
// the archive. The first search's first format writes the lines that the archive alone writes.
#[test]
fn an_archive_in_a_search_of_its_own_keeps_the_handlers_lines() {
    let mut failed = Vec::new();
    for (options, warning) in HANDLER_WARNINGS {
        let two_lists: Vec<&str> = options
            .iter()
            .chain(&["-num_alignments", "3"])
            .copied()
            .collect();
        for program in [
            Program::Blastp,
            Program::Blastx,
            Program::Tblastn,
            Program::Tblastx,
        ] {
            let (search, queries, subjects) = queries_that_post_with(program, &two_lists);
            each_archive_keeps_the_handlers_lines(
                &search,
                Inputs::new(&queries, &subjects),
                warning,
                &[&["0", "6", "7", "11"]],
                &format!("{program:?} {two_lists:?}"),
                &mut failed,
            );
        }
        let (search, queries, subjects) = queries_that_post_with(Program::Psiblast, options);
        each_archive_keeps_the_handlers_lines(
            &search,
            Inputs::new(&queries, &subjects),
            warning,
            &[&["18", "0", "6", "7", "11"]],
            &format!("psiblast {options:?}"),
            &mut failed,
        );
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The reports and the diagnostics of one search of `formats` in their order: one `run_local`
/// call, as LOSAT Web's adapter makes for a group of its grouping, which writes the argv's format
/// first (`web/adapter/src/run.rs`, `search_groups`), where `run` writes the tabular formats'
/// search first (`search_groups`).
fn one_search(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> anyhow::Result<(Vec<Vec<u8>>, Vec<u8>)> {
    let refusals = formats
        .iter()
        .map(|_| crate::api::local_blast::FormatRefusal::FailsCall)
        .collect();
    one_search_refusing(search, inputs, formats, refusals)
        .map(|(reports, diagnostics, _)| (reports, diagnostics))
}

/// `one_search` with each format's refusal, and the refusal each failed alone with.
fn one_search_refusing(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
    refusals: Vec<crate::api::local_blast::FormatRefusal>,
) -> anyhow::Result<(Vec<Vec<u8>>, Vec<u8>, Vec<Option<anyhow::Error>>)> {
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut reports: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut refused = Vec::new();
    let mut start = CallStart::new(search, inputs, formats, None, &mut diagnostics)?;
    let mut log = start.take_log();
    let (_, threads, _, queries) = searches(
        search,
        inputs,
        formats,
        &start,
        &mut log,
        &mut diagnostics,
        || Ok(()),
    )?;
    // The query records as the call reads them (`check_inputs`), as `run` searches them.
    let inputs = queries.of(inputs);
    let app = search.program().name();
    CallStart::with_pool(start.enter(), threads, app, || {
        let command = start.command();
        let mut sink = log.sink(&mut diagnostics, true);
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(reports.iter_mut())
                .zip(refusals)
                .map(|((outfmt, report), refusal)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal,
                    sink: OutputSink::Writer(report),
                })
                .collect(),
            diagnostics: &mut sink,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let result = run_local(command, inputs, &mut outputs, &mut start).map(|_| ());
        refused = outputs
            .formats
            .iter_mut()
            .map(|format| format.refusal.take_refused())
            .collect();
        result
    })?;
    log.end()?;
    Ok((reports, diagnostics, refused))
}

// LOSAT_X_PSIARCH: the round driver checks the reads of the archives that share the reads of
// their search's first format at rounds under the rule (`BlastpArgs::archive_share`, `Checked`),
// whatever their refusal, which decides only what follows where the archive's own run may differ:
// one that fails alone stops (`api::run` runs it alone), one that fails the call fails it (a caller
// that shares the search without the library's grouping never gets an archive of other reads).
// An archive first in its search, and `LOSAT_X_PSIARCH=0`, get no check. Round 2's PSSM of the
// organism report's search reads OID 6 by the report's prefetch, which the archive's own run does
// not (`archive_reads`).
#[test]
fn the_archives_that_share_a_search_at_rounds_are_checked_whatever_their_refusal() {
    use crate::api::alone::ArchiveDiverged;
    use crate::api::local_blast::FormatRefusal::{FailsAlone, FailsCall};
    let joins = crate::utils::xswitch::on("LOSAT_X_PSIARCH");
    let search = validate(
        Program::Psiblast,
        &["-num_iterations", "2", "-max_target_seqs", "1"],
    )
    .unwrap();
    let query = "tests/db_search/ids/pweak_r_q3.faa";
    let (records, _) =
        crate::api::read_inputs(&search, &std::fs::read(query).unwrap(), b"").unwrap();
    let inputs =
        Inputs::database(&records, "tests/db_search/ids/pweak_r_v5").named(query, "ignored");
    let diverged = |error: &anyhow::Error| error.downcast_ref::<ArchiveDiverged>().is_some();
    // The archive that fails the call: the call fails where the archive's own run may differ.
    let call = one_search_refusing(&search, inputs, &["18", "11"], vec![FailsCall, FailsCall]);
    match joins {
        true => assert!(call.as_ref().is_err_and(diverged), "{:?}", call.err()),
        false => assert!(call.is_ok(), "=0: {:?}", call.err()),
    }
    // The archive that fails alone stops there, and the report is written.
    let (reports, _, refused) =
        one_search_refusing(&search, inputs, &["18", "11"], vec![FailsCall, FailsAlone]).unwrap();
    assert!(!reports[0].is_empty());
    assert_eq!(refused[1].as_ref().is_some_and(diverged), joins);
    // The archive first in its search decides its reads: no check, whatever its refusal.
    for first in [FailsCall, FailsAlone] {
        let (reports, _, refused) =
            one_search_refusing(&search, inputs, &["11", "18"], vec![first, FailsCall]).unwrap();
        assert!(refused.iter().all(Option::is_none) && !reports[0].is_empty());
    }
}

// Q-PSIARCH-H=A (the Owner's answer of 2026-12-10): psiblast's archive after a first format 0 to 4
// joins its search at one round with each formatting option whose handler warnings differ by
// format, and saves the handler's lines of `-outfmt 11` alone (`HandlerLines`): the archive is the
// one of `-outfmt 11` alone, and the other reports and the diagnostics are those of the formats
// without the archive. `-num_descriptions` gives formats 0 to 4 a hit list size of their own (5:
// 250, the archive 500), so `run` searches the archive with the tabular formats (`search_groups`);
// where the sizes are one (500), a search that writes a format 0 to 4 first (LOSAT Web's order)
// takes the archive in. `LOSAT_X_PSIARCH=0` keeps the archive's own search (the test holds there:
// the groups follow the switch's state, and one search of two cuts is refused).
#[test]
fn psiblast_archive_after_formats_0_to_4_joins_and_saves_the_handlers_lines_of_its_own() {
    let joins = crate::utils::xswitch::on("LOSAT_X_PSIARCH");
    let firsts = ["0", "1", "2", "3", "4"];
    let numbers = |formats: &[&str]| -> Vec<i32> {
        formats
            .iter()
            .map(|outfmt| outfmt.parse().unwrap())
            .collect()
    };
    let mut failed = Vec::new();
    for (options, warning) in HANDLER_WARNINGS {
        let (search, queries, subjects) = queries_that_post_with(Program::Psiblast, options);
        let inputs = Inputs::new(&queries, &subjects);
        let command = search.command_alone(inputs).unwrap();
        for first in firsts {
            let lists: [&[&str]; 2] = [&[first, "11"], &[first, "6", "7", "11"]];
            for formats in lists {
                let all: Vec<usize> = (0..formats.len()).collect();
                let apart = vec![all[..formats.len() - 1].to_vec(), vec![formats.len() - 1]];
                assert_eq!(
                    search_groups(&command, &numbers(formats), None),
                    if joins { vec![all] } else { apart },
                    "{options:?} {formats:?}: one search"
                );
            }
            each_archive_keeps_the_handlers_lines(
                &search,
                inputs,
                warning,
                &lists,
                &format!("{options:?} after {first}"),
                &mut failed,
            );
        }
    }
    // `run`'s searches of [first, 6, 7, 11] (the tabular formats first): format `first`'s own
    // where its hit list size is its own, else one; the archive joins the tabular formats.
    let warning = b"-num_descriptions is ignored for output formats > 4";
    for (descriptions, size_of_its_own) in [("5", true), ("500", false)] {
        let options = ["-num_descriptions", descriptions];
        let (search, queries, subjects) = queries_that_post_with(Program::Psiblast, &options);
        let inputs = Inputs::new(&queries, &subjects);
        let command = search.command_alone(inputs).unwrap();
        for first in firsts {
            let lists: [&[&str]; 1] = [&[first, "6", "7", "11"]];
            let groups = match (size_of_its_own, joins) {
                (true, true) => vec![vec![1, 2, 3], vec![0]],
                (true, false) => vec![vec![1, 2], vec![3], vec![0]],
                (false, true) => vec![vec![1, 2, 3, 0]],
                (false, false) => vec![vec![1, 2, 0], vec![3]],
            };
            assert_eq!(
                search_groups(&command, &numbers(lists[0]), None),
                groups,
                "{options:?} {:?}",
                lists[0]
            );
            each_archive_keeps_the_handlers_lines(
                &search,
                inputs,
                warning,
                &lists,
                &format!("{options:?} after {first}"),
                &mut failed,
            );
            // One search that writes format `first` first.
            let formats = [first, "11"];
            let one = one_search(&search, inputs, &formats);
            if size_of_its_own {
                let error = one.err().map(|e| format!("{e:#}")).unwrap_or_default();
                assert!(
                    error.contains("different hit list sizes"),
                    "{options:?} {formats:?}: {error}"
                );
                continue;
            }
            if !joins {
                let error = one.err().map(|e| format!("{e:#}")).unwrap_or_default();
                assert!(
                    error.contains("cut the hit lists differently"),
                    "=0 {options:?} {formats:?}: {error}"
                );
                continue;
            }
            let (reports, diagnostics) = one.unwrap();
            let alone = |outfmt: &str| run_collect(&search, inputs, &[outfmt]).unwrap();
            let archive = alone("11");
            let pairwise = alone(first);
            if reports[1] != archive.reports[0].bytes {
                failed.push(format!("{options:?} one search {formats:?}: the archive"));
            }
            if reports[0] != pairwise.reports[0].bytes {
                failed.push(format!(
                    "{options:?} one search {formats:?}: -outfmt {first}"
                ));
            }
            if diagnostics != pairwise.diagnostics {
                failed.push(format!(
                    "{options:?} one search {formats:?}: the diagnostics"
                ));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

// A `-phi_pattern` search with rounds runs the formatting handler again before round 1
// (`PhiRounds::handler`): the archive after format 18 saves the lines of the archive alone, and
// formats whose handler lines differ (0 and 6 with `-line_length`) resolve to different search
// options, as the second handler's lines are those of the run's first format. The case of the
// row `db.phi.b.mts3.it2.6`. That error of the call's shared search diverges both formats, each
// its run alone (line RG-XT X7-2h unit U1b, `ReportOutputs::search_formats_alone`; the call failed
// before): each report, with its rows' places in the records of the rounds that the first run
// alone gave (`FormatObserver::round_again`: the later run alone's rows of round 1 were put in
// round 2 and faulted, "HSP 0 was reported twice"), the records and the call's diagnostics are
// those of each format's call alone.
#[test]
fn psiblast_pattern_rounds_keep_the_handlers_lines_of_the_archive_alone() {
    let query_name = "tests/fasta/psiblast/tk.faa";
    let pattern = std::fs::read("tests/fixtures/phi/ploop.pat").unwrap();
    for (options, archive_beside) in [(&[][..], true), (&["-line_length", "80"], false)] {
        let options: Vec<&str> = options
            .iter()
            .chain(&["-num_iterations", "2", "-max_target_seqs", "3"])
            .copied()
            .collect();
        let search = validate(Program::Psiblast, &options).unwrap();
        let (queries, _) =
            crate::api::read_inputs(&search, &std::fs::read(query_name).unwrap(), b"").unwrap();
        let inputs = Inputs::database(&queries, "tests/db_search/paja")
            .named(query_name, "ignored")
            .phi_pattern(&pattern);
        if archive_beside {
            let alone = run_collect(&search, inputs, &["11"]).unwrap();
            let both = run_collect(&search, inputs, &["18", "11"]).unwrap();
            assert!(
                both.reports[1].bytes == alone.reports[0].bytes,
                "{options:?} [18, 11]: the archive"
            );
        } else {
            let both = run_collect(&search, inputs, &["0", "6"]).unwrap();
            for (at, outfmt) in ["0", "6"].into_iter().enumerate() {
                let alone = run_collect(&search, inputs, &[outfmt]).unwrap();
                let (report, own) = (&both.reports[at], &alone.reports[0]);
                assert!(
                    report.bytes == own.bytes,
                    "{options:?} [0, 6]: outfmt {outfmt}"
                );
                assert_eq!(
                    (&report.spans, &report.subject_headings),
                    (&own.spans, &own.subject_headings),
                    "{options:?} [0, 6]: the places of outfmt {outfmt}'s rows"
                );
                // The records are the first run alone's, outfmt 0's.
                if at == 0 {
                    assert_eq!(both.hsps, alone.hsps, "{options:?} [0, 6]: the records");
                    assert_eq!(
                        String::from_utf8_lossy(&both.diagnostics),
                        String::from_utf8_lossy(&alone.diagnostics),
                        "{options:?} [0, 6]: the call's diagnostics"
                    );
                }
            }
        }
    }
}

//! The query sets of probe `F/f2/tools/qprobe.py` (NCBI BLAST+ 2.17.0 on ws, 2026-11-20): each
//! case's Bioseq-set as NCBI's strategy held it (`<case>.asn`), and what NCBI did with it: the
//! FASTA text of its temporary file (`<case>.fasta`) or the exception it reported
//! (`<case>.exception`, the report's lines in the probe build's tree). `cases.tsv` says which
//! cases LOSAT refuses and why.

use super::*;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::{read_document, table::named};
use crate::report::serial::encoder::Encoder;

const FIXTURES: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/strategy_queries"
);

/// The tree that the probe build's exception reports name.
const PROBE_BUILD_ROOT: &str = "/opt/conda/conda-bld/blast_1787399212531/work/c++";

fn read(name: &str) -> Option<Vec<u8>> {
    std::fs::read(format!("{FIXTURES}/{name}")).ok()
}

/// The text of the query set `text` held whole, after the check that the text written to a file a
/// block at a time is the same, or the same error.
fn render(text: &[u8]) -> Result<Vec<u8>, RenderError> {
    let (value, posts) = read_document(text, named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap_or_else(|error| panic!("{error:?}"));
    let set = V::new(named::BIOSEQ_SET, &value);
    let held = render_queries(set, Text::held()).map(bytes);
    let file = crate::blastinput::input_files::temporary_output("query").expect("a file");
    let written = render_queries(set, Text::file(file)).map(bytes);
    assert_eq!(format!("{written:?}"), format!("{held:?}"));
    held
}

/// The bytes of a text written.
fn bytes(rendered: Rendered) -> Vec<u8> {
    match rendered {
        Rendered::Bytes(bytes) => bytes,
        Rendered::File(mut file) => {
            let mut bytes = Vec::new();
            std::io::Read::read_to_end(&mut file, &mut bytes).expect("the file read");
            bytes
        }
    }
}

/// The letters of `bioseq` as a row of the tabular formats over all of them on the plus strand
/// reads them (`seq_vector::RowVector`: one read from the first letter to the last), or its end.
fn bioseq_letters(bioseq: Bioseq<'_>) -> Result<Vec<u8>, RenderError> {
    let map = seq_vector::SeqMap::of(bioseq)?;
    let length = map.length()?;
    let mut out = Vec::new();
    if length > 0 {
        seq_vector::RowVector::new(&map, true).read(0, length - 1)?;
        map.letters(0, length, &mut out);
    }
    Ok(out)
}

/// [`bioseq_letters`]' end without its letters.
fn check_bioseq_letters(bioseq: Bioseq<'_>) -> Result<(), RenderError> {
    bioseq_letters(bioseq).map(|_| ())
}

#[test]
fn every_probed_query_set_is_written_as_ncbi_wrote_it() {
    let manifest = String::from_utf8(read("cases.tsv").expect("cases.tsv")).unwrap();
    let mut checked = 0;
    for line in manifest.lines().filter(|line| !line.starts_with('#')) {
        let mut fields = line.split('\t');
        let case = fields.next().unwrap();
        let losat = fields.next().unwrap();
        let text = read(&format!("{case}.asn")).unwrap_or_else(|| panic!("{case}.asn"));
        let got = render(&text);
        match (
            losat,
            read(&format!("{case}.fasta")),
            read(&format!("{case}.exception")),
        ) {
            ("refused", _, _) => match got {
                Err(RenderError::Unsupported(part)) => assert!(!part.is_empty(), "{case}"),
                other => panic!("{case}: {other:?}"),
            },
            ("same", Some(fasta), None) => match got {
                Ok(bytes) => assert!(
                    bytes == fasta,
                    "{case}:\n{}\n{}",
                    String::from_utf8_lossy(&bytes),
                    String::from_utf8_lossy(&fasta)
                ),
                Err(error) => panic!("{case}: {error:?}"),
            },
            ("same", None, Some(exception)) => match got {
                Err(RenderError::Exception(e)) => assert_eq!(
                    String::from_utf8_lossy(&e.what_in(PROBE_BUILD_ROOT)),
                    crate::wording::losat_text(&String::from_utf8(exception).unwrap()),
                    "{case}"
                ),
                other => panic!("{case}: {other:?}"),
            },
            _ => panic!("{case}: no expectation"),
        }
        checked += 1;
    }
    assert!(checked >= 100, "{checked} cases");
}

#[test]
fn fills_of_a_long_seq_data_end_at_1024_letter_steps() {
    // `reference out of range` names the end of the first fill past the data: 2000 letters of
    // which 1500 are held end their fills at 1024 and 2000; 3000 at 1024, 2048.
    for (length, end) in [(2000, 2000), (3000, 2048), (1501, 1501)] {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"q\" }}, inst {{ repr raw, mol na, length {length}, seq-data iupacna \"{}\" }} }} }} }}",
            "ACGT".repeat(375)
        );
        match render(text.as_bytes()) {
            Err(RenderError::Exception(e)) => assert_eq!(
                e.get_msg(),
                format!("reference out of range of Seq-inst data: {end}").as_bytes()
            ),
            other => panic!("{length}: {other:?}"),
        }
    }
}

#[test]
fn a_segment_that_passes_the_length_is_filled_up_to_it() {
    // A literal of 3000 letters that holds 1500, in a Bioseq of `length` letters: its fills end at
    // 1024 and at `length` (`dl_cut_short`); only a fill past the 1500 letters throws.
    let text = |length: u32| {
        format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"q\" }}, inst {{ repr delta, mol na, length {length}, ext delta {{ literal {{ length 3000, seq-data iupacna \"{}\" }} }} }} }} }} }}",
            "ACGT".repeat(375)
        )
    };
    for length in [1024, 1500] {
        let fasta = render(text(length).as_bytes()).unwrap();
        let letters = fasta.iter().filter(|b| b"ACGT".contains(b)).count();
        assert_eq!(letters, length as usize);
    }
    match render(text(1600).as_bytes()) {
        Err(RenderError::Exception(e)) => {
            assert_eq!(
                e.get_msg(),
                b"reference out of range of Seq-inst data: 1600"
            )
        }
        other => panic!("{other:?}"),
    }
}

/// Sequences of more letters than the blocks in which they are converted and written are the
/// lines of the letters written whole: a gap, letters copied and letters converted, held or
/// written to a file (`render` checks the two).
#[test]
fn long_sequences_are_written_in_blocks_as_whole() {
    let gap = 3 * LETTER_BLOCK + 5;
    let packed = FILE_BLOCK + 7;
    let copied = 2 * LETTER_BLOCK + 3;
    let set = format!(
        "Bioseq-set ::= {{ seq-set {{ \
         seq {{ id {{ local str \"Query_1\" }}, descr {{ title \"v\" }}, inst {{ repr virtual, mol na, length {gap} }} }}, \
         seq {{ id {{ local str \"Query_2\" }}, descr {{ title \"p\" }}, inst {{ repr raw, mol na, length {}, seq-data ncbi2na '{}'H }} }}, \
         seq {{ id {{ local str \"Query_3\" }}, descr {{ title \"c\" }}, inst {{ repr raw, mol aa, length {copied}, seq-data ncbieaa \"{}\" }} }} }} }}",
        4 * packed,
        "1B".repeat(packed),
        "M".repeat(copied),
    );
    let text = render(set.as_bytes()).unwrap_or_else(|error| panic!("{error:?}"));
    let mut expected = b">lcl|Query_1 v\n".to_vec();
    crate::sequence::write_fasta_lines(&vec![b'N'; gap], WIDTH, &mut expected);
    expected.extend_from_slice(b">lcl|Query_2 p\n");
    crate::sequence::write_fasta_lines(&b"ACGT".repeat(packed), WIDTH, &mut expected);
    expected.extend_from_slice(b">lcl|Query_3 c\n");
    crate::sequence::write_fasta_lines(&vec![b'M'; copied], WIDTH, &mut expected);
    assert!(expected.len() > 4 * FILE_BLOCK);
    assert!(text == expected, "the long sequences' lines");
}

/// A Bioseq that declares 2^32 - 2 letters and holds 8 gives the error of its data (the fill past
/// its 8 letters, `reference out of range`) after room for the letters that its Seq-data hold,
/// not for the length it declares (review R1 of PR 1683, finding 5: no reserve of 4 GiB, which
/// aborts under a memory limit and overflows the capacity on wasm32); one that declares 2^32 - 1
/// (`kInvalidSeqPos`) gives the sequence map's `Invalid sequence length`; a delta's room is its
/// gaps and the letters that its Seq-data hold, and a row over a delta whose second literal
/// declares `kInvalidSeqPos` letters ends at the read's range check, which moves to that literal
/// (probe4 `of6_d6` of agent E3: `cannot get seq-data in range`).
#[test]
fn a_declared_length_past_the_data_reserves_the_letters_held() {
    let read = |text: &str| {
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap_or_else(|error| panic!("{error:?}"))
    };
    let raw = |length: u32| {
        format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"q\" }}, inst {{ repr raw, mol na, \
             length {length}, seq-data iupacna \"ACGTACGT\" }} }} }} }}"
        )
    };
    // The message of the read's exception, which the read that only checks gives too.
    let message = |bioseq: Bioseq<'_>| {
        let checked = match check_bioseq_letters(bioseq) {
            Err(RenderError::Exception(e)) => e.get_msg().to_vec(),
            other => panic!("{other:?}"),
        };
        match bioseq_letters(bioseq) {
            Err(RenderError::Exception(e)) => {
                assert_eq!(e.get_msg(), checked);
                checked
            }
            other => panic!("{other:?}"),
        }
    };
    // 4294967294 letters declared, 8 held: the room of the 8, and NCBI's throw of the fill that
    // passes them (probe `of6_qlen_big` of agent E3, 2026-11-27).
    let value = read(&raw(u32::MAX - 1));
    let set = V::new(named::BIOSEQ_SET, &value);
    let entry = set
        .field(member::bioseq_set::SEQ_SET)
        .item(0)
        .expect("one entry");
    let bioseq = Bioseq::of(entry.choice().1);
    let pieces =
        sequence_map(bioseq.value().field(member::bioseq::INST), u32::MAX - 1).expect("a map");
    assert_eq!(written_letters(&pieces, u32::MAX - 1), 8);
    let out_of_range = b"reference out of range of Seq-inst data: 1024".to_vec();
    assert_eq!(message(bioseq), out_of_range);
    match render(raw(u32::MAX - 1).as_bytes()) {
        Err(RenderError::Exception(e)) => assert_eq!(e.get_msg(), out_of_range),
        other => panic!("{other:?}"),
    }
    // 4294967295, `kInvalidSeqPos`: no room, and the throw of the sequence map
    // (`of6_qlen_huge`).
    let value = read(&raw(u32::MAX));
    let set = V::new(named::BIOSEQ_SET, &value);
    let entry = set
        .field(member::bioseq_set::SEQ_SET)
        .item(0)
        .expect("one entry");
    let bioseq = Bioseq::of(entry.choice().1);
    let pieces = sequence_map(bioseq.value().field(member::bioseq::INST), u32::MAX).expect("a map");
    assert_eq!(written_letters(&pieces, u32::MAX), 0);
    assert_eq!(message(bioseq), b"Invalid sequence length");
    // A gap of 5 and a literal that holds 1500 of its 3000 letters: the room of 1505; a literal
    // of `kInvalidSeqPos` letters after the gap throws when the read reaches it.
    let delta = |second: u32, letters: usize| {
        format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"q\" }}, inst {{ repr delta, mol na, \
             length 1600, ext delta {{ literal {{ length 5 }}, literal {{ length {second}, seq-data \
             iupacna \"{}\" }} }} }} }} }} }}",
            "ACGT".repeat(letters / 4)
        )
    };
    let value = read(&delta(3000, 1500));
    let set = V::new(named::BIOSEQ_SET, &value);
    let entry = set
        .field(member::bioseq_set::SEQ_SET)
        .item(0)
        .expect("one entry");
    let bioseq = Bioseq::of(entry.choice().1);
    let pieces = sequence_map(bioseq.value().field(member::bioseq::INST), 1600).expect("a map");
    assert_eq!(written_letters(&pieces, 1600), 5 + 1500);
    // A delta that reads: its letters, and the read that only checks passes.
    let value = read(&delta(1596, 1596));
    let set = V::new(named::BIOSEQ_SET, &value);
    let entry = set
        .field(member::bioseq_set::SEQ_SET)
        .item(0)
        .expect("one entry");
    let bioseq = Bioseq::of(entry.choice().1);
    let letters = bioseq_letters(bioseq).unwrap_or_else(|error| panic!("{error:?}"));
    assert_eq!(
        letters,
        [b"NNNNN".as_slice(), &b"ACGT".repeat(399)[..1595]].concat()
    );
    assert!(check_bioseq_letters(bioseq).is_ok());
    let value = read(&delta(u32::MAX, 8));
    let set = V::new(named::BIOSEQ_SET, &value);
    let entry = set
        .field(member::bioseq_set::SEQ_SET)
        .item(0)
        .expect("one entry");
    let bioseq = Bioseq::of(entry.choice().1);
    let pieces = sequence_map(bioseq.value().field(member::bioseq::INST), 1600).expect("a map");
    assert_eq!(written_letters(&pieces, 1600), 5);
    assert_eq!(
        message(bioseq),
        b"CSeqVector_CI::GetSeqData: cannot get seq-data in range: 0-1600"
    );
}

/// The read of a `-subject` Bioseq by the formatter's setup (`check_setup_letters`, NCBI's
/// `SetupSubjects_OMF` from the first letter) and a row's read of all its letters on the plus
/// strand (`check_bioseq_letters`, `seq_vector::RowVector`): NCBI's exceptions of each (probes
/// `probe3.py` and `probe4.py` of agent E3, 2026-11-27): the sequence map's, a fill past the data
/// (`of6_slen_short`), a coding that does not convert to the setup's NCBI4na or NCBIstdaa
/// (`of6_c_*`: `Incompatible sequence codings: 8 -> 4`, which the row's ncbieaa reads), a
/// protein residue past NCBIstdaa's 28 codes (`of6_s_*`: `Invalid residues found at positions`,
/// which the row reads); a Bioseq of 0 letters is the setup's `SubjectSetup::Empty` (`of6_s_empty`:
/// its warning, the rows kept).
#[test]
fn the_setup_reads_a_subject_whole_and_a_row_its_letters() {
    let bioseq_of = |inst: &str| {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"s\" }}, inst {{ {inst} }} }} }} }}"
        );
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap_or_else(|error| panic!("{error:?}"))
    };
    let check = |inst: &str, protein: bool| {
        let value = bioseq_of(inst);
        let set = V::new(named::BIOSEQ_SET, &value);
        let entry = set
            .field(member::bioseq_set::SEQ_SET)
            .item(0)
            .expect("one entry");
        let bioseq = Bioseq::of(entry.choice().1);
        let setup = match check_setup_letters(bioseq, protein) {
            Ok(SubjectSetup::Read) => "ok".to_string(),
            Ok(SubjectSetup::Empty) => "empty".to_string(),
            Err(RenderError::Exception(e)) => String::from_utf8_lossy(e.get_msg()).into_owned(),
            Err(RenderError::Unsupported(part)) => format!("refused: {part}"),
            Err(other) => panic!("{other:?}"),
        };
        let rows = match check_bioseq_letters(bioseq) {
            Ok(()) => "ok".to_string(),
            Err(RenderError::Exception(e)) => String::from_utf8_lossy(e.get_msg()).into_owned(),
            Err(RenderError::Unsupported(part)) => format!("refused: {part}"),
            Err(other) => panic!("{other:?}"),
        };
        (setup, rows)
    };
    let out_of_range = "reference out of range of Seq-inst data: 1024";
    let ok = || ("ok".to_string(), "ok".to_string());
    assert_eq!(
        check(
            "repr raw, mol na, length 8, seq-data iupacna \"ACGTACGT\"",
            false
        ),
        ok()
    );
    assert_eq!(
        check(
            "repr raw, mol na, length 4294967295, seq-data iupacna \"ACGT\"",
            false
        ),
        (
            "Invalid sequence length".into(),
            "Invalid sequence length".into()
        )
    );
    assert_eq!(
        check(
            "repr raw, mol na, length 1500, seq-data iupacna \"ACGT\"",
            false
        ),
        (out_of_range.into(), out_of_range.into())
    );
    assert_eq!(
        check(
            "repr raw, mol na, length 8, seq-data ncbi2na '1B1B'H",
            false
        ),
        ok()
    );
    assert_eq!(
        check("repr raw, mol aa, length 0, seq-data ncbieaa \"\"", true),
        ("empty".into(), "ok".into())
    );
    // A protein Bioseq in a search of nucleotide subjects: the setup reads it in NCBI4na
    // (`of6_c_n_eaa`); the rows read it in ncbieaa.
    assert_eq!(
        check(
            "repr raw, mol aa, length 4, seq-data ncbieaa \"MKLV\"",
            false
        ),
        ("Incompatible sequence codings: 8 -> 4".into(), "ok".into())
    );
    assert_eq!(
        check(
            "repr raw, mol aa, length 4, seq-data ncbieaa \"MKLV\"",
            true
        ),
        ok()
    );
    // NCBIstdaa codes 0 (`-`) and 27 (`J`) are residues; 28 is none (`of6_s_std28`), nor an
    // ncbieaa `#` (`of6_s_hash`).
    assert_eq!(
        check(
            "repr raw, mol aa, length 2, seq-data ncbistdaa '001B'H",
            true
        ),
        ok()
    );
    assert_eq!(
        check(
            "repr raw, mol aa, length 2, seq-data ncbistdaa '011C'H",
            true
        ),
        ("Invalid residues found at positions 1".into(), "ok".into())
    );
    assert_eq!(
        check(
            "repr raw, mol aa, length 6, seq-data ncbieaa \"MK#VA#\"",
            true
        ),
        (
            "Invalid residues found at positions 2, 5".into(),
            "ok".into()
        )
    );
    // A delta whose second literal holds fewer letters than it declares: the fill of that
    // literal throws at its end, counted from the literal's start, in both reads.
    let fill = "reference out of range of Seq-inst data: 5".to_string();
    assert_eq!(
        check(
            "repr delta, mol na, length 9, ext delta { literal { length 4, seq-data iupacna \"ACGT\" }, \
             literal { length 5, seq-data iupacna \"AC\" } }",
            false,
        ),
        (fill.clone(), fill)
    );
}

/// The subject Bioseqs of a strategy are read from the lines that NCBI's reader made them from
/// (their `DefLine`, as NCBI's archive of the import writes them whole): a title with `>` keeps it,
/// the line keeps its control byte and its spaces at the end, and with `-parse_deflines` the
/// records keep those lines in place of the `lcl|Subject_N` lines that their ids are read from
/// (NCBI BLAST+ 2.17.0, official build, probe U11C of line RG-XT 2026-12-23: a strategy exported
/// from these deflines and imported with `-outfmt 11` and `-parse_deflines -outfmt 11`). A Bioseq
/// without a `DefLine`, or whose `DefLine` does not give its title, is written as `CFastaOstream`
/// writes it, and keeps the line read.
#[test]
fn a_strategys_subject_is_read_from_the_line_its_bioseq_was_read_from() {
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    let user = |line: &str| {
        format!(
            "user {{ type str \"CFastaReader\", data {{ {{ label str \"DefLine\", data str \"{line}\" }} }} }}, "
        )
    };
    let seq = |n: usize, descr: &str| {
        format!(
            "seq {{ id {{ local str \"Subject_{n}\" }}, descr {{ {descr} }}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"ACGT\" }} }}"
        )
    };
    let text = format!(
        "Bioseq-set ::= {{ seq-set {{ {}, {}, {}, {}, {}, {} }} }}",
        seq(
            1,
            &format!(
                "{}title \"sn1 a->b, back\\slash and \"\"q\"\"\"",
                user(r#">sn1 a->b, back\\slash and \""q\""  "#)
            )
        ),
        seq(
            2,
            &format!("{}title \"sn2 tab\"", user(r">sn2 tab\there > beta"))
        ),
        seq(3, "title \"sn3 a>c\""),
        seq(4, &format!("{}title \"sn4 its own\"", user(">other words"))),
        // A text that `NStr::PrintableString` does not write (`\q`), and a carriage return.
        seq(5, &format!("{}title \"sn5 aqb\"", user(r">sn5 a\qb"))),
        seq(6, &format!("{}title \"sn6 a\"", user(r">sn6 a\rb"))),
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap_or_else(|error| panic!("{error:?}"));
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseqs: Vec<V<'_>> = set
        .field(member::bioseq_set::SEQ_SET)
        .items()
        .map(|entry| entry.choice().1)
        .collect();
    let lines = |parse_deflines: bool| {
        let (rendered, kept) =
            render_subjects(&bioseqs, parse_deflines, Text::held()).expect("the subjects");
        let kept: Option<Vec<Vec<u8>>> = kept.map(|kept| {
            // No Bioseq here holds a Seq-hist alignment.
            assert!(kept.iter().all(|line| !line.hist), "{kept:?}");
            kept.iter().map(|line| line.line.to_vec()).collect()
        });
        (bytes(rendered), kept)
    };
    let own = [
        &b">sn1 a->b, back\\slash and \"q\"  "[..],
        b">sn2 tab\there > beta",
    ];
    let (text, kept) = lines(false);
    assert_eq!(
        String::from_utf8_lossy(&text),
        format!(
            "{}\nACGT\n{}\nACGT\n>sn3 a_c\nACGT\n>sn4 its own\nACGT\n>sn5 aqb\nACGT\n>sn6 a\nACGT\n",
            String::from_utf8_lossy(own[0]),
            String::from_utf8_lossy(own[1])
        )
    );
    assert_eq!(kept, None);
    let (text, kept) = lines(true);
    assert_eq!(
        String::from_utf8_lossy(&text),
        ">lcl|Subject_1 sn1 a->b, back\\slash and \"q\"  \nACGT\n\
         >lcl|Subject_2 sn2 tab\there > beta\nACGT\n\
         >lcl|Subject_3 sn3 a_c\nACGT\n\
         >lcl|Subject_4 sn4 its own\nACGT\n\
         >lcl|Subject_5 sn5 aqb\nACGT\n\
         >lcl|Subject_6 sn6 a\nACGT\n"
    );
    assert_eq!(
        kept,
        Some(vec![
            own[0].to_vec(),
            own[1].to_vec(),
            b">lcl|Subject_3 sn3 a_c".to_vec(),
            b">lcl|Subject_4 sn4 its own".to_vec(),
            b">lcl|Subject_5 sn5 aqb".to_vec(),
            b">lcl|Subject_6 sn6 a".to_vec(),
        ])
    );
    // The reader gives each record the line it keeps, its id and title from the line read.
    let mut source = crate::blastinput::fasta_reader::FastaInputSource::from_bytes(
        &text,
        crate::blastinput::fasta_reader::ReaderConfig::subject("BLASTN", false, false)
            .with_defline(true)
            .with_parse_deflines(true),
    );
    source.keep_lines(kept.map(|kept| {
        kept.into_iter()
            .map(|line| crate::blastinput::fasta_reader::KeptLine {
                line: line.into_boxed_slice(),
                hist: false,
            })
            .collect::<Vec<_>>()
            .into()
    }));
    let records = crate::blastinput::fasta_reader::read_all(&mut source, &mut |_| Ok(()))
        .expect("the records");
    let read: Vec<(Option<&[ParsedSeqId]>, &[u8], &[u8])> = records
        .iter()
        .map(|record| {
            (
                record.believed().map(|ids| &ids.ids[..]),
                &record.title[..],
                record.archive_defline().unwrap_or_default(),
            )
        })
        .collect();
    assert_eq!(read.len(), 6);
    assert_eq!(read[0].1, b"sn1 a->b, back\\slash and \"q\"");
    assert_eq!(read[0].2, own[0]);
    assert_eq!(read[1].1, b"sn2 tab");
    assert_eq!(read[1].2, own[1]);
    assert_eq!(read[2].2, b">lcl|Subject_3 sn3 a_c");
    // Every record's ids are those of its `lcl|Subject_N` line, also where it keeps its own line.
    for (at, (ids, _, _)) in read.iter().enumerate() {
        let subject = format!("Subject_{}", at + 1).into_bytes();
        assert_eq!(
            *ids,
            Some(&[ParsedSeqId::Local(ObjectId::Str(subject))][..]),
            "record {at}"
        );
    }
}

/// The subject Bioseqs of a strategy that NCBI's reader read with `-parse_deflines` from first
/// words with a range (NCBI BLAST+ 2.17.0's export of `blastn -subject <file> -parse_deflines`,
/// probe U11E of line RG-XT, 2026-12-24): each has the generated id `Subject_N`, the title after
/// the first word, its line as `DefLine`, and the Seq-hist alignment to the line's id, which NCBI's
/// archive of the import holds as the strategy does. The import reads each from the text whose
/// title is the Bioseq's, with and without `-parse_deflines`, and its record keeps the Bioseq's
/// line and the mark of its alignment, from which the archive's Bioseq writer gives NCBI's
/// alignment again (review RVU11 F1: the line was not taken as the Bioseq's, so the record read
/// `CFastaOstream`'s title, kept another line and wrote no alignment). Whether the Bioseq holds one
/// is its own (review RVU11C F3, probe RVU11C of `>sr:5-60<TAB>sr:5-60`): NCBI's exports of that
/// line with and without `-parse_deflines` give the same `DefLine` and title, and only the first an
/// alignment, which the import of each writes or does not.
#[test]
fn a_ranged_subject_of_a_parse_deflines_export_keeps_its_line_and_alignment() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::report::archive::requests::RequestRecord;
    // The Seq-hist alignment of NCBI's reader (`xCreateAlignment`) of the id `old` with the 0-based
    // start `start` and the length `len` (the minus strand: `strands`).
    let hist = |n: usize, old: &str, start: u32, len: u32, minus: bool| {
        format!(
            ", hist {{ assembly {{ {{ type partial, dim 2, segs denseg {{ dim 2, numseg 1, ids {{ local str \"Subject_{n}\", local str \"{old}\" }}, starts {{ 0, {start} }}, lens {{ {len} }}{} }} }} }} }}",
            if minus { ", strands { plus, minus }" } else { "" }
        )
    };
    let seq = |n: usize, line: &str, title: &str, hist: &str| {
        format!(
            "seq {{ id {{ local str \"Subject_{n}\" }}, descr {{ user {{ type str \"CFastaReader\", data {{ {{ label str \"DefLine\", data str \"{line}\" }} }} }}{title} }}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"ACGT\"{hist} }} }}"
        )
    };
    let text = format!(
        "Bioseq-set ::= {{ seq-set {{ {}, {}, {}, {} }} }}",
        seq(
            1,
            ">sn1:20-50 a->b x",
            ", title \"a->b x\"",
            &hist(1, "sn1", 19, 31, false)
        ),
        seq(2, ">sn2:c60-30", "", &hist(2, "sn2", 59, 31, true)),
        // NCBI's `-parse_deflines` export of `>sr:5-60<TAB>sr:5-60`, and its export without it.
        seq(
            3,
            r">sr:5-60\tsr:5-60",
            ", title \"sr:5-60\"",
            &hist(3, "sr", 4, 56, false)
        ),
        seq(4, r">sr:5-60\tsr:5-60", ", title \"sr:5-60\"", ""),
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap_or_else(|error| panic!("{error:?}"));
    let set = V::new(named::BIOSEQ_SET, &value);
    let bioseqs: Vec<V<'_>> = set
        .field(member::bioseq_set::SEQ_SET)
        .items()
        .map(|entry| entry.choice().1)
        .collect();
    let own = [
        &b">sn1:20-50 a->b x"[..],
        b">sn2:c60-30",
        b">sr:5-60\tsr:5-60",
        b">sr:5-60\tsr:5-60",
    ];
    let alignments = [
        Some(
            r#"hist{assembly{{typepartial,dim2,segsdenseg{dim2,numseg1,ids{localstr"Subject_1",localstr"sn1"},starts{0,19},lens{31}}}}}"#,
        ),
        Some(
            r#"hist{assembly{{typepartial,dim2,segsdenseg{dim2,numseg1,ids{localstr"Subject_2",localstr"sn2"},starts{0,59},lens{31},strands{plus,minus}}}}}"#,
        ),
        Some(
            r#"hist{assembly{{typepartial,dim2,segsdenseg{dim2,numseg1,ids{localstr"Subject_3",localstr"sr"},starts{0,4},lens{56}}}}}"#,
        ),
        None,
    ];
    for (parse_deflines, read_text) in [
        (
            false,
            "> a->b x\nACGT\n>\nACGT\n>sr:5-60\tsr:5-60\nACGT\n>sr:5-60\tsr:5-60\nACGT\n",
        ),
        (
            true,
            ">lcl|Subject_1  a->b x\nACGT\n>lcl|Subject_2\nACGT\n\
             >lcl|Subject_3 sr:5-60\tsr:5-60\nACGT\n>lcl|Subject_4 sr:5-60\tsr:5-60\nACGT\n",
        ),
    ] {
        let (rendered, kept) =
            render_subjects(&bioseqs, parse_deflines, Text::held()).expect("the subjects");
        let rendered = bytes(rendered);
        assert_eq!(String::from_utf8_lossy(&rendered), read_text);
        let kept = kept.expect("the lines the records keep");
        assert_eq!(
            kept.iter()
                .map(|line| (&line.line[..], line.hist))
                .collect::<Vec<_>>(),
            [
                (own[0], true),
                (own[1], true),
                (own[2], true),
                (own[3], false)
            ]
        );
        let mut source = FastaInputSource::from_bytes(
            &rendered,
            ReaderConfig::subject("BLASTN", false, false)
                .with_defline(true)
                .with_parse_deflines(parse_deflines),
        );
        source.keep_lines(Some(kept));
        let records = read_all(&mut source, &mut |_| Ok(())).expect("the records");
        assert_eq!(records.len(), 4);
        for (at, record) in records.iter().enumerate() {
            assert_eq!(record.local_id, format!("Subject_{}", at + 1));
            assert_eq!(record.archive_defline(), Some(own[at]));
            let mut buf = Vec::new();
            let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
            crate::report::archive::bioseq::write_bioseq(&mut enc, &record.bioseq(false));
            assert_eq!(enc.error(), None);
            let written: String = String::from_utf8(buf).unwrap().split_whitespace().collect();
            match alignments[at] {
                Some(alignment) => assert!(
                    written.contains(alignment),
                    "{parse_deflines} {at}: {written}"
                ),
                None => assert!(
                    !written.contains("hist{"),
                    "{parse_deflines} {at}: {written}"
                ),
            }
        }
        assert_eq!(records[0].title, b"a->b x");
        assert_eq!(records[1].title, b"");
        assert_eq!(records[2].title, b"sr:5-60");
        assert_eq!(records[3].title, b"sr:5-60");
    }
}

/// The refusals of a Bioseq that the one writer of queries and subjects (`FastaOstream`) makes
/// name the part they refuse: a query of the strategy's query set (`render_queries`), a subject
/// of its subject Bioseqs (`render_subjects`; probe `blastn.more` of line WPUB, 2026-12-21: a
/// subject with a comment descriptor was refused as "a query's"). A refusal of the letters, which
/// the formatter's setup of a subject also reads (`check_setup_letters`), names neither, as the
/// formatter's own map of a Bioseq does not (`seq_vector`).
#[test]
fn a_refusal_names_the_query_or_the_subject_it_refuses() {
    let refusals = |bioseq: &str| {
        let text = format!("Bioseq-set ::= {{ seq-set {{ seq {{ {bioseq} }} }} }}");
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        assert!(posts.is_empty(), "{posts:?}");
        let value = value.unwrap_or_else(|error| panic!("{error:?}"));
        let set = V::new(named::BIOSEQ_SET, &value);
        let entry = set
            .field(member::bioseq_set::SEQ_SET)
            .item(0)
            .expect("one entry");
        let refused = |rendered: Result<Rendered, RenderError>| match rendered {
            Err(RenderError::Unsupported(part)) => part,
            other => panic!("{bioseq}: {other:?}"),
        };
        (
            refused(render_queries(set, Text::held())),
            refused(
                render_subjects(&[entry.choice().1], false, Text::held())
                    .map(|(rendered, _)| rendered),
            ),
        )
    };
    let id = "id { local str \"Subject_1\" }";
    let raw = "inst { repr raw, mol na, length 4, seq-data iupacna \"ACGT\" }";
    for (bioseq, query, subject) in [
        (
            format!("{id}, descr {{ comment \"c\" }}, {raw}"),
            "a query's comment descriptor",
            "a subject's comment descriptor",
        ),
        (
            format!("{id}, descr {{ user {{ type str \"Other\", data {{ }} }} }}, {raw}"),
            "a query's user object of type Other",
            "a subject's user object of type Other",
        ),
        (
            format!("{id}, inst {{ repr map, mol na, length 4 }}"),
            "a segmented or map query Bioseq without a title",
            "a segmented or map subject Bioseq without a title",
        ),
        (
            format!("id {{ giim {{ id 5 }} }}, {raw}"),
            "a giim Seq-id of a query",
            "a giim Seq-id of a subject",
        ),
        (
            format!("{id}, descr {{ title \"t\" }}, inst {{ repr seg, mol na, length 4, ext seg {{ }} }}"),
            "a Bioseq made of other Bioseqs (seg, ref or a delta's location)",
            "a Bioseq made of other Bioseqs (seg, ref or a delta's location)",
        ),
    ] {
        assert_eq!(
            refusals(&bioseq),
            (query.to_string(), subject.to_string()),
            "{bioseq}"
        );
    }
}

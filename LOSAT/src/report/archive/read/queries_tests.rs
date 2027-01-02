//! The query sets of probe `F/f2/tools/qprobe.py` (NCBI BLAST+ 2.17.0 on ws, 2026-11-20): each
//! case's Bioseq-set as NCBI's strategy held it (`<case>.asn`), and what NCBI did with it: the
//! FASTA text of its temporary file (`<case>.fasta`) or the exception it reported
//! (`<case>.exception`, the report's lines in the probe build's tree). `cases.tsv` says which
//! cases LOSAT refuses and why.

use super::*;
use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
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

/// The text of the subjects `bioseqs` (`render_subjects`) and the ids beside it.
fn rendered_subjects(
    bioseqs: &[V<'_>],
    protein: bool,
    parse_deflines: bool,
) -> Result<(Vec<u8>, Option<StrategySubjects>), RenderError> {
    render_subjects(bioseqs, protein, parse_deflines, Text::held())
        .map(|(text, ids)| (bytes(text), ids))
}

/// The records that the `-subject` reader makes of the text of a strategy's subjects and the ids
/// beside it (`ImportRun::subject_source`), or the text of its error.
fn read_subjects(
    text: &[u8],
    ids: Option<StrategySubjects>,
    protein: bool,
) -> Result<Vec<FastaRecord>, String> {
    let program = if protein { "BLASTP" } else { "BLASTN" };
    let config = ReaderConfig::subject(program, protein, false)
        .with_defline(true)
        .with_of_bioseqs(true);
    let mut source = FastaInputSource::from_bytes(text, config);
    source.set_strategy_subjects(ids.map(std::sync::Arc::new));
    read_all(&mut source, &mut |post| {
        panic!("{}", String::from_utf8_lossy(post))
    })
    .map_err(|error| error.to_string())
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

/// The definition lines of NCBI BLAST+ 2.17.0 (probe of 2026-12-08, the `D58.*` import rows:
/// the `Query=` lines of NCBI's report of each query set): the descriptors of the sets of an
/// entry join its Bioseqs' through the generator (a set's title only for a PDB query, the first
/// BioSource the innermost set's), and the queries set is no parent.
#[test]
fn the_sets_of_an_entry_are_its_bioseqs_parents() {
    const SOURCE: &str = "source { org { taxname \"Homo sapiens\" } }";
    let protein = |ids: &str, descr: &str| {
        let descr = if descr.is_empty() {
            String::new()
        } else {
            format!("descr {{ {descr} }}, ")
        };
        format!("seq {{ id {{ {ids} }}, {descr}inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"ACDE\" }} }}")
    };
    let q1 = |descr: &str| protein("local str \"Q1\"", descr);
    let set = |descr: &str, entries: &[String]| {
        format!(
            "set {{ descr {{ {descr} }}, seq-set {{ {} }} }}",
            entries.join(", ")
        )
    };
    let cases = [
        // d58_title, d58_other, d58_source: one nested set.
        (String::new(), vec![set("title \"settitle\"", &[q1("")])], ">lcl|Q1 unnamed protein product\n"),
        (String::new(), vec![set("molinfo { biomol peptide }, comment \"c\"", &[q1("")])], ">lcl|Q1 unnamed protein product\n"),
        (String::new(), vec![set(SOURCE, &[q1("")])], ">lcl|Q1 unnamed protein product [Homo sapiens]\n"),
        // d58t_title, d58t_source: the queries set's own descriptors.
        ("descr { title \"settitle\" }, ".to_string(), vec![q1("")], ">lcl|Q1 unnamed protein product\n"),
        (format!("descr {{ {SOURCE} }}, "), vec![q1("")], ">lcl|Q1 unnamed protein product\n"),
        // x_own_source, x_own_title_set_source, x_two_levels, x_inner_source_first.
        (String::new(), vec![q1(SOURCE)], ">lcl|Q1 unnamed protein product [Homo sapiens]\n"),
        (String::new(), vec![set(SOURCE, &[q1("title \"abc def\"")])], ">lcl|Q1 abc def\n"),
        (
            String::new(),
            vec![set("source { org { taxname \"Mus musculus\" } }", &[set("title \"inner\"", &[q1("")])])],
            ">lcl|Q1 unnamed protein product [Mus musculus]\n",
        ),
        (
            String::new(),
            vec![set("source { org { taxname \"Mus musculus\" } }", &[set(SOURCE, &[q1("")])])],
            ">lcl|Q1 unnamed protein product [Homo sapiens]\n",
        ),
        // x_set_unverified, x_pdb_set_title.
        (
            String::new(),
            vec![set("user { type str \"Unverified\", data { { label str \"Type\", data str \"Organism\" } } }", &[q1("")])],
            ">lcl|Q1 UNVERIFIED_ORG: unnamed protein product\n",
        ),
        (
            String::new(),
            vec![set("title \"settitle\"", &[protein("pdb { mol \"1ABC\", chain-id \"A\" }", "")])],
            ">pdb|1ABC|A settitle\n",
        ),
        // x_two_entries: a set's descriptors reach its own entry's Bioseqs only.
        (
            String::new(),
            vec![set(SOURCE, &[q1("")]), protein("local str \"Q2\"", "")],
            ">lcl|Q1 unnamed protein product [Homo sapiens]\nACDE\n>lcl|Q2 unnamed protein product\n",
        ),
        // x_sibling_after_set: a Bioseq after a nested set has the outer set only.
        (
            String::new(),
            vec![set(
                "source { org { taxname \"Mus musculus\" } }",
                &[set(SOURCE, &[q1("")]), protein("local str \"Q2\"", "")],
            )],
            ">lcl|Q1 unnamed protein product [Homo sapiens]\nACDE\n>lcl|Q2 unnamed protein product [Mus musculus]\n",
        ),
    ];
    for (top, entries, want) in cases {
        let text = format!(
            "Bioseq-set ::= {{ {top}seq-set {{ {} }} }}",
            entries.join(", ")
        );
        let got = render(text.as_bytes()).unwrap_or_else(|error| panic!("{text}: {error:?}"));
        let want = format!("{want}ACDE\n");
        assert_eq!(String::from_utf8_lossy(&got), want, "{text}");
    }
}

/// The walk of the query entries (`request::walk_entries`) gives each set before its entries,
/// depth first, with the number of sets above it in its entry, and `entry_bioseqs` reads each
/// Bioseq once in it: what a query's title and definition line take of its Bioseq is what
/// `BioseqReads::of` reads of it, and its parents are the descriptors of its sets, innermost
/// first.
#[test]
fn an_entry_is_walked_once_each_set_before_its_entries() {
    let text = "Bioseq-set ::= { seq-set { set { descr { title \"outer\" }, seq-set { set { descr \
                { title \"inner\" }, seq-set { seq { id { local str \"Q1\" }, inst { repr raw, mol \
                aa, length 4, seq-data ncbieaa \"ACDE\" } } } }, seq { id { local str \"Q2\" }, \
                inst { repr raw, mol dna, length 3, seq-data iupacna \"ACG\" } } } }, seq { id { \
                local str \"Q3\" }, inst { repr virtual, mol rna } } } }";
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap_or_else(|error| panic!("{error:?}"));
    let entries = || {
        V::new(named::BIOSEQ_SET, &value)
            .field(member::bioseq_set::SEQ_SET)
            .items()
    };
    let mut walked = Vec::new();
    let Ok(()) = request::walk_entries(entries(), |entry, depth| {
        let kind = match entry {
            Walked::Seq(_) => "seq",
            Walked::Set(_) => "set",
        };
        walked.push((kind, depth));
        Ok::<(), std::convert::Infallible>(())
    });
    assert_eq!(
        walked,
        [("set", 0), ("set", 1), ("seq", 2), ("seq", 1), ("seq", 0)]
    );
    let titles = |descrs: &[Value]| {
        descrs
            .iter()
            .map(|desc| {
                String::from_utf8_lossy(V::new(named::SEQDESC, desc).choice().1.str()).into_owned()
            })
            .collect::<Vec<_>>()
    };
    let mut queries = Vec::new();
    for entry in entries() {
        let (bioseqs, _) = entry_bioseqs(entry).expect("an entry without annotations");
        // One block of the entry's number of Bioseqs (counted before they are read).
        assert_eq!(bioseqs.capacity(), bioseqs.len());
        queries.extend(bioseqs);
    }
    assert_eq!(queries.len(), 3);
    for (query, (protein, length, parents)) in queries.iter().zip([
        (true, Some(4), vec!["inner", "outer"]),
        (false, Some(3), vec!["outer"]),
        (false, None, vec![]),
    ]) {
        let own = BioseqReads::of(query.bioseq.value().value);
        assert!(std::ptr::eq(query.reads.descr, own.descr));
        assert!(std::ptr::eq(query.reads.inst, own.inst));
        assert_eq!(
            (
                query.reads.shape.is_aa,
                query.reads.shape.is_na,
                query.reads.shape.repr
            ),
            (own.shape.is_aa, own.shape.is_na, own.shape.repr)
        );
        assert_eq!(query.reads.shape.length, own.shape.length);
        assert_eq!(query.reads.length, length);
        // What the query's line and letters are written from (`FastaOstream::write_title`) is what
        // the Bioseq itself gives.
        let inst = query.bioseq.value().field(member::bioseq::INST);
        assert_eq!(query.reads.shape.is_aa, protein);
        assert_eq!(query.bioseq.molecule() == MOL_AA, protein);
        assert_eq!(query.bioseq.length(), length);
        assert!(std::ptr::eq(query.reads.inst, inst.value));
        assert_eq!(inst.ty, member::bioseq::INST.ty);
        let sets: Vec<String> = query
            .parents
            .iter()
            .flat_map(|descrs| titles(descrs))
            .collect();
        assert_eq!(sets, parents);
    }
}

/// The attach of a query entry (probe of 2026-12-24, NCBI BLAST+ 2.17.0, the `D58.sid__*` import
/// rows): `AddTopLevelSeqEntry` registers each Bioseq-set's integer id before the set's entries
/// and each Bioseq's Seq-ids, and the first that the entry has registered before throws, a set's
/// id (`x_SetBioseq_setId`) or a Seq-id (`x_SetBioseqIds`), with or without descriptors and titles.
/// A `str` id and a negative one register nothing, the queries set's own id is attached nowhere,
/// and each entry is a scope of its own. The same holds at any depth: sets 100,000 deep, each with
/// an id of its own, are written as one set is, and the innermost repeating the outermost's id
/// throws, on a thread of the test harness's default stack (2 MiB).
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_query_entry_registers_its_set_ids_in_ncbis_attach_order() {
    const SET_ID: &str = "ncbi::objects::CTSE_Info::x_SetBioseq_setId";
    const BIOSEQ_ID: &str = "ncbi::objects::CTSE_Info::x_SetBioseqIds";
    const SRC: &str = "descr { source { org { taxname \"Mus musculus\" } } }, ";
    const INNER: &str = "descr { title \"inner\" }, ";
    const TITLE: &str = "descr { title \"own title\" }, ";
    const DUP_Q1: &str = "duplicate Bioseq id lcl|Q1 present in\n  seq1: lcl|Q1\n  seq2: lcl|Q1";
    let q = |id: &str, descr: &str| {
        format!("seq {{ id {{ local str \"{id}\" }}, {descr}inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"ACDE\" }} }}")
    };
    let set = |id: &str, descr: &str, entries: &[String]| {
        let id = if id.is_empty() {
            String::new()
        } else {
            format!("id {id}, ")
        };
        format!("set {{ {id}{descr}seq-set {{ {} }} }}", entries.join(", "))
    };
    let (q1, q1t, q2t) = (q("Q1", ""), q("Q1", TITLE), q("Q2", TITLE));
    let one = std::slice::from_ref::<String>;
    let titled = ">lcl|Q1 own title";
    let set_id = |id: &str| Err((SET_ID, format!(" duplicate Bioseq_set id '{id}")));
    // (row, the queries set's own fields, its entries, the line of Q1 or the exception)
    let cases: Vec<(&str, &str, Vec<String>, Result<&str, (&str, String)>)> = vec![
        (
            "distinct",
            "",
            vec![set("id 1", SRC, &[set("id 2", INNER, one(&q1))])],
            Ok(">lcl|Q1 unnamed protein product [Mus musculus]"),
        ),
        (
            "repeat",
            "",
            vec![set("id 1", SRC, &[set("id 1", INNER, one(&q1))])],
            set_id("1"),
        ),
        (
            "repeat_titled",
            "",
            vec![set("id 1", SRC, &[set("id 1", INNER, one(&q1t))])],
            set_id("1"),
        ),
        (
            "distinct_titled",
            "",
            vec![set("id 1", SRC, &[set("id 2", INNER, one(&q1t))])],
            Ok(titled),
        ),
        (
            "repeat_no_descr",
            "",
            vec![set("id 1", "", &[set("id 1", "", one(&q1t))])],
            set_id("1"),
        ),
        (
            "repeat_then_bioseq",
            "",
            vec![set("id 1", "", &[q1t.clone(), set("id 1", "", one(&q1t))])],
            set_id("1"),
        ),
        (
            "bioseq_then_repeat",
            "",
            vec![set(
                "id 1",
                "",
                &[q1t.clone(), q1t.clone(), set("id 1", "", one(&q2t))],
            )],
            Err((BIOSEQ_ID, DUP_Q1.to_string())),
        ),
        (
            "str_repeat",
            "",
            vec![set("str \"a\"", "", &[set("str \"a\"", "", one(&q1t))])],
            Ok(titled),
        ),
        (
            "negative_repeat",
            "",
            vec![set("id -1", "", &[set("id -1", "", one(&q1t))])],
            Ok(titled),
        ),
        (
            "zero_repeat",
            "",
            vec![set("id 0", "", &[set("id 0", "", one(&q1t))])],
            set_id("0"),
        ),
        (
            "siblings",
            "",
            vec![set(
                "",
                "",
                &[set("id 5", "", one(&q1t)), set("id 5", "", one(&q2t))],
            )],
            set_id("5"),
        ),
        (
            "two_entries",
            "",
            vec![set("id 1", "", one(&q1t)), set("id 1", "", one(&q2t))],
            Ok(titled),
        ),
        (
            "queries_set_id",
            "id id 1, ",
            vec![set("id 1", "", one(&q1t))],
            Ok(titled),
        ),
    ];
    let check = |case: &str, text: String, want: Result<&str, (&str, String)>| {
        let got = std::thread::Builder::new()
            .stack_size(2 << 20)
            .spawn(move || render(text.as_bytes()))
            .unwrap()
            .join()
            .expect("the import does not overflow its stack");
        match (want, got) {
            (Ok(line), Ok(bytes)) => {
                let got = String::from_utf8(bytes).unwrap();
                assert!(got.lines().any(|at| at == line), "{case}: {got}");
            }
            (Err((function, message)), Err(RenderError::Exception(e))) => assert_eq!(
                (e.site().function, e.get_msg()),
                (Some(function), message.as_bytes()),
                "{case}"
            ),
            (want, got) => panic!("{case}: {want:?}, got {got:?}"),
        }
    };
    for (case, own, entries, want) in cases {
        let text = format!(
            "Bioseq-set ::= {{ {own}seq-set {{ {} }} }}",
            entries.join(", ")
        );
        check(case, text, want);
    }
    const NEST: usize = 100_000;
    for (innermost, want) in [(NEST, Ok(titled)), (1, set_id("1"))] {
        let mut text = String::from("Bioseq-set ::= { seq-set { ");
        for depth in 1..=NEST {
            let id = if depth == NEST { innermost } else { depth };
            text.push_str(&format!("set {{ id id {id}, seq-set {{ "));
        }
        text.push_str(&q1t);
        text.push_str(&" } }".repeat(NEST));
        text.push_str(" } }");
        check("deep", text, want);
    }
}

/// Titles through the entry's index (probe of 2026-12-09, NCBI BLAST+ 2.17.0, the `Query=` lines;
/// the `QT.*` import rows): a query's title is makeblastdb's in its entry. A delta query's
/// suffix counts the pieces of its map, which the entry's index reads (HTGS-1 drops the own
/// title; HTGS-2 from a set; the UNORDERED keyword of a set). A `ref` query whose reference finds
/// a Bioseq of its entry reads on through that Bioseq's descriptors and its sets' (its molinfo,
/// its title where the query has none, and on through its own reference), but not its source,
/// and no title after a Bioseq whose descriptors held one (a set's title of the chain is none).
#[test]
fn a_querys_title_reads_its_map_and_its_reference_chain() {
    const SRC: &str = "source { org { taxname \"Homo sapiens\" } }";
    const TSA: &str = "molinfo { biomol mRNA, tech tsa }";
    const N22: &str = "ACGTACGTACGTACGTACGTAC";
    let (a, b) = ("ACGTACGTACG", "TACGTACGTAC");
    let descr = |descr: &str| {
        if descr.is_empty() {
            String::new()
        } else {
            format!("descr {{ {descr} }}, ")
        }
    };
    let seq = |id: &str, d: &str, inst: &str| {
        format!(
            "seq {{ id {{ local str \"{id}\" }}, {}inst {{ {inst} }} }}",
            descr(d)
        )
    };
    let nraw = |id: &str, d: &str| {
        seq(
            id,
            d,
            &format!("repr raw, mol dna, length 22, seq-data iupacna \"{N22}\""),
        )
    };
    let praw = |id: &str, d: &str| {
        seq(
            id,
            d,
            "repr raw, mol aa, length 4, seq-data ncbieaa \"ACDE\"",
        )
    };
    let nref = |id: &str, to: &str, d: &str| {
        seq(id, d, &format!("repr ref, mol dna, length 22, seq-data iupacna \"{N22}\", ext ref whole local str \"{to}\""))
    };
    let pref = |id: &str, to: &str, d: &str| {
        seq(id, d, &format!("repr ref, mol aa, length 4, seq-data ncbieaa \"ACDE\", ext ref whole local str \"{to}\""))
    };
    // A delta query of letters `a`, a gap of `gap` and letters `b` (then `a` after a second gap).
    let ndelta = |d: &str, gaps: &[u32]| {
        let mut pieces = vec![format!("literal {{ length 11, seq-data iupacna \"{a}\" }}")];
        for (i, gap) in gaps.iter().enumerate() {
            let letters = if i % 2 == 0 { b } else { a };
            pieces.push(format!("literal {{ length {gap} }}"));
            pieces.push(format!(
                "literal {{ length 11, seq-data iupacna \"{letters}\" }}"
            ));
        }
        let length = 11 * (gaps.len() as u32 + 1) + gaps.iter().sum::<u32>();
        seq(
            "Q1",
            d,
            &format!(
                "repr delta, mol dna, length {length}, ext delta {{ {} }}",
                pieces.join(", ")
            ),
        )
    };
    let set = |d: &str, entries: &[String]| {
        format!("set {{ {}seq-set {{ {} }} }}", descr(d), entries.join(", "))
    };
    let cases = [
        // htgs1_gap, htgs2_set_2gaps, unordered_set.
        (
            ndelta(
                "title \"t1\", molinfo { biomol genomic, tech htgs-1 }",
                &[8],
            ),
            ", *** SEQUENCING IN PROGRESS ***, 2 unordered pieces",
        ),
        (
            set(
                "molinfo { biomol genomic, tech htgs-2 }",
                &[ndelta("title \"t2\"", &[5, 6])],
            ),
            ", *** SEQUENCING IN PROGRESS ***, 3 ordered pieces",
        ),
        (
            set(
                "genbank { keywords { \"UNORDERED\" } }",
                &[ndelta("title \"t6\"", &[3])],
            ),
            "t6, 2 unordered pieces",
        ),
        // a_tsa, f_chain2, e_source_skipped, h_title_on_target_set, i_title_after_own,
        // k_target_earlier.
        (
            set("", &[nref("Q1", "Q2", "title \"abc\""), nraw("Q2", TSA)]),
            "TSA: abc, mRNA sequence",
        ),
        (
            set(
                "",
                &[
                    nref("Q1", "Q2", "title \"abc\""),
                    nref("Q2", "Q3", "title \"t2\""),
                    nraw("Q3", TSA),
                ],
            ),
            "TSA: abc, mRNA sequence",
        ),
        (
            set(
                "",
                &[
                    pref("Q1", "Q2", ""),
                    praw("Q2", &format!("title \"q2\", {SRC}")),
                ],
            ),
            "q2",
        ),
        (
            set(
                "",
                &[
                    pref("Q1", "Q2", ""),
                    set("title \"settitle\"", &[praw("Q2", "")]),
                ],
            ),
            "unnamed protein product",
        ),
        (
            set(
                "",
                &[
                    pref("Q1", "Q2", "title \"own\""),
                    praw("Q2", "title \"q2\""),
                ],
            ),
            "own",
        ),
        (
            set(
                "",
                &[
                    praw("Q2", &format!("title \"q2\", {SRC}")),
                    pref("Q1", "Q2", ""),
                ],
            ),
            "q2",
        ),
    ];
    for (entry, want) in cases {
        let text = format!("Bioseq-set ::= {{ seq-set {{ {entry} }} }}");
        let got = render(text.as_bytes()).unwrap_or_else(|error| panic!("{text}: {error:?}"));
        let got = String::from_utf8_lossy(&got);
        let line = got
            .lines()
            .find(|line| line.starts_with(">lcl|Q1 "))
            .unwrap_or_else(|| panic!("{text}: {got}"));
        assert_eq!(line, format!(">lcl|Q1 {want}"), "{text}");
    }
}

/// The query sets nest to any depth (PD-LOSAT-NCBI-DEFECTS exception 15; NCBI BLAST+ 2.17.0 ends
/// with a segmentation fault from about 5,000 levels with a stack of 8 MiB): a query whose Bioseq
/// sits 100,000 Bioseq-sets deep has the definition line it has one set deep, on a thread of the
/// test harness's default stack (2 MiB). The titles of the delta query of HTGS-1 and of the
/// reference chain (cases 4 and 5) read the feature index of the entry; the first three, queries
/// of letters without an `AutodefOptions` user object (no title, the source of the outermost set
/// over a query), and the last one, titled, are titled without one (`QueryEntryRule`: the index
/// only where it answers a title). Each title is NCBI's for the same query in one set or none (rows `D58.d58__none`,
/// `D58.d58__source`, `D58.n__set_source`, `QT.pieces_htgs1_gap`, `QT.ref_a_tsa`).
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_query_sets_nest_to_any_depth_titles_its_queries_as_one_set_does() {
    const NEST: usize = 100_000;
    const SRC: &str = "descr { source { org { taxname \"Homo sapiens\" } } }, ";
    const N22: &str = "repr raw, mol dna, length 22, seq-data iupacna \"ACGTACGTACGTACGTACGTAC\"";
    let praw = |id: &str, descr: &str| {
        format!("seq {{ id {{ local str \"{id}\" }}, {descr}inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"ACDE\" }} }}")
    };
    let delta = "seq { id { local str \"Q1\" }, descr { title \"t1\", molinfo { biomol genomic, tech htgs-1 } }, inst { repr delta, mol dna, length 30, ext delta { literal { length 11, seq-data iupacna \"ACGTACGTACG\" }, literal { length 8 }, literal { length 11, seq-data iupacna \"TACGTACGTAC\" } } } }";
    let chain = format!(
        "seq {{ id {{ local str \"Q1\" }}, descr {{ title \"abc\" }}, inst {{ repr ref, mol dna, length 22, seq-data iupacna \"ACGTACGTACGTACGTACGTAC\", ext ref whole local str \"Q2\" }} }}, seq {{ id {{ local str \"Q2\" }}, descr {{ molinfo {{ biomol mRNA, tech tsa }} }}, inst {{ {N22} }} }}"
    );
    let cases = [
        ("", praw("Q1", ""), "unnamed protein product"),
        (
            SRC,
            praw("Q1", ""),
            "unnamed protein product [Homo sapiens]",
        ),
        (
            SRC,
            format!("seq {{ id {{ local str \"Q1\" }}, inst {{ {N22} }} }}"),
            "Homo sapiens",
        ),
        (
            "",
            delta.to_string(),
            ", *** SEQUENCING IN PROGRESS ***, 2 unordered pieces",
        ),
        ("", chain, "TSA: abc, mRNA sequence"),
        ("", praw("Q1", "descr { title \"t\" }, "), "t"),
    ];
    for (descr, entries, want) in cases {
        for depth in [1, NEST] {
            // `descr` on the outermost of the `depth` sets.
            let text = format!(
                "Bioseq-set ::= {{ seq-set {{ set {{ {descr}seq-set {{ {}{entries}{} }} }} }} }}",
                "set { seq-set { ".repeat(depth - 1),
                " } }".repeat(depth - 1)
            );
            let got = std::thread::Builder::new()
                .stack_size(2 << 20)
                .spawn(move || {
                    render(text.as_bytes())
                        .map(|got| String::from_utf8_lossy(&got).into_owned())
                        .map_err(|error| format!("{error:?}"))
                })
                .unwrap()
                .join()
                .expect("the import does not overflow its stack");
            let got = got.unwrap_or_else(|error| panic!("{want} at {depth}: {error}"));
            let line = got
                .lines()
                .find(|line| line.starts_with(">lcl|Q1"))
                .unwrap_or_else(|| panic!("{want} at {depth}: {got}"));
            assert_eq!(line, format!(">lcl|Q1 {want}"), "at {depth}");
        }
    }
}

/// A query's locations and user fields nest to any depth (the reader reads any depth): an
/// untitled `seg` query whose ext is a `mix` or an `equiv` 100,000 levels deep around an `int`
/// (read by the feature index of the entry, `QueryEntryRule::index`), and a query whose
/// `AutodefOptions` user object has fields 100,000 levels deep (read by its title code), are
/// refused as they are one level deep, on a thread of the test harness's default stack (2 MiB).
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn a_querys_locations_and_user_fields_nest_to_any_depth() {
    const NEST: usize = 100_000;
    const N22: &str = "repr raw, mol dna, length 22, seq-data iupacna \"ACGTACGTACGTACGTACGTAC\"";
    const SEG: &str = "a segmented or map query Bioseq without a title";
    const USER: &str = "a query title made from an AutodefOptions user object";
    let q2 = format!(
        "seq {{ id {{ local str \"Q2\" }}, descr {{ molinfo {{ biomol mRNA, tech tsa }} }}, inst {{ {N22} }} }}"
    );
    let seg = |kind: &str, depth: usize| {
        format!(
            "seq {{ id {{ local str \"Q1\" }}, inst {{ repr seg, mol dna, length 22, ext seg {{ {}int {{ from 0, to 21, id local str \"Q2\" }}{} }} }} }}, {q2}",
            format!("{kind} {{ ").repeat(depth),
            " }".repeat(depth)
        )
    };
    let user = |depth: usize| {
        format!(
            "seq {{ id {{ local str \"Q1\" }}, descr {{ user {{ type str \"AutodefOptions\", data {{ {}{{ label str \"x\", data int 1 }}{} }} }} }}, inst {{ {N22} }} }}",
            "{ label str \"x\", data fields { ".repeat(depth),
            " } }".repeat(depth)
        )
    };
    let cases: [(&str, &dyn Fn(usize) -> String, &str); 3] = [
        ("seg mix", &|depth| seg("mix", depth), SEG),
        ("seg equiv", &|depth| seg("equiv", depth), SEG),
        ("user fields", &user, USER),
    ];
    for (case, entries, want) in cases {
        for depth in [1, NEST] {
            let text = format!(
                "Bioseq-set ::= {{ seq-set {{ set {{ seq-set {{ {} }} }} }} }}",
                entries(depth)
            );
            let got = std::thread::Builder::new()
                .stack_size(2 << 20)
                .spawn(move || match render(text.as_bytes()) {
                    Err(RenderError::Unsupported(part)) => part,
                    other => format!(
                        "{:?}",
                        other.map(|got| String::from_utf8_lossy(&got).into_owned())
                    ),
                })
                .unwrap()
                .join()
                .expect("the import does not overflow its stack");
            assert_eq!(got, want, "{case} at {depth}");
        }
    }
}

/// A `ref` query whose reference finds itself (probe of 2026-12-09 `c_self`: NCBI BLAST+ 2.17.0's
/// descriptor iterator never ends and the process dies by a segmentation fault) is refused.
#[test]
fn a_query_whose_reference_finds_itself_is_refused() {
    let text = "Bioseq-set ::= { seq-set { seq { id { local str \"Q1\" }, descr { title \"abc\" }, inst { repr ref, mol aa, length 4, seq-data ncbieaa \"ACDE\", ext ref whole local str \"Q1\" } } } }";
    match render(text.as_bytes()) {
        Err(RenderError::Unsupported(part)) => {
            assert_eq!(
                part,
                "a query Bioseq whose chain of references comes back to a Bioseq"
            );
        }
        other => panic!("{other:?}"),
    }
}

/// A nucleotide query without a title whose descriptors hold an `AutodefOptions` user object is
/// titled by `CAutoDef` (probe of 2026-12-08 `n_set_autodef`: `Homo sapiens sequence`), which the
/// import does not model: refused. A titled one keeps its title, and a protein's object is not
/// read (`GenerateDefline` runs `CAutoDef` for a nucleotide without a title; probe of 2026-12-13,
/// rows `D58.n__autodef_set_title`, `D58.x__autodef_own_title`).
#[test]
fn an_autodef_user_object_is_refused_only_where_cautodef_titles_the_query() {
    const AUTODEF: &str = "user { type str \"AutodefOptions\", data { { label str \"FeatureListType\", data str \"List All Features\" } } }";
    for (descr, inst, want) in [
        ("", "mol dna, length 4, seq-data iupacna \"ACGT\"", None),
        (
            "descr { title \"t2\" }, ",
            "mol dna, length 4, seq-data iupacna \"ACGT\"",
            Some(">lcl|Q1 t2\nACGT\n"),
        ),
        (
            "",
            "mol aa, length 4, seq-data ncbieaa \"ACDE\"",
            Some(">lcl|Q1 unnamed protein product\nACDE\n"),
        ),
        (
            "descr { title \"t3\" }, ",
            "mol aa, length 4, seq-data ncbieaa \"ACDE\"",
            Some(">lcl|Q1 t3\nACDE\n"),
        ),
    ] {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ set {{ descr {{ {AUTODEF} }}, seq-set {{ seq {{ id {{ local str \"Q1\" }}, {descr}inst {{ repr raw, {inst} }} }} }} }} }} }}"
        );
        match (render(text.as_bytes()), want) {
            (Err(RenderError::Unsupported(part)), None) => {
                assert_eq!(
                    part,
                    "a query title made from an AutodefOptions user object"
                );
            }
            (Ok(bytes), Some(want)) => assert_eq!(String::from_utf8_lossy(&bytes), want),
            (other, _) => panic!("{descr}{inst}: {other:?}"),
        }
    }
}

/// A map query without a title, its own or a set's, is refused: the generator's title of a map
/// Bioseq (`x_SetTitleFromMap`) is not modelled. With a title it is written (`r_map`).
#[test]
fn a_map_query_without_a_title_is_refused() {
    for descr in [
        "",
        "descr { source { org { taxname \"Homo sapiens\" } } }, ",
    ] {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ set {{ {descr}seq-set {{ seq {{ id {{ local str \"Q1\" }}, inst {{ repr map, mol na, length 4 }} }} }} }} }} }}"
        );
        match render(text.as_bytes()) {
            Err(RenderError::Unsupported(part)) => {
                assert_eq!(part, "a segmented or map query Bioseq without a title");
            }
            other => panic!("{descr}: {other:?}"),
        }
    }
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
/// (their `DefLine`): a title with `>` keeps it, the line keeps its control byte and its spaces at
/// the end, and with `-parse_deflines` the text of the line follows `lcl|Subject_N` (NCBI BLAST+ 2.17.0, official build, probe U11C of line RG-XT 2026-12-23: a
/// strategy exported from these deflines, whose reports show NCBI's `>`). A Bioseq without a
/// `DefLine`, or whose `DefLine` does not give its title, has the title as stored.
/// The archive of the import writes the Bioseqs themselves (`archive::ArchiveRequest::subjects`,
/// rows `I.<program>.sub.pd.f11` and `I.blastn.sub_odd.*`), not these records.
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
        "Bioseq-set ::= {{ seq-set {{ {}, {}, {}, {}, {}, {}, {}, {}, {} }} }}",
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
        // A text that `NStr::PrintableString` does not write (`\q`), and a carriage return, a line
        // feed and a NUL (each a line that LOSAT's reader does not read as one definition line).
        seq(5, &format!("{}title \"sn5 aqb\"", user(r">sn5 a\qb"))),
        seq(6, &format!("{}title \"sn6 a\"", user(r">sn6 a\rb"))),
        seq(7, &format!("{}title \"sn7 a\"", user(r">sn7 a\nb"))),
        seq(8, &format!("{}title \"sn8 a\"", user(r">sn8 a\0b"))),
        // `>?` would be a gap line.
        seq(9, &format!("{}title \"?100 a\"", user(">?100 a"))),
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
    let titles = [
        &b"sn1 a->b, back\\slash and \"q\""[..],
        b"sn2 tab",
        b"sn3 a>c",
        b"sn4 its own",
        b"sn5 aqb",
        b"sn6 a",
        b"sn7 a",
        b"sn8 a",
        b"?100 a",
    ];
    for (parse_deflines, lines) in [
        (
            false,
            ">sn1 a->b, back\\slash and \"q\"  \nACGT\n>sn2 tab\there > beta\nACGT\n\
             >sn3 a>c\nACGT\n>sn4 its own\nACGT\n>sn5 aqb\nACGT\n>sn6 a\nACGT\n\
             >sn7 a\nACGT\n>sn8 a\nACGT\n> ?100 a\nACGT\n",
        ),
        (
            true,
            ">lcl|Subject_1 sn1 a->b, back\\slash and \"q\"  \nACGT\n\
             >lcl|Subject_2 sn2 tab\there > beta\nACGT\n\
             >lcl|Subject_3 sn3 a>c\nACGT\n\
             >lcl|Subject_4 sn4 its own\nACGT\n\
             >lcl|Subject_5 sn5 aqb\nACGT\n\
             >lcl|Subject_6 sn6 a\nACGT\n\
             >lcl|Subject_7 sn7 a\nACGT\n\
             >lcl|Subject_8 sn8 a\nACGT\n\
             >lcl|Subject_9 ?100 a\nACGT\n",
        ),
    ] {
        let (text, ids) = rendered_subjects(&bioseqs, false, parse_deflines).expect("the subjects");
        assert_eq!(String::from_utf8_lossy(&text), lines);
        // Without the option the reader needs no ids: the path of any `-subject` file.
        assert_eq!(ids.is_some(), parse_deflines);
        let records = read_subjects(&text, ids, false).expect("the records");
        assert_eq!(records.len(), titles.len());
        for (at, (record, title)) in records.iter().zip(titles).enumerate() {
            let subject = format!("Subject_{}", at + 1);
            assert_eq!(record.title, title, "record {at}");
            assert_eq!(record.local_id, subject);
            let ids = [ParsedSeqId::Local(ObjectId::Str(subject.into_bytes()))];
            assert_eq!(
                record.believed().map(|believed| &believed.ids[..]),
                parse_deflines.then_some(&ids[..]),
                "record {at}"
            );
        }
    }
}

/// The subject Bioseqs of a strategy that NCBI's reader read with `-parse_deflines` from first
/// words with a range (NCBI BLAST+ 2.17.0's export of `blastn -subject <file> -parse_deflines`,
/// probe U11E of line RG-XT, 2026-12-24): each has the generated id `Subject_N`, the title after
/// the first word, its line as `DefLine`, and the Seq-hist alignment to the line's id. The import
/// reads each from the text whose title is the Bioseq's, with and without `-parse_deflines` (review
/// RVU11 F1: the line was not taken as the Bioseq's, so the record read `CFastaOstream`'s title).
/// The records read from that text are not marked: the archive writes the Bioseqs themselves
/// (`archive::ArchiveRequest::subjects`, `writer::write_read`), each with the alignment where the
/// strategy's Bioseq holds one and only there (review RVU11C F3, probe RVU11C of
/// `>sr:5-60<TAB>sr:5-60`: NCBI's exports of that line with and without `-parse_deflines` give the
/// same `DefLine` and title, and only the first an alignment; rows `I.<program>.sub_range.*`,
/// `I.blastn.sub_tab*.*`).
#[test]
fn a_ranged_subject_of_a_parse_deflines_export_is_read_from_its_line() {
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
    // The archive's subjects: the Bioseqs as the strategy holds them.
    for (at, bioseq) in bioseqs.iter().enumerate() {
        let mut buf = Vec::new();
        let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut buf);
        crate::report::archive::writer::write_read(&mut enc, *bioseq, &mut |_| {});
        assert_eq!(enc.error(), None);
        let written: String = String::from_utf8(buf).unwrap().split_whitespace().collect();
        match alignments[at] {
            Some(alignment) => assert!(written.contains(alignment), "{at}: {written}"),
            None => assert!(!written.contains("hist{"), "{at}: {written}"),
        }
    }
    for (parse_deflines, lines) in [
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
        let (text, ids) = rendered_subjects(&bioseqs, false, parse_deflines).expect("the subjects");
        assert_eq!(String::from_utf8_lossy(&text), lines);
        let records = read_subjects(&text, ids, false).expect("the records");
        assert_eq!(records.len(), 4);
        for (at, record) in records.iter().enumerate() {
            assert_eq!(record.local_id, format!("Subject_{}", at + 1));
            assert!(!record.archive_hist(), "{parse_deflines} {at}");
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
/// subject with a comment descriptor was refused as "a query's"). A refusal of the sequence map,
/// which the formatter's setup of a subject also reads (`check_setup_letters`), names neither, as
/// the formatter's own map of a Bioseq does not (`seq_vector`). A query's own descriptors that a
/// subject's title refuses are read as NCBI's title generator reads them (`query_title`, the
/// `D58.*` rows): such a query is written (`None`).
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
        let refused = |written: Result<(), RenderError>| match written {
            Err(RenderError::Unsupported(part)) => Some(part),
            Ok(()) => None,
            other => panic!("{bioseq}: {other:?}"),
        };
        (
            refused(render_queries(set, Text::held()).map(|_| ())),
            refused(
                rendered_subjects(&[entry.choice().1], bioseq.contains("mol aa"), false)
                    .map(|_| ()),
            ),
        )
    };
    let id = "id { local str \"Subject_1\" }";
    let raw = "inst { repr raw, mol na, length 4, seq-data iupacna \"ACGT\" }";
    for (bioseq, query, subject) in [
        // Letters that the FASTA reader leaves out of a subject or reads as another (NCBI searches
        // the Bioseq's own).
        (
            format!("{id}, inst {{ repr raw, mol aa, length 4, seq-data ncbieaa \"MK-L\" }}"),
            None,
            "a subject with a gap letter",
        ),
        (
            format!("{id}, inst {{ repr raw, mol aa, length 2, seq-data ncbistdaa '0C00'H }}"),
            None,
            "a subject with a gap letter",
        ),
        (
            format!(
                "{id}, inst {{ repr delta, mol aa, length 5, ext delta {{ literal {{ length 4, \
                 seq-data ncbieaa \"MKLV\" }}, literal {{ length 1 }} }} }}"
            ),
            None,
            "a subject with a gap letter",
        ),
        (
            format!("{id}, inst {{ repr raw, mol na, length 4, seq-data ncbi4na '1802'H }}"),
            None,
            "a subject with a gap letter",
        ),
        (
            format!("{id}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"AC*T\" }}"),
            None,
            "a subject with the letter `*`",
        ),
        (
            format!("{id}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"ACgT\" }}"),
            None,
            "a subject with the letter `g`",
        ),
        (
            format!("{id}, inst {{ repr raw, mol na, length 4, seq-data iupacna \"ACGU\" }}"),
            None,
            "a subject with the letter `U`",
        ),
        (
            format!("{id}, descr {{ comment \"c\" }}, {raw}"),
            None,
            "a subject's comment descriptor",
        ),
        (
            format!("{id}, descr {{ user {{ type str \"Other\", data {{ }} }} }}, {raw}"),
            None,
            "a subject's user object of type Other",
        ),
        (
            format!("{id}, inst {{ repr map, mol na, length 4 }}"),
            Some("a segmented or map query Bioseq without a title"),
            "a segmented or map subject Bioseq without a title",
        ),
        (
            format!("id {{ giim {{ id 5 }} }}, {raw}"),
            Some("a giim Seq-id of a query"),
            "a giim Seq-id of a subject",
        ),
        (
            format!("{id}, descr {{ title \"t\" }}, inst {{ repr seg, mol na, length 4, ext seg {{ }} }}"),
            Some("a Bioseq made of other Bioseqs (seg, ref or a delta's location)"),
            "a Bioseq made of other Bioseqs (seg, ref or a delta's location)",
        ),
    ] {
        assert_eq!(
            refusals(&bioseq),
            (query.map(str::to_string), Some(subject.to_string())),
            "{bioseq}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:870-916
/// The errors of NCBI's search for a strategy's subject whose letters it does not read: a letter
/// that is no residue of NCBIstdaa (a `*` is one in ncbieaa and none in IUPACaa), a subject of the
/// other molecule than the program searches, data shorter than the sequence. What the reader of
/// the text and NCBI read alike is written.
#[test]
fn a_strategys_subject_whose_letters_ncbi_does_not_read_is_ncbis_error() {
    let rendered = |protein: bool, inst: &str| {
        let text = format!(
            "Bioseq-set ::= {{ seq-set {{ seq {{ id {{ local str \"Subject_1\" }}, inst {{ {inst} \
             }} }} }} }}"
        );
        let (value, _) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
        let value = value.unwrap_or_else(|error| panic!("{error:?}"));
        let entry = V::new(named::BIOSEQ_SET, &value)
            .field(member::bioseq_set::SEQ_SET)
            .item(0)
            .expect("one entry");
        rendered_subjects(&[entry.choice().1], protein, false).map(|_| ())
    };
    let aa =
        |length: usize, data: &str| format!("repr raw, mol aa, length {length}, seq-data {data}");
    let residues = "Invalid residues found at positions";
    for (protein, inst, message) in [
        (true, aa(4, "iupacaa \"MK#L\""), format!("{residues} 2")),
        (true, aa(4, "iupacaa \"MKL*\""), format!("{residues} 3")),
        (true, aa(4, "ncbieaa \"mKL*\""), format!("{residues} 0")),
        (
            true,
            aa(4, "ncbistdaa '0C0A1C0B'H"),
            format!("{residues} 2"),
        ),
        (
            true,
            aa(9, "ncbieaa \"MK#L\""),
            "reference out of range of Seq-inst data: 9".to_string(),
        ),
        (
            false,
            aa(4, "ncbieaa \"ACGT\""),
            "Incompatible sequence codings: 8 -> 4".to_string(),
        ),
        (
            true,
            "repr raw, mol na, length 4, seq-data iupacna \"ACGT\"".to_string(),
            "Incompatible sequence codings: 1 -> 10".to_string(),
        ),
    ] {
        match rendered(protein, &inst) {
            Err(RenderError::Exception(exception)) => {
                assert_eq!(
                    String::from_utf8_lossy(exception.get_msg()),
                    message,
                    "{inst}"
                )
            }
            other => panic!("{inst}: {other:?}"),
        }
    }
    for (protein, inst) in [
        (true, aa(4, "ncbieaa \"MKL*\"")),
        (true, "repr virtual, mol aa, length 0".to_string()),
        (
            false,
            // The last half byte is past the length.
            "repr raw, mol na, length 3, seq-data ncbi4na '18F0'H".to_string(),
        ),
        (
            false,
            "repr delta, mol na, length 9, ext delta { literal { length 4, seq-data iupacna \
             \"ACGT\" }, literal { length 5 } }"
                .to_string(),
        ),
    ] {
        let written = rendered(protein, &inst);
        assert!(written.is_ok(), "{inst}: {written:?}");
    }
}

/// The `DefLine` of NCBI's FASTA reader, before the other descriptors of a Bioseq's `descr`.
fn defline(line: &str) -> String {
    format!(
        "user {{ type str \"CFastaReader\", data {{ {{ label str \"DefLine\", data str \"{line}\" }} }} }}"
    )
}

/// Calls `check` with the subject Bioseqs of a nucleotide program: each of `seqs` is the text of
/// its `id { ... }` and of its `descr { ... }` (empty for none), with the letters `ACGT`, or none
/// for the text `EMPTY` after the descriptors.
fn with_subjects<R>(seqs: &[(&str, String)], check: impl FnOnce(&[V<'_>]) -> R) -> R {
    let seqs: Vec<String> = seqs
        .iter()
        .map(|(ids, descr)| {
            let (descr, inst) = match descr.strip_suffix("EMPTY") {
                Some(descr) => (descr, "repr virtual, mol na, length 0"),
                None => (
                    &descr[..],
                    "repr raw, mol na, length 4, seq-data iupacna \"ACGT\"",
                ),
            };
            let descr = match descr {
                "" => String::new(),
                descr => format!("descr {{ {descr} }}, "),
            };
            format!("seq {{ id {{ {ids} }}, {descr}inst {{ {inst} }} }}")
        })
        .collect();
    let text = format!("Bioseq-set ::= {{ seq-set {{ {} }} }}", seqs.join(", "));
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ_SET, Names::STRATEGY);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.unwrap_or_else(|error| panic!("{text}: {error:?}"));
    let bioseqs: Vec<V<'_>> = V::new(named::BIOSEQ_SET, &value)
        .field(member::bioseq_set::SEQ_SET)
        .items()
        .map(|entry| entry.choice().1)
        .collect();
    check(&bioseqs)
}

/// A subject Bioseq of a strategy is read under its own ids and title, whatever they are (a strategy
/// that a run with `-subject` and `-parse_deflines` exported), with and without `-parse_deflines` at
/// the import (NCBI BLAST+ 2.17.0, probe STRATID of line WPUB, 2027-01-02). The ids are the
/// Bioseq's: also those that a definition line with them does not give.
#[test]
fn a_strategys_subject_is_read_under_its_own_ids() {
    let title = || "title \"my title\"".to_string();
    let read_from = |line: &str| format!("{}, title \"my title\"", defline(line));
    let seqs = [
        ("local str \"x\"", title(), "lcl|x my title"),
        ("local str \"s1;a,b~c\"", title(), "lcl|s1;a,b~c my title"),
        ("local id 12", title(), "lcl|12 my title"),
        (
            "local str \"Subject_70\"",
            title(),
            "lcl|Subject_70 my title",
        ),
        // The id that NCBI's reader gives a query: the subject keeps its own record.
        ("local str \"Query_1\"", title(), "lcl|Query_1 my title"),
        (
            "swissprot { name \"A_B\", accession \"P12347\", release \"reviewed\" }",
            title(),
            "sp|P12347|A_B my title",
        ),
        (
            "gi 12, genbank { accession \"AB000002\", version 1 }",
            title(),
            "gi|12|gb|AB000002.1| my title",
        ),
        (
            "general { db \"db\", tag str \"x\" }",
            title(),
            "gnl|db|x my title",
        ),
        ("local str \"y\"", String::new(), "lcl|y"),
        // The line that the ids were read from, where the Bioseq has it: an accession alone (no
        // release, which `sp|` gives), a name with a bar, a PDB entry without a chain.
        (
            "swissprot { accession \"P12345\" }",
            read_from(">P12345 my title"),
            "P12345 my title",
        ),
        (
            "local str \"Hsap|TP53\"",
            read_from(">Hsap|TP53  my title"),
            "Hsap|TP53  my title",
        ),
        (
            "pdb { mol \"1ABC\" }",
            read_from(">pdb|1ABC| my title"),
            "pdb|1ABC| my title",
        ),
        // Ids that no line gives.
        (
            "swissprot { accession \"P12346\" }",
            title(),
            "sp|P12346| my title",
        ),
        ("pdb { mol \"2ABC\" }", title(), "pdb|2ABC|  my title"),
        ("local str \"a b\"", title(), "lcl|a b my title"),
        ("local str \"a|b\"", title(), "lcl|a|b my title"),
        ("local str \"13\"", title(), "lcl|13 my title"),
        ("local str \"s1:5-20\"", title(), "lcl|s1:5-20 my title"),
        // A line whose title is not the Bioseq's: its first word stays.
        (
            "local str \"z\"",
            format!("{}, title \"my title\"", defline(">z another title")),
            "z my title",
        ),
    ];
    let bioseqs: Vec<(&str, String)> = seqs
        .iter()
        .map(|(ids, descr, _)| (*ids, descr.clone()))
        .collect();
    with_subjects(&bioseqs, |bioseqs| {
        for parse_deflines in [false, true] {
            let (text, ids) =
                rendered_subjects(bioseqs, false, parse_deflines).expect("the subjects");
            let lines: Vec<String> = seqs
                .iter()
                .map(|(_, _, line)| format!(">{line}\nACGT\n"))
                .collect();
            assert_eq!(String::from_utf8_lossy(&text), lines.concat());
            let records = read_subjects(&text, ids, false).expect("the records");
            assert_eq!(records.len(), seqs.len());
            for ((record, bioseq), (_, _, line)) in records.iter().zip(bioseqs).zip(&seqs) {
                let believed = record.believed().expect("the ids are read");
                let own: Vec<ParsedSeqId> = Bioseq::of(*bioseq).ids().cloned().collect();
                assert_eq!(believed.ids, own, "{line}");
                assert_eq!(believed.titled, !parse_deflines, "{line}");
                let title: &[u8] = if *line == "lcl|y" { b"" } else { b"my title" };
                assert_eq!(record.title, title, "{line}");
            }
        }
    });
}

/// Each subject has the ids of its own place, and the records between them that have only the
/// reader's `Subject_N` (NCBI's export of a first word with a range), or no letters, move none.
#[test]
fn a_strategys_subjects_keep_the_ids_of_their_places() {
    let seqs = [
        ("local str \"Subject_1\"", "title \"one\"".to_string()),
        ("local str \"x\"", "title \"two\"".to_string()),
        ("local str \"Subject_3\"", "EMPTY".to_string()),
        ("local str \"e\"", "title \"four\"EMPTY".to_string()),
        ("local str \"Subject_5\"", "title \"five\"".to_string()),
        ("local str \"y\"", String::new()),
        ("local str \"Subject_7\"", "title \"seven\"".to_string()),
    ];
    let shown = [
        "Subject_1",
        "x",
        "Subject_3",
        "e",
        "Subject_5",
        "y",
        "Subject_7",
    ];
    let titles = ["one", "two", "", "four", "five", "", "seven"];
    with_subjects(&seqs, |bioseqs| {
        for parse_deflines in [false, true] {
            let (text, ids) =
                rendered_subjects(bioseqs, false, parse_deflines).expect("the subjects");
            let records = read_subjects(&text, ids, false).expect("the records");
            let read: Vec<&str> = records.iter().map(|record| &record.local_id[..]).collect();
            assert_eq!(read, shown);
            for (at, record) in records.iter().enumerate() {
                assert_eq!(record.title, titles[at].as_bytes(), "{at}");
                assert_eq!(record.sequence.is_empty(), at == 2 || at == 3, "{at}");
                // A generated id is shown as that of any record read without the option.
                assert_eq!(
                    record.believed().is_some(),
                    parse_deflines || !shown[at].starts_with("Subject_"),
                    "{at}"
                );
            }
        }
    });
}

/// Two subjects of one id are refused, as in a run with `-subject` and `-parse_deflines`, also one
/// whose id is the `Subject_N` of another's place; the words name the option only where the import
/// has it.
#[test]
fn two_subjects_of_a_strategy_with_one_id_are_refused() {
    let refused = |ids: [&str; 2], parse_deflines: bool| {
        let seqs = ids.map(|id| (id, String::new()));
        with_subjects(&seqs, |bioseqs| {
            let (text, ids) =
                rendered_subjects(bioseqs, false, parse_deflines).expect("the subjects");
            read_subjects(&text, ids, false).map(|records| records.len())
        })
    };
    for (ids, id) in [
        (["local str \"a\"", "local str \"a\""], "lcl|a"),
        (
            ["local str \"Subject_2\"", "local str \"Subject_2\""],
            "lcl|Subject_2",
        ),
    ] {
        for (parse_deflines, origin) in [(false, ""), (true, " under -parse_deflines")] {
            let error = refused(ids, parse_deflines).expect_err("two records of one id");
            let start = format!("two subject records have the Seq-id {id}{origin} (");
            assert!(error.starts_with(&start), "{error}");
        }
    }
    assert_eq!(
        refused(["local str \"a\"", "local str \"b\""], false),
        Ok(2)
    );
}

/// A subject Bioseq without a Seq-id (a file edited by hand) is refused, where NCBI BLAST+ 2.17.0
/// stops with its null pointer exception.
#[test]
fn a_strategys_subject_without_an_id_is_refused() {
    let seqs = [("local str \"a\"", String::new()), ("", String::new())];
    with_subjects(&seqs, |bioseqs| {
        for parse_deflines in [false, true] {
            match rendered_subjects(bioseqs, false, parse_deflines) {
                Err(RenderError::Unsupported(part)) => {
                    assert_eq!(part, "a subject Bioseq without a Seq-id")
                }
                other => panic!("{other:?}"),
            }
        }
    });
}

/// A subject Bioseq with one id twice (a file edited by hand) ends the run with the exception that
/// NCBI BLAST+ 2.17.0 throws as it adds the Bioseq to its scope (probe of 2027-01-02, five
/// programs), not with that of a Bioseq written as FASTA.
#[test]
fn a_strategys_subject_with_one_id_twice_ends_in_ncbis_exception() {
    let seqs = [("local str \"s3\", local str \"s3\"", String::new())];
    with_subjects(&seqs, |bioseqs| {
        for parse_deflines in [false, true] {
            match rendered_subjects(bioseqs, false, parse_deflines) {
                Err(RenderError::Exception(thrown)) => {
                    let text =
                        String::from_utf8_lossy(&thrown.what_in(PROBE_BUILD_ROOT)).into_owned();
                    let end = "x_SetBioseqIds() - duplicate Bioseq id lcl|s3 present in\n  \
                               seq1: lcl|s3 | lcl|s3\n  seq2: lcl|s3 | lcl|s3";
                    assert!(
                        text.contains("src/objmgr/tse_info.cpp\", line 901"),
                        "{text}"
                    );
                    assert!(text.contains(end), "{text}");
                }
                other => panic!("{other:?}"),
            }
        }
    });
}

/// A Seq-id with a line end (a file edited by hand: a PDB chain 10 or 13) is refused where the
/// subject's definition line is made from it: the rest of the line would be read as letters (review
/// 2 S1 of PR #2767). Any other chain is taken.
#[test]
fn a_strategys_subject_whose_id_holds_a_line_end_is_refused() {
    for (chain, refused) in [(10, true), (13, true), (9, false), (65, false)] {
        let id = format!("pdb {{ mol \"1ABC\", chain {chain} }}");
        let seqs = [(&id[..], "title \"t\"".to_string())];
        with_subjects(&seqs, |bioseqs| {
            for parse_deflines in [false, true] {
                match rendered_subjects(bioseqs, false, parse_deflines) {
                    Err(RenderError::Unsupported(part)) if refused => assert_eq!(
                        part,
                        "a subject Bioseq whose Seq-id holds a line end or NUL"
                    ),
                    Ok((text, ids)) if !refused => {
                        let records = read_subjects(&text, ids, false).expect("the records");
                        assert_eq!(records[0].title, b"t");
                        assert_eq!(records[0].sequence, b"ACGT");
                    }
                    other => panic!("{chain}: {other:?}"),
                }
            }
        });
    }
}

/// A subject whose title ends in letters of a sequence gives no warning of NCBI's FASTA reader,
/// which reads no Bioseq of a strategy's subjects (`read_subjects` takes none), with an id of its own
/// and with `Subject_N` (review 2 S2 of PR #2767).
#[test]
fn a_strategys_subject_gets_no_warning_of_its_title() {
    let title = || format!("title \"t {}\"", "ACGT".repeat(5));
    let seqs = [
        ("local str \"Subject_1\"", title()),
        ("local str \"a\"", title()),
    ];
    with_subjects(&seqs, |bioseqs| {
        for parse_deflines in [false, true] {
            let (text, ids) =
                rendered_subjects(bioseqs, false, parse_deflines).expect("the subjects");
            let records = read_subjects(&text, ids, false).expect("the records");
            assert!(records.iter().all(|record| record.warnings.is_empty()));
        }
    });
}

/// A title with a byte outside ASCII, which NCBI's ASN.1 reader makes `#` while the `DefLine` holds
/// its escape: the title is the Bioseq's with its `>` (review 1 S1 of PR #2767: `CFastaOstream`'s
/// `_` stood there), after the line's first word, so that the text given back as `-subject` with
/// `-parse_deflines` has the same ids (review 2 S3: `lcl|a|c` stood there, which no reader takes).
/// The spaces before that word stay: `>?` starts a gap line (review 3 R1).
#[test]
fn a_strategys_title_that_its_line_does_not_give_keeps_its_angle_bracket() {
    let descr = |line: &str, title: &str| format!("{}, title \"{title}\"", defline(line));
    let seqs = [
        (
            "local str \"Subject_1\"",
            descr(r">sn1 Prot\351ine A->B x", "sn1 Prot#ine A->B x"),
        ),
        (
            "local str \"own\"",
            descr(r">own Prot\351ine A->B x", "Prot#ine A->B x"),
        ),
        (
            "local str \"a|c\"",
            descr(r">a|c Prot\351ine t", "Prot#ine t"),
        ),
        (
            "local str \"?x\"",
            descr(r"> ?x Prot\351ine t", "Prot#ine t"),
        ),
    ];
    with_subjects(&seqs, |bioseqs| {
        for (parse_deflines, lines) in [
            (
                false,
                ">sn1 Prot#ine A->B x\nACGT\n>own Prot#ine A->B x\nACGT\n>a|c Prot#ine t\nACGT\n> ?x Prot#ine t\nACGT\n",
            ),
            (
                true,
                ">lcl|Subject_1 sn1 Prot#ine A->B x\nACGT\n>own Prot#ine A->B x\nACGT\n>a|c Prot#ine t\nACGT\n> ?x Prot#ine t\nACGT\n",
            ),
        ] {
            let (text, ids) =
                rendered_subjects(bioseqs, false, parse_deflines).expect("the subjects");
            assert_eq!(String::from_utf8_lossy(&text), lines);
            let records = read_subjects(&text, ids, false).expect("the records");
            assert_eq!(records[0].title, b"sn1 Prot#ine A->B x");
            assert_eq!(records[1].title, b"Prot#ine A->B x");
            assert_eq!(records[2].title, b"Prot#ine t");
            assert_eq!(records.len(), 4);
            assert_eq!(records[3].title, b"Prot#ine t");
            if parse_deflines {
                let config = ReaderConfig::subject("BLASTN", false, false)
                    .with_parse_deflines(true)
                    .with_defline(true);
                let mut source = FastaInputSource::from_bytes(&text, config);
                let back = read_all(&mut source, &mut |_| Ok(())).expect("the text given back");
                for (record, own) in back.iter().zip(&records) {
                    assert_eq!(record.local_id, own.local_id);
                    assert_eq!(record.title, own.title);
                }
            }
        }
    });
}

/// Every first word that a run with `-subject` and `-parse_deflines` reads comes back: the Bioseq
/// that the run exports gives the import the same ids and title (review 1 B2 of PR #2767: of 2,384
/// such words 227 were refused). The text alone, which LOSAT Web gives back as `-subject`, gives
/// them too with `-parse_deflines` (docs/web/abi_v2.md).
#[test]
fn every_first_word_that_the_reader_takes_comes_back_from_a_strategy() {
    use crate::report::archive::requests::RequestRecord;
    let tags = [
        "lcl", "gb", "emb", "dbj", "ref", "sp", "tr", "pdb", "gnl", "gi", "pir", "prf", "pat",
        "pgp", "tpg", "tpe", "tpd", "gpp", "nat", "bbs", "bbm", "GB", "Sp", "foo",
    ];
    let parts = [
        "AB000001.1",
        "AB000001",
        "NP_000001.1",
        "P12345",
        "P12345.2",
        "1ABC",
        "1ABC_A",
        "1abc_a",
        "1ABC_AB",
        "A",
        "a",
        "AA",
        "",
        "x",
        "12",
        "0012",
        "0",
        "-3",
        "US",
        "RE33188",
        "A0A024R161",
        "AAAA01000001.1",
        "sample-1",
        "TRINITY_DN1_c0_g1_i1",
        "a,b",
        "a;b",
        "a:b",
        "a=b",
        "ENSP00000269305.4",
        "AT1G01010.1",
        "contig(1)",
        "x'",
        "1e5",
        "9999999999999",
        "1QLP:A",
        "CAA12345.1",
        "Hsap",
        "TP53",
        "s1:5-20",
        "s1:c20-5",
    ];
    let mut words: Vec<String> = parts.map(str::to_string).to_vec();
    for first in tags.iter().chain(&parts) {
        for second in parts {
            words.push(format!("{first}|{second}"));
            words.push(format!("{first}|{second}|"));
            for third in ["A", "x", "12", "P12345", "NAME_X", "1ABC", ""] {
                words.push(format!("{first}|{second}|{third}"));
            }
        }
    }
    words.extend(
        [
            "gi|12|gb|AB000001.1|",
            "gi|12|sp|P12345|N",
            "sp|P12345|N|x",
            "a|b|c|d|e",
        ]
        .map(str::to_string),
    );
    for (protein, program, letters) in [(false, "BLASTN", "ACGT"), (true, "BLASTP", "MKLV")] {
        let direct = |text: &[u8]| {
            let config = ReaderConfig::subject(program, protein, false)
                .with_parse_deflines(true)
                .with_defline(true);
            read_all(&mut FastaInputSource::from_bytes(text, config), &mut |_| {
                Ok(())
            })
        };
        let mut taken = 0;
        for word in words.iter().filter(|word| !word.is_empty()) {
            let fasta = format!(">{word} my title\n{letters}\n");
            let Ok(records) = direct(fasta.as_bytes()) else {
                continue;
            };
            taken += 1;
            let record = &records[0];
            let read = |record: &FastaRecord| {
                let ids = record.believed().expect("the ids are read").ids.clone();
                (ids, record.title.clone())
            };
            let mut text = b"Bioseq ::= ".to_vec();
            let mut enc = crate::report::serial::asn_text::AsnTextEncoder::new(&mut text);
            crate::report::archive::bioseq::write_bioseq(
                &mut enc,
                &record.bioseq(protein),
                &mut |_| {},
            );
            assert_eq!(enc.error(), None);
            let (value, _) = read_document(&text, named::BIOSEQ, Names::STRATEGY);
            let value = value.unwrap_or_else(|error| panic!("{word}: {error:?}"));
            let bioseqs = [V::new(named::BIOSEQ, &value)];
            for parse_deflines in [false, true] {
                let (text, ids) = rendered_subjects(&bioseqs, protein, parse_deflines)
                    .unwrap_or_else(|error| panic!("{word}: {error:?}"));
                let generated = ids.is_none();
                let imported = read_subjects(&text, ids, protein)
                    .unwrap_or_else(|error| panic!("{word}: {error}"));
                if generated {
                    // A word with a range: the id is `Subject_1`, and the reader gives it.
                    assert_eq!(imported[0].local_id, record.local_id, "{word}");
                    assert_eq!(imported[0].title, record.title, "{word}");
                    continue;
                }
                assert_eq!(read(&imported[0]), read(record), "{word}");
                let again = direct(&text).unwrap_or_else(|error| panic!("{word}: {error}"));
                assert_eq!(read(&again[0]), read(record), "{word}");
            }
        }
        assert!(taken > 4000, "{program}: {taken} of {} words", words.len());
    }
}

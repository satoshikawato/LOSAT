//! The Blast4-archive reader on NCBI rpsblast 2.17.0 archives (the fixtures of
//! `LOSAT/tests/fixtures/rpsbproc/arch/`) and on the edited archives that NCBI's rpsbproc read
//! as the end of its input (PS16a probe 3: `arch/bad/`).

use super::*;
use crate::report::serial::asn_types::read::Post;

const ONE: &[u8] = include_bytes!("../../tests/fixtures/rpsbproc/arch/one.asn");

type Objects = Vec<std::result::Result<Archive, AsnTextError>>;

/// The objects of `text`, read as rpsbproc reads them: the outcome of each `next_archive`
/// until the end (`Ok(None)`) or a refusal.
fn read_all(text: &[u8]) -> Objects {
    read_with_posts(text).0
}

/// `read_all` with the lines that NCBI's reader posts while it reads the objects (`Post::line`,
/// each given to the stream's posts when it is posted), in order.
fn read_with_posts(text: &[u8]) -> (Objects, Vec<String>) {
    let start = text
        .iter()
        .position(|&b| (b as i8) > b' ' as i8)
        .expect("a byte that is not white space");
    let stream = ArchiveStream::new(&text[start + 1..], &text[start..=start], Vec::new());
    drain(stream)
}

/// The objects and posts of `stream` (`read_with_posts`).
fn drain<R: std::io::Read>(mut stream: ArchiveStream<R, Vec<Post>>) -> (Objects, Vec<String>) {
    let mut out = Vec::new();
    let lines = |stream: &mut ArchiveStream<R, Vec<Post>>| {
        let posts = std::mem::take(stream.posts());
        posts
            .iter()
            .map(|post| String::from_utf8_lossy(&post.line(None)).into_owned())
            .collect()
    };
    loop {
        match stream.next_archive() {
            Ok(Some(archive)) => out.push(Ok(archive)),
            Ok(None) => return (out, lines(&mut stream)),
            Err(error) => {
                out.push(Err(error));
                let posts = lines(&mut stream);
                assert!(matches!(stream.next_archive(), Ok(None)) && stream.posts().is_empty());
                return (out, posts);
            }
        }
    }
}

/// NCBI's post of the byte `byte` of a VisibleString at `line`, in the piece `piece`
/// (`ReplaceVisibleChar`), on the string at `trace`.
fn bad_char(trace: &str, byte: u8, line: usize, piece: &str) -> String {
    format!("Error: (803.7) {trace}\nBad char [0x{byte:X}] in string at line {line}\n{piece}\n")
}

/// The line of the first `needle` in `text` (from 1).
fn line_of(text: &str, needle: &str) -> usize {
    let at = text.find(needle).unwrap_or_else(|| panic!("{needle}"));
    text[..at].matches('\n').count() + 1
}

/// The trace of a query's descriptor (`Seqdesc`) of a `bioseq-set` query.
const DESCR: &str =
    "Blast4-archive.request.body.queue-search.queries.bioseq-set.seq-set.E.seq.descr.E";

#[test]
fn ncbi_archive_is_read() {
    let archives = read_all(ONE);
    assert_eq!(archives.len(), 1);
    let archive = archives[0].as_ref().unwrap();
    assert_eq!(archive.ident.as_deref(), Some(&b"2.17.0+"[..]));
    let RequestBody::QueueSearch(search) = &archive.body else {
        panic!("queue-search");
    };
    assert_eq!(search.program, b"blastp");
    assert!(matches!(&search.subject, Subject::Database(db) if db == b"Cdd"));
    assert!(search.has_algorithm_options);
    assert!(matches!(&search.matrix_name, Some(ParamValue::String(name)) if name == b"BLOSUM62"));
    assert!(matches!(
        search.evalue_threshold,
        Some(ParamValue::Cutoff(Cutoff::EValue(value))) if value == 0.01
    ));
    let Queries::BioseqSet(entries) = &search.queries else {
        panic!("bioseq-set");
    };
    assert_eq!(entries.len(), 1);
    let SeqEntry::Seq(query) = &entries[0] else {
        panic!("seq");
    };
    assert_eq!(
        query.ids,
        vec![ParsedSeqId::Local(ObjectId::Str(b"Query_1".to_vec()))]
    );
    assert_eq!(query.mol, 3);
    assert_eq!(query.length, Some(79));
    assert!(query
        .title
        .as_ref()
        .unwrap()
        .starts_with(b"NP_414783.1 protein YkfF"));
    assert!(query.defline_error.is_none());
    let aligns = archive.results.alignments.as_ref().unwrap();
    assert_eq!(aligns.len(), 1);
    let Segs::Denseg(seg) = &aligns[0].segs else {
        panic!("denseg");
    };
    assert_eq!(seg.starts, vec![4, 0]);
    assert_eq!(seg.lens, vec![70]);
    assert!(matches!(&seg.ids[1], ParsedSeqId::General(tag) if tag.db == b"CDD"));
    assert_eq!(aligns[0].score, Some(337));
    assert_eq!(aligns[0].num_ident, Some(60));
    assert_eq!(aligns[0].e_value, Some(504742318164089.0 * 1e-57));
    assert!(aligns[0].score_problem.is_none());
    assert!(archive.results.masks.as_ref().unwrap().is_empty());
}

// PS16a probe 3: NCBI's rpsbproc reads two objects without a line between them, and stops
// without an error at an object that its typed reader refuses.
#[test]
fn objects_follow_each_other_and_a_bad_object_ends_the_input() {
    let twice = include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/twice_nonl.asn");
    assert_eq!(read_all(twice).len(), 2);
    for bad in [
        &include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/dupmember.asn")[..],
        include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/unkmember.asn"),
        include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/trailcomma.asn"),
        include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/trunc.asn"),
        include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/noresults.asn"),
    ] {
        assert!(read_all(bad).is_empty());
    }
    let second_bad = include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/second_bad.asn");
    assert_eq!(read_all(second_bad).len(), 1);
    let trail = include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/trailgarb.asn");
    assert_eq!(read_all(trail).len(), 1);
    // Comments and CRLF line ends are white space.
    for good in [
        &include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/comment.asn")[..],
        include_bytes!("../../tests/fixtures/rpsbproc/arch/bad/crlf.asn"),
    ] {
        assert_eq!(read_all(good).len(), 1);
    }
}

// A byte outside 0x20..0x7E in a VisibleString is read as `#` with NCBI's post of it, its stack
// trace, line and piece (`ReplaceVisibleChar`: one post per byte, each with the piece as read, up
// to the end of the line); the posts of an object come also when NCBI's reader then fails in the
// object, which ends the input (item 9(a) of line RG-KB; probe agent1/p2 `cm_bad`).
#[test]
fn invisible_bytes_read_as_hash_with_posts() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let invisible = text.replacen(
        "title \"NP_414783.1 protein YkfF",
        "title \"NP_414783.1 protein Yk\u{e9}F",
        1,
    );
    assert_ne!(invisible, text);
    let (read, posts) = read_with_posts(invisible.as_bytes());
    assert_eq!(read.len(), 1);
    let archive = read[0].as_ref().unwrap();
    let RequestBody::QueueSearch(search) = &archive.body else {
        panic!("queue-search");
    };
    let Queries::BioseqSet(entries) = &search.queries else {
        panic!("bioseq-set");
    };
    let SeqEntry::Seq(query) = &entries[0] else {
        panic!("seq");
    };
    assert!(query
        .title
        .as_ref()
        .unwrap()
        .starts_with(b"NP_414783.1 protein Yk##F [Escherichia coli str. K-12 substr. MG1655]"));
    let line = line_of(&invisible, "title \"NP_414783.1");
    let piece = "NP_414783.1 protein Yk\u{e9}F [Escherichia coli str. K-12";
    let piece = String::from_utf8_lossy(piece.as_bytes()).into_owned();
    let trace = format!("{DESCR}.title");
    let expected: Vec<String> = [0xc3, 0xa9]
        .iter()
        .map(|&byte| bad_char(&trace, byte, line, &piece))
        .collect();
    assert_eq!(posts, expected);
    let then_bad = invisible.replace("gapped FALSE", "gapped MAYBE");
    assert_ne!(then_bad, invisible);
    let (read, posts) = read_with_posts(then_bad.as_bytes());
    assert!(read.is_empty());
    assert_eq!(posts, expected);
    // REALs that LOSAT once refused are read (line SW, SW8): a mantissa of more than 18 digits,
    // as NCBI reads it, and an exponent that overflows NCBI's `int` (undefined behaviour), in
    // LOSAT's widened arithmetic (0, which the word form's `fDecimalPosixFinite` makes DBL_MIN;
    // NCBI's wrapped exponent gives DBL_MAX, PD-LOSAT-NCBI-DEFECTS exception 11).
    for real in ["{ 5047423181640891234, 10, -61 }", "1.55e-2147483647"] {
        let read_real = text.replace("{ 504742318164089, 10, -57 }", real);
        assert_ne!(read_real, text);
        let read = read_all(read_real.as_bytes());
        assert_eq!(read.len(), 1);
        let archive = read[0].as_ref().unwrap_or_else(|e| panic!("{real}: {e}"));
        let e_value = archive.results.alignments.as_ref().unwrap()[0].e_value;
        if real == "1.55e-2147483647" {
            assert_eq!(e_value, Some(f64::MIN_POSITIVE));
        }
    }
}

// The `CFastaReader` DefLine is a UTF8String, which NCBI reads with any byte (PS16a review
// S2-4, oracles O3-4 and O3-5): a TAB or UTF-8 there is read, and so are the other values of a
// User-field by their types.
#[test]
fn a_user_field_string_takes_any_byte() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let defline = text.replacen(
        "data str \">NP_414783.1 protein YkfF",
        "data str \">NP_414783.1 protein\t\u{3b1}-YkfF",
        1,
    );
    assert_ne!(defline, text);
    let read = read_all(defline.as_bytes());
    assert_eq!(read.len(), 1);
    assert!(read[0].is_ok());
    let fields = text.replacen(
        "label str \"DefLine\",",
        "label str \"Other\",\n data strs { \"a\tb\", \"\u{e9}\" } },\n {\n label id 5,\n num 2,\n data fields { { label str \"x\", data object { type id 1, data { { label id 2, data reals { { 5, 10, 0 } } } } } } } },\n {\n label str \"DefLine\",",
        1,
    );
    assert_ne!(fields, text);
    let read = read_all(fields.as_bytes());
    assert_eq!(read.len(), 1);
    assert!(read[0].is_ok(), "{:?}", read[0]);
    // A User-field value that does not read as its type is NCBI's error.
    let bad_int = fields.replacen("label id 5,", "label id 5, data int x }, { label id 6,", 1);
    assert!(read_all(bad_int.as_bytes()).is_empty());
}

/// A reader that gives one byte per `read`.
struct OneByte<'a>(&'a [u8]);

impl std::io::Read for OneByte<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let Some((&first, rest)) = self.0.split_first() else {
            return Ok(0);
        };
        buf[0] = first;
        self.0 = rest;
        Ok(1)
    }
}

// The stream source refills at every byte, and a text of many blocks drops the bytes it has read
// (`StreamSource::release_before`); the objects read as from one slice.
#[test]
fn a_stream_refills_and_releases() {
    let three = include_bytes!("../../tests/fixtures/rpsbproc/arch/three.asn");
    let mut text = Vec::new();
    while text.len() <= 8 * 64 * 1024 {
        text.extend_from_slice(three);
    }
    let copies = text.len() / three.len();
    let whole = read_all(&text);
    assert_eq!(whole.len(), copies);
    let mut stream = ArchiveStream::new(OneByte(&text[1..]), &text[..1], Vec::new());
    stream.fill_one_byte_at_a_time();
    let mut largest = 0;
    for expected in &whole {
        let archive = stream.next_archive().unwrap().unwrap();
        assert_eq!(
            format!("{archive:?}"),
            format!("{:?}", expected.as_ref().unwrap())
        );
        largest = largest.max(stream.buffered());
    }
    assert!(matches!(stream.next_archive(), Ok(None)));
    // The bytes kept: at most the four blocks read before a release and what follows them.
    assert!(largest < 5 * 64 * 1024, "{largest} of {}", text.len());
}

// The type name of the root object: another type is NCBI's error, no name is read as the
// archive (`SkipFileHeader`, objistr.cpp:892-898).
#[test]
fn the_root_type_name_is_checked() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let other = text.replacen("Blast4-archive ::=", "Blast4-request ::=", 1);
    assert!(read_all(other.as_bytes()).is_empty());
    let unnamed = text.replacen("Blast4-archive ::=", "::=", 1);
    assert_eq!(read_all(unnamed.as_bytes()).len(), 1);
}

// `Seq-inst.ext`: the literals of a `delta` with their `seq-data` (review oracle R5:
// `mfirst_delta.asn`, two NCBIeaa literals), `gap` data too (the query skips it:
// `a_gap_literal_reaches_the_query`); a `loc` item, a literal without data and the other
// `Seq-ext` variants give none; a literal without its `length` ends the input as NCBI's typed
// reader does.
#[test]
fn delta_literals_are_read() {
    let delta: &[u8] = include_bytes!("../../tests/fixtures/rpsbproc/arch/mfirst_delta.asn");
    let literals = |text: &[u8]| {
        let archives = read_all(text);
        let archive = archives[0].as_ref().unwrap();
        let RequestBody::QueueSearch(search) = &archive.body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(entries) = &search.queries else {
            panic!("bioseq-set");
        };
        let SeqEntry::Seq(query) = &entries[0] else {
            panic!("seq");
        };
        assert!(query.seq_data.is_none());
        query
            .delta_literals
            .iter()
            .map(|(name, data)| (*name, data.len()))
            .collect::<Vec<_>>()
    };
    assert_eq!(literals(delta), [("ncbieaa", 100), ("ncbieaa", 85)]);
    let text = String::from_utf8(delta.to_vec()).unwrap();
    let first = "                literal {\n                  length 100,";
    assert!(text.contains(first));
    let edited = text.replacen(
        first,
        "                loc whole local str \"Query_1\",\n                literal {\n                  length 3\n                },\n                literal {\n                  length 5,\n                  seq-data gap {\n                    type unknown\n                  }\n                },\n                literal {\n                  length 100,\n                  fuzz lim unk,",
        1,
    );
    assert_eq!(
        literals(edited.as_bytes()),
        [("gap", 0), ("ncbieaa", 100), ("ncbieaa", 85)]
    );
    let start = text.find("ext delta {").unwrap();
    let end = text[start..].find("\n              }\n").unwrap() + start;
    let seg = format!(
        "{}ext seg {{\n                whole local str \"Query_1\"\n{}",
        &text[..start],
        &text[end + 1..]
    );
    assert!(literals(seg.as_bytes()).is_empty());
    let no_length = text.replacen("                  length 100,\n", "", 1);
    assert!(read_all(no_length.as_bytes()).is_empty());
}

// A literal of `gap` data reaches the query, which skips it as `Get1LetterSeqData` does
// (biodata_core.cpp:199-253, cited at `query::one_letter_residues`): it gives no letters and
// does not set the kind of the literals whose letters are kept (`litType`), so the first
// literal with letters after it sets the kind: an IUPACna literal there keeps its letters and
// the NCBIeaa literals, of the other kind, add none; with the gap alone before them, the
// NCBIeaa literals keep all their letters.
#[test]
fn a_gap_literal_reaches_the_query() {
    use crate::rpsbproc::data::CddData;
    use crate::rpsbproc::query::process_blast_results;
    let delta: &[u8] = include_bytes!("../../tests/fixtures/rpsbproc/arch/mfirst_delta.asn");
    let text = String::from_utf8(delta.to_vec()).unwrap();
    let first = "                literal {\n                  length 100,";
    assert!(text.contains(first));
    let gap = "                literal {\n                  length 5,\n                  seq-data gap {\n                    type unknown\n                  }\n                },\n";
    let iupacna = "                literal {\n                  length 4,\n                  seq-data iupacna \"ACGT\"\n                },\n";
    // The letters and length of the query with `literals` before its first NCBIeaa literal.
    let query_of = |literals: &str| {
        let edited = text.replacen(first, &format!("{literals}{first}"), 1);
        let mut archives = read_all(edited.as_bytes());
        assert_eq!(archives.len(), 1);
        let RequestBody::QueueSearch(mut search) = archives.remove(0).unwrap().body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(entries) = &mut search.queries else {
            panic!("bioseq-set");
        };
        let SeqEntry::Seq(query) = &entries[0] else {
            panic!("seq");
        };
        assert_eq!(query.delta_literals[0], ("gap", Vec::new()));
        let queries = process_blast_results(entries, &[], &CddData::default()).unwrap();
        assert_eq!(queries.len(), 1);
        (queries[0].residues.clone(), queries[0].length)
    };
    assert_eq!(
        query_of(&format!("{gap}{iupacna}")),
        (b"ACGT".to_vec(), 185)
    );
    let ncbieaa = concat!(
        "MNVIRTEIEDVLILEPRVFGDDRGFFYESFNQSAFEHILGYPVSFVQDNHSRSSKNVLRGLHFQRGEYAQDKLVRCTHGAVFDVAVDIRPNSVSFGKWVG",
        "VLLSADNKQQLWIPKGFAHGFLVLSDIAEFQYKTTNYYHPESDCGICWNDERIAIDWPQTSGLILSPKDERLFTLDELIRLKLIA",
    );
    assert_eq!(query_of(gap), (ncbieaa.as_bytes().to_vec(), 185));
}

// The `Std-seg`s of an rpstblastn archive (seqalign.asn:236-241, seqloc.asn:79-107): ids,
// `int` and `pnt` locations with their strands, `empty`, `null` (`NULL`) and `whole`; a mask
// with its frame; a nucleotide query's `ncbi2na` data.
#[test]
fn std_segs_of_a_translated_search() {
    let text = br#"Blast4-archive ::= {
  request {
    ident "2.17.0+",
    body queue-search {
      program "tblastn",
      service "rpsblast",
      queries bioseq-set {
        seq-set {
          seq {
            id { local str "Query_1" },
            descr { title "q" },
            inst { repr raw, mol na, length 8, seq-data ncbi2na '1BE4'H }
          }
        }
      },
      subject database "Cdd"
    }
  },
  results {
    alignments {
      {
        type partial,
        dim 2,
        score { { id str "e_value", value real { 1, 10, -5 } } },
        segs std {
          {
            dim 2,
            ids { local str "Query_1", general { db "CDD", tag id 5 } },
            loc {
              int { from 3, to 8, strand minus, id local str "Query_1" },
              int { from 0, to 1, strand unknown, id general { db "CDD", tag id 5 } }
            }
          },
          { loc { pnt { point 2, strand plus, id local str "Query_1" }, empty general { db "CDD", tag id 5 } } },
          { loc { null NULL, whole general { db "CDD", tag id 5 } } }
        }
      }
    },
    masks { { locations { packed-int { { from 0, to 2, id local str "Query_1" } } }, frame plus1 } }
  }
}
"#;
    let archives = read_all(text);
    assert_eq!(archives.len(), 1);
    let archive = archives[0].as_ref().unwrap();
    let RequestBody::QueueSearch(search) = &archive.body else {
        panic!("queue-search");
    };
    assert_eq!(search.program, b"tblastn");
    let Queries::BioseqSet(entries) = &search.queries else {
        panic!("bioseq-set");
    };
    let SeqEntry::Seq(query) = &entries[0] else {
        panic!("seq");
    };
    assert_eq!(query.mol, 4);
    assert_eq!(query.seq_data, Some(("ncbi2na", vec![0x1b, 0xe4])));
    let aligns = archive.results.alignments.as_ref().unwrap();
    let Segs::Std(std) = &aligns[0].segs else {
        panic!("std");
    };
    assert!(matches!(
        &std.query_id,
        QueryRowId::Id(ParsedSeqId::Local(ObjectId::Str(name))) if name == b"Query_1"
    ));
    assert!(matches!(&std.hit_id, Some(ParsedSeqId::General(tag)) if tag.db == b"CDD"));
    assert_eq!(
        std.segs,
        vec![
            StdPair {
                query: StdLoc::Int {
                    from: 3,
                    to: 8,
                    strand: Some(2)
                },
                hit: StdLoc::Int {
                    from: 0,
                    to: 1,
                    strand: Some(0)
                },
            },
            StdPair {
                query: StdLoc::Pnt {
                    point: 2,
                    strand: Some(1)
                },
                hit: StdLoc::Empty,
            },
            StdPair {
                query: StdLoc::Null,
                hit: StdLoc::Whole,
            },
        ]
    );
    let masks = archive.results.masks.as_ref().unwrap();
    assert!(matches!(masks[0].first, Some(MaskLocation::PackedInt(_))));
}

// `CSeq_align::GetSeq_id` for index 0 (Seq_align.cpp:339-358, cited at `std_segs`) as read: segments
// without ids give the id of their first location, `null` going on to the next segment; a first
// location of another variant is named; no id at all is `Missing`.
#[test]
fn query_row_id_of_std_segs_without_ids() {
    let archive = |locs: &str| {
        format!(
            r#"Blast4-archive ::= {{
  request {{
    body queue-search {{
      program "tblastn",
      service "rpsblast",
      queries bioseq-set {{ seq-set {{ }} }},
      subject database "Cdd"
    }}
  }},
  results {{
    alignments {{
      {{
        type partial,
        segs std {{
          {locs}
        }}
      }}
    }}
  }}
}}
"#
        )
    };
    let read = |locs: &str| {
        let text = archive(locs);
        let mut archives = read_all(text.as_bytes());
        let archive = archives.remove(0).unwrap();
        let Segs::Std(std) = archive.results.alignments.unwrap().remove(0).segs else {
            panic!("std");
        };
        std
    };
    let std = read(
        r#"{ loc { null NULL, empty local str "x" } },
          { loc { int { from 1, to 3, id local str "Q2" }, empty local str "x" } },
          { ids { local str "Q3", local str "H" }, loc { null NULL, null NULL } }"#,
    );
    assert!(matches!(
        &std.query_id,
        QueryRowId::Id(ParsedSeqId::Local(ObjectId::Str(name))) if name == b"Q2"
    ));
    assert!(std.hit_id.is_none());
    let std = read(
        r#"{ loc { packed-int { { from 1, to 3, id local str "Q" } }, empty local str "x" } }"#,
    );
    assert!(matches!(std.query_id, QueryRowId::Location("packed-int")));
    assert_eq!(std.segs[0].query, StdLoc::Other);
    let std = read(r#"{ loc { null NULL } }"#);
    assert!(matches!(std.query_id, QueryRowId::Missing));
    assert_eq!(std.segs[0].hit, StdLoc::Missing);
}

/// `read_with_posts` of `text` with the input given one byte per read: every value is read
/// after the stream's buffer was filled again.
fn read_all_by_byte(text: &[u8]) -> (Objects, Vec<String>) {
    use crate::report::serial::asn_text_reader::tests::OneByte;
    let start = text
        .iter()
        .position(|&b| (b as i8) > b' ' as i8)
        .expect("a byte that is not white space");
    let mut stream = ArchiveStream::new(
        OneByte(&text[start + 1..]),
        &text[start..=start],
        Vec::new(),
    );
    stream.fill_one_byte_at_a_time();
    drain(stream)
}

/// The archive fixtures read with the input given one byte per read are read as with the input
/// given in blocks: the same objects, errors, refusals and posts, whole and cut at 24 lengths.
#[test]
fn archives_read_one_byte_per_read() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rpsbproc/arch");
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .chain(std::fs::read_dir(dir.join("bad")).unwrap())
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.is_file())
        .collect();
    paths.sort();
    let mut read = 0;
    for path in paths {
        let data = std::fs::read(&path).unwrap();
        let text = if path.extension().is_some_and(|e| e == "gz") {
            let mut out = Vec::new();
            std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&data[..]), &mut out)
                .unwrap();
            out
        } else {
            data
        };
        let Some(start) = text.iter().position(|&b| (b as i8) > b' ' as i8) else {
            continue;
        };
        let mut cuts: Vec<usize> = (1..24).map(|k| text.len() * k / 24).collect();
        cuts.push(text.len());
        for cut in cuts.into_iter().filter(|&cut| cut > start) {
            let blocks = format!("{:?}", read_with_posts(&text[..cut]));
            let bytes = format!("{:?}", read_all_by_byte(&text[..cut]));
            assert_eq!(blocks, bytes, "{} cut {cut}", path.display());
            read += 1;
        }
    }
    assert!(read > 1000, "{read}");
}

// The values that the grammar does not take are read by the typed reader below the grammar's
// trail, as NCBI's reader reads them: their strings post with their traces (NCBI rpsbproc 0.5.1,
// probe agent1/p2 of item 9(a): `cm_e9`, `nm_7f`, `an_e9`, `bv_e9`), and a value that does not
// read as its type ends the input.
#[test]
fn values_the_grammar_does_not_take_post_their_strings() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let title = "              title \"NP_414783.1";
    let comment = text.replacen(
        title,
        &format!("              comment \"c\u{7f}d\",\n              name \"\u{1}\",\n{title}"),
        1,
    );
    let (read, posts) = read_with_posts(comment.as_bytes());
    assert_eq!(read.len(), 1);
    assert!(read[0].is_ok());
    let line = line_of(&comment, "comment \"");
    assert_eq!(
        posts,
        [
            bad_char(&format!("{DESCR}.comment"), 0x7f, line, "c\u{7f}d"),
            bad_char(&format!("{DESCR}.name"), 0x1, line + 1, "\u{1}"),
        ]
    );
    // A Seq-annot of the query, with a descriptor of its own.
    let inst_end = "            }\n          }\n        }\n      },";
    assert_eq!(text.matches(inst_end).count(), 1);
    let annot = text.replacen(
        inst_end,
        "            },\n            annot {\n              {\n                name \"a\u{e9}\",\n                desc {\n                  comment \"\u{1}\"\n                },\n                data locs {\n                }\n              }\n            }\n          }\n        }\n      },",
        1,
    );
    let (read, posts) = read_with_posts(annot.as_bytes());
    assert_eq!(read.len(), 1);
    assert!(read[0].is_ok());
    let line = line_of(&annot, "name \"a");
    let seq = "Blast4-archive.request.body.queue-search.queries.bioseq-set.seq-set.E.seq.annot.E";
    let piece = String::from_utf8_lossy("a\u{e9}".as_bytes()).into_owned();
    assert_eq!(
        posts,
        [
            bad_char(&format!("{seq}.name"), 0xc3, line, &piece),
            bad_char(&format!("{seq}.name"), 0xa9, line, &piece),
            bad_char(&format!("{seq}.desc.E.comment"), 0x1, line + 2, "\u{1}"),
        ]
    );
    // A `Blast4-value` variant that rpsbproc does not read.
    let options = "      algorithm-options {\n";
    assert_eq!(text.matches(options).count(), 1);
    let value = text.replacen(
        options,
        &format!("{options}        {{\n          name \"Extra\",\n          value string-list {{ \"ok\", \"x\u{7f}\" }}\n        }},\n"),
        1,
    );
    let (read, posts) = read_with_posts(value.as_bytes());
    assert_eq!(read.len(), 1);
    assert!(read[0].is_ok());
    assert_eq!(
        posts,
        [bad_char(
            "Blast4-archive.request.body.queue-search.algorithm-options.E.value.string-list.E",
            0x7f,
            line_of(&value, "value string-list"),
            "x\u{7f}"
        )]
    );
    // A Seqdesc variant that does not read as its type: NCBI's reader fails, the input ends.
    let bad = text.replacen(title, &format!("              comment 5,\n{title}"), 1);
    let (read, posts) = read_with_posts(bad.as_bytes());
    assert!(read.is_empty());
    assert!(posts.is_empty());
}

// Each object is read by a new object stream of NCBI's, whose line count starts at 1 at the byte
// after the last one the object before it took (the line end after its `}` is the second
// object's line 1; NCBI rpsbproc 0.5.1, probe agent1/p2 `two_e9`), and its posts come after the
// object before it was read.
#[test]
fn the_lines_of_a_second_object_start_again() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let second = text.replacen(
        "title \"NP_414783.1 protein Yk",
        "title \"NP_414783.1 protein \u{7f}k",
        1,
    );
    assert_ne!(second, text);
    let line = line_of(&second, "\u{7f}k");
    let (read, posts) = read_with_posts(format!("{text}{second}").as_bytes());
    assert_eq!(read.len(), 2);
    assert_eq!(
        posts,
        [bad_char(
            &format!("{DESCR}.title"),
            0x7f,
            line + 1,
            "NP_414783.1 protein \u{7f}kfF [Escherichia coli str. K-12"
        )]
    );
}

// The names that the grammar gives its members, variants and enumerated values (its trail, the
// traces of its posts and the types of the typed reads) are the type table's.
#[test]
fn the_grammar_names_are_the_tables() {
    use crate::report::serial::asn_types::{self, table::named, Kind};
    let names =
        |ty: u16| -> Vec<&str> { asn_types::members(ty).iter().map(|m| m.name()).collect() };
    assert_eq!(names(named::BLAST4_REQUEST_BODY), REQUEST_BODY);
    assert_eq!(names(named::BLAST4_QUERIES), BLAST4_QUERIES);
    assert_eq!(names(named::BLAST4_SUBJECT), BLAST4_SUBJECT);
    assert_eq!(names(named::BLAST4_VALUE), BLAST4_VALUE);
    assert_eq!(
        names(named::BLAST4_GET_SEARCH_RESULTS_REPLY),
        BLAST4_GET_SEARCH_RESULTS_REPLY
    );
    assert_eq!(names(named::SEQ_INTERVAL), SEQ_INTERVAL);
    assert_eq!(names(named::SEQ_POINT), SEQ_POINT);
    assert_eq!(names(named::BIOSEQ_SET), BIOSEQ_SET);
    assert_eq!(names(named::BIOSEQ), BIOSEQ);
    assert_eq!(names(named::SEQDESC), SEQDESC);
    assert_eq!(names(named::SEQ_INST), SEQ_INST);
    assert_eq!(names(named::SEQ_DATA), SEQ_DATA);
    assert_eq!(names(named::SEQ_EXT), SEQ_EXT);
    assert_eq!(names(named::DELTA_SEQ), DELTA_SEQ);
    assert_eq!(names(named::SEQ_LITERAL), SEQ_LITERAL);
    assert_eq!(names(named::SEQ_LOC), SEQ_LOC);
    assert_eq!(names(named::SEQ_ALIGN), SEQ_ALIGN);
    assert_eq!(names(seq_align_segs()), SEQ_ALIGN_SEGS);
    let member = |ty: u16, name: &str| asn_types::members(ty)[asn_types::member_index(ty, name)].ty;
    let values = |ty: u16| -> Vec<(&str, i32)> {
        match asn_types::resolved(ty).kind {
            Kind::Enumerated { values, .. } => values
                .values()
                .iter()
                .map(|v| (v.name(), v.value))
                .collect(),
            _ => panic!("{ty} is not ENUMERATED"),
        }
    };
    assert_eq!(values(named::BLAST4_STRAND_TYPE), BLAST4_STRAND_TYPE);
    assert_eq!(values(named::BLAST4_FRAME_TYPE), BLAST4_FRAME_TYPE);
    assert_eq!(values(named::NA_STRAND), NA_STRAND);
    assert_eq!(values(member(named::BIOSEQ_SET, "class")), BIOSEQ_SET_CLASS);
    assert_eq!(
        values(member(named::SEQ_INST, "topology")),
        SEQ_INST_TOPOLOGY
    );
    assert_eq!(values(member(named::SEQ_INST, "strand")), SEQ_INST_STRAND);
    assert_eq!(values(member(named::SEQ_INST, "repr")), SEQ_INST_REPR);
    assert_eq!(values(member(named::SEQ_INST, "mol")), SEQ_INST_MOL);
    assert_eq!(values(member(named::SEQ_ALIGN, "type")), SEQ_ALIGN_TYPE);
}

// `GetDescrTitleFromBioseq` (biodata_core.cpp:297-366) on title-less annotated queries: protein
// (`aa`, `not-set`, `other`) takes the first `Prot-ref.name` element (skipping non-prot features,
// `Prot-ref` without `name`, and empty `name {}`, stopping at empty `""`); nucleotide (`dna`,
// `rna`, `na`) takes `Gene-ref.desc` (skipping non-gene features and `Gene-ref` without `desc`,
// stopping at empty `""`); bytes outside 0x20..0x7E are replaced with `#` and post 803.7; a
// `NULL` `Seq-annot` or `Seq-feat` reached before a match records `AnnotTitle::NullElement`,
// while one after a match or with a `title` descriptor does not.
#[test]
fn annot_title_extraction_and_posts() {
    let make = |mol: &str, descr: &str, annot: &str| -> Vec<u8> {
        let mut s = String::from(
            "Blast4-archive ::= {\n  request {\n    ident \"2.17.0+\",\n    body queue-search {\n\
             program \"blastp\",\n      service \"rpsblast\",\n      queries bioseq-set {\n\
             seq-set {\n          seq {\n            id { local str \"Query_1\" },\n",
        );
        if !descr.is_empty() {
            s.push_str(&format!("            descr {{ {descr} }},\n"));
        }
        s.push_str(&format!(
            "            inst {{ repr raw, mol {mol}, length 4, seq-data ncbieaa \"MKTW\" }},\n\
             annot {{ {annot} }}\n          }}\n        }}\n      }},\n\
             subject database \"Cdd\"\n    }}\n  }},\n  results {{ alignments {{}} }}\n}}\n"
        ));
        s.into_bytes()
    };
    let read_one = |bytes: &[u8]| -> (Query, Vec<String>) {
        let (mut objs, posts) = read_with_posts(bytes);
        assert_eq!(objs.len(), 1);
        let archive = objs.pop().unwrap().unwrap();
        let RequestBody::QueueSearch(search) = archive.body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(mut entries) = search.queries else {
            panic!("bioseq-set");
        };
        let SeqEntry::Seq(query) = entries.pop().unwrap() else {
            panic!("seq");
        };
        (query, posts)
    };

    // Protein: skips locs, gene, prot without name, prot with empty name {}, takes first name.
    let (q, posts) = read_one(&make(
        "aa",
        "name \"ignored\"",
        "{ data locs {} }, { data ftable { \
         { data gene { desc \"g\" }, location null NULL }, \
         { data prot { desc \"d\" }, location null NULL }, \
         { data prot { name {} }, location null NULL }, \
         { data prot { name { \"alpha\", \"beta\" } }, location null NULL, title \"feat-title\" }, \
         NULL } }, NULL",
    ));
    assert_eq!(q.annot_title, AnnotTitle::Title(b"alpha".to_vec()));
    assert!(posts.is_empty());

    // Protein: empty first name wins and stops before later prot feature.
    let (q, _) = read_one(&make(
        "aa",
        "",
        "{ data ftable { \
         { data prot { name { \"\", \"second\" } }, location null NULL }, \
         { data prot { name { \"later\" } }, location null NULL } } }",
    ));
    assert_eq!(q.annot_title, AnnotTitle::Title(Vec::new()));

    // Protein with non-visible byte in Prot-ref.name: replaced with '#' and 803.7 posted.
    let mut bad_prot = make(
        "aa",
        "",
        "{ data ftable { { data prot { name { \"aXb\" } }, location null NULL } } }",
    );
    let pos = bad_prot.windows(3).position(|w| w == b"aXb").unwrap() + 1;
    bad_prot[pos] = 0xE9;
    let (q, posts) = read_one(&bad_prot);
    assert_eq!(q.annot_title, AnnotTitle::Title(b"a#b".to_vec()));
    assert_eq!(posts.len(), 1);
    assert!(
        posts[0].contains("seq.annot.E.data.ftable.E.data.prot.name.E\nBad char [0xE9]"),
        "{:?}",
        posts
    );

    // DNA/RNA/NA take Gene-ref.desc; not-set and other take Prot-ref.name.
    for mol in ["dna", "rna", "na"] {
        let (q, _) = read_one(&make(
            mol,
            "",
            "{ data ftable { \
             { data prot { name { \"p\" } }, location null NULL }, \
             { data gene { locus \"loc\" }, location null NULL }, \
             { data gene { desc \"gdesc\" }, location null NULL } } }",
        ));
        assert_eq!(q.annot_title, AnnotTitle::Title(b"gdesc".to_vec()), "{mol}");
    }
    for mol in ["not-set", "other"] {
        let (q, _) = read_one(&make(
            mol,
            "",
            "{ data ftable { \
             { data gene { desc \"gdesc\" }, location null NULL }, \
             { data prot { name { \"pname\" } }, location null NULL } } }",
        ));
        assert_eq!(q.annot_title, AnnotTitle::Title(b"pname".to_vec()), "{mol}");
    }

    // Empty title descriptor wins even when annot has NULL.
    let (q, _) = read_one(&make("aa", "title \"\"", "NULL"));
    assert_eq!(q.title, Some(Vec::new()));
    assert_eq!(q.annot_title, AnnotTitle::None);

    // NULL Seq-annot or Seq-feat before a match records NullElement.
    let (q, _) = read_one(&make("aa", "", "NULL"));
    assert!(matches!(q.annot_title, AnnotTitle::NullElement(_)));
    let (q, _) = read_one(&make("aa", "", "{ data ftable { NULL } }"));
    assert!(matches!(q.annot_title, AnnotTitle::NullElement(_)));
}

/// The depth of the deep nests: far past any stack, for a reader that recursed once a level (NCBI
/// rpsbproc 0.5.1 crashes at some thousands with its default stack of 8 MiB).
const NEST: usize = 100_000;

/// `read_with_posts` on a thread with a stack of 2 MiB.
fn read_on_small_stack(text: String) -> (Objects, Vec<String>) {
    std::thread::Builder::new()
        .stack_size(2 << 20)
        .spawn(move || read_with_posts(text.as_bytes()))
        .unwrap()
        .join()
        .expect("the reader does not overflow its stack")
}

/// The fixture with a User-field before the descriptor's DefLine field whose value nests the
/// User-field `data` variants of `kinds` (one per level, in turn, `depth` levels) around `inner`.
fn user_nest(kinds: &[&str], depth: usize, inner: &str) -> String {
    let level = |at: usize| match kinds[at % kinds.len()] {
        "object" => (
            "object { type str \"x\", data { { label str \"x\", data ",
            " } } }",
        ),
        "objects" => (
            "objects { { type str \"x\", data { { label str \"x\", data ",
            " } } } }",
        ),
        _ => ("fields { { label str \"x\", data ", " } }"),
    };
    let mut value = String::new();
    (0..depth).for_each(|at| value.push_str(level(at).0));
    value.push_str(inner);
    (0..depth).rev().for_each(|at| value.push_str(level(at).1));
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let defline = "                  {\n                    label str \"DefLine\",";
    assert_eq!(text.matches(defline).count(), 1);
    text.replacen(
        defline,
        &format!("{{ label str \"x\", data {value} }},\n{defline}"),
        1,
    )
}

/// The fixture with its query Bioseq in `depth` Bioseq-sets nested through `set` and `seq-set`
/// (`inner` before it, in the innermost `seq-set`).
fn set_nest(depth: usize, inner: &str) -> String {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let (open, close) = (
        "        seq-set {\n          seq {",
        "          }\n        }\n      },\n      subject",
    );
    assert_eq!(text.matches(open).count(), 1);
    assert_eq!(text.matches(close).count(), 1);
    let nested = text.replacen(
        open,
        &format!(
            "        seq-set {{\n{}{inner}          seq {{",
            "set { seq-set { ".repeat(depth)
        ),
        1,
    );
    nested.replacen(
        close,
        &format!(
            "          }}{}\n        }}\n      }},\n      subject",
            " } }".repeat(depth)
        ),
        1,
    )
}

// A User-object or User-field holds values of its own type (`object`, `objects` and `fields` of a
// User-field), which rpsbproc does not read: NCBI's reader reads them to any depth with a stack
// large enough (NCBI rpsbproc 0.5.1 with no stack limit read 20,000 and 100,000 levels as the
// archive without them), and LOSAT's typed reader keeps the values
// it has open on the heap (PD-LOSAT-NCBI-DEFECTS exception 15). A value below them that does not
// read as its type is NCBI's error, which ends the input.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn user_values_nest_to_any_depth() {
    let plain = format!("{:?}", read_all(ONE));
    let kinds: [&[&str]; 4] = [
        &["object"],
        &["objects"],
        &["fields"],
        &["object", "fields", "objects"],
    ];
    for kinds in kinds {
        for depth in [1, NEST] {
            let (read, posts) = read_on_small_stack(user_nest(kinds, depth, "int 1"));
            assert_eq!(format!("{read:?}"), plain, "{kinds:?} {depth}");
            assert!(posts.is_empty(), "{kinds:?} {depth}");
            let (read, posts) = read_on_small_stack(user_nest(kinds, depth, "int x"));
            assert!(read.is_empty() && posts.is_empty(), "{kinds:?} {depth}");
        }
    }
}

// A query Bioseq-set that holds Bioseq-sets (`set` entries): NCBI's reader reads them to any
// depth with a stack large enough, and rpsbproc fails at the first `set` entry of the queries
// (`CSeq_entry::GetSeq`; NCBI rpsbproc 0.5.1 with no stack limit, 20,000 levels: exit 3 with
// this message), as at one level. An entry below them that does
// not read as its type is NCBI's error, which ends the input.
#[test]
#[cfg_attr(
    all(target_os = "wasi", not(target_feature = "atomics")),
    ignore = "needs threads: wasm32-wasip1 has none"
)]
fn query_sets_nest_to_any_depth() {
    use crate::rpsbproc::data::CddData;
    use crate::rpsbproc::query::{process_blast_results, ProcessError};
    for depth in [1, NEST] {
        let (mut read, posts) = read_on_small_stack(set_nest(depth, ""));
        assert!(posts.is_empty(), "{depth}");
        assert_eq!(read.len(), 1, "{depth}");
        let archive = read.remove(0).unwrap();
        let RequestBody::QueueSearch(mut search) = archive.body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(entries) = &mut search.queries else {
            panic!("bioseq-set");
        };
        assert!(matches!(entries[..], [SeqEntry::Set]), "{depth}");
        let Err(ProcessError::Exception(exception)) =
            process_blast_results(entries, &[], &CddData::default())
        else {
            panic!("an exception");
        };
        assert_eq!(
            exception.get_msg(),
            b"CSeq_entry::GetSeq(): Invalid choice selection: NCBI-Seqset::Seq-entry.set"
        );
        let (read, posts) = read_on_small_stack(set_nest(depth, "x { },\n"));
        assert!(read.is_empty() && posts.is_empty(), "{depth}");
    }
}

// A string below the grammar's first level (here, the `class` of a User-object two `object`
// levels down in a descriptor's User-field, and the `release` of a query Bioseq-set) is read by
// the typed reader, whose post names the frames above it as NCBI's reader does: the trace, line
// and piece of NCBI rpsbproc 0.5.1 on these two archives (with 8 MiB and with no stack limit
// alike). The second one then ends as at any `set` entry (`query_sets_nest_to_any_depth`).
#[test]
fn a_bad_char_below_the_first_level_posts_ncbi_s_trace() {
    let user = user_nest(
        &["object"],
        0,
        "object { type str \"y\", data { { label str \"z\", data object { class \"a\u{1}b\", \
         type str \"w\", data { { label str \"q\", data int 1 } } } } } }",
    );
    let (read, posts) = read_with_posts(user.as_bytes());
    assert_eq!(format!("{read:?}"), format!("{:?}", read_all(ONE)));
    let trace = format!("{DESCR}.user.data.E.data.object.data.E.data.object.class");
    assert_eq!(posts, [bad_char(&trace, 0x1, 17, "a\u{1}b")]);

    let set = set_nest(1, "");
    assert_eq!(set.matches("set { seq-set { ").count(), 1);
    let set = set.replacen(
        "set { seq-set { ",
        "set { release \"a\u{1}b\", seq-set { ",
        1,
    );
    let (read, posts) = read_with_posts(set.as_bytes());
    assert_eq!(read.len(), 1);
    let RequestBody::QueueSearch(search) = &read[0].as_ref().unwrap().body else {
        panic!("queue-search");
    };
    assert!(
        matches!(&search.queries, Queries::BioseqSet(entries) if matches!(entries[..], [SeqEntry::Set]))
    );
    let trace = "Blast4-archive.request.body.queue-search.queries.bioseq-set.seq-set.E.set.release";
    assert_eq!(posts, [bad_char(trace, 0x1, 9, "a\u{1}b")]);
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1133-1221
// NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:1606-1646
// First-level archive OPTIONAL|REF members and refs:true lists accept `:Type` prefixes (matching
// the expected ASN.1 type, without adding an extra frame to Bad-char traces) and `NULL`, while
// rejecting wrong `:Type` names, `@N` object references, and `NULL` on mandatory REF members.
#[test]
fn first_level_pointers_type_prefixes_and_nulls() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();

    // `:Type` prefixes across optional/ref members and list elements read identically to plain ONE.
    let typed = text
        .replacen(
            "algorithm-options {\n        {",
            "algorithm-options {\n        :Blast4-parameter {",
            1,
        )
        .replacen(
            "seq-set {\n          seq {",
            "seq-set {\n          :Seq-entry seq {",
            1,
        )
        .replacen(
            "id {\n              local str \"Query_1\"",
            "id {\n              :Seq-id local str \"Query_1\"",
            1,
        )
        .replacen(
            "descr {\n              user {",
            "descr {\n              :Seqdesc user {",
            1,
        )
        .replacen("seq-data ncbieaa \"", "seq-data :Seq-data ncbieaa \"", 1)
        .replacen(
            "alignments {\n      {",
            "alignments {\n      :Seq-align {",
            1,
        )
        .replacen("score {\n          {", "score {\n          :Score {", 1)
        .replacen("id str \"score\",", "id :Object-id str \"score\",", 1);
    assert_eq!(read_all(typed.as_bytes()).len(), 1);

    // Wrong known `:Type` on a `Seq-entry` list element and `@1` reference fail reading.
    let wrong_type = text.replacen(
        "seq-set {\n          seq {",
        "seq-set {\n          :Bioseq seq {",
        1,
    );
    assert!(read_all(wrong_type.as_bytes()).is_empty());
    let at_ref = text.replacen("seq-set {\n          seq {", "seq-set {\n          @1,", 1);
    assert!(read_all(at_ref.as_bytes()).is_empty());

    // Mandatory REF member (`Bioseq.inst`) does not accept `:Seq-inst` or `NULL`.
    let mandatory_typed = text.replacen("inst {\n", "inst :Seq-inst {\n", 1);
    assert!(read_all(mandatory_typed.as_bytes()).is_empty());

    // `NULL` on optional REF members (`Bioseq-set.descr`, `format-options`, `Score.id`,
    // `Bioseq.descr`, `Seq-inst.seq-data`, `algorithm-options`, `results.alignments`) is accepted.
    let opt_null = br#"Blast4-archive ::= {
  request {
    body queue-search {
      program "blastp",
      service "rpsblast",
      queries bioseq-set {
        descr NULL,
        seq-set {
          seq {
            id { pdb { mol "1ABC", rel NULL } },
            descr NULL,
            inst { repr raw, mol aa, length 10, seq-data NULL }
          }
        }
      },
      subject database "Cdd",
      algorithm-options NULL,
      format-options NULL
    }
  },
  results {
    alignments NULL
  }
}
"#;
    let archives = read_all(opt_null);
    assert_eq!(archives.len(), 1);
    let archive = archives[0].as_ref().unwrap();
    let RequestBody::QueueSearch(search) = &archive.body else {
        panic!("queue-search");
    };
    assert!(!search.has_algorithm_options);
    assert!(archive.results.alignments.is_none());
    assert!(archive.results.masks.is_none());

    // `results.masks` is a plain `SEQUENCE OF` (`OPTIONAL`, not `REF`), so `masks NULL` fails.
    let masks_null = String::from_utf8(opt_null.to_vec()).unwrap().replacen(
        "alignments NULL",
        "alignments NULL,\n    masks NULL",
        1,
    );
    assert!(read_all(masks_null.as_bytes()).is_empty());

    // `PDB-seq-id.rel :Date` also reads cleanly.
    let pdb_typed = String::from_utf8(opt_null.to_vec()).unwrap().replacen(
        "rel NULL",
        "rel :Date str \"2026\"",
        1,
    );
    assert_eq!(read_all(pdb_typed.as_bytes()).len(), 1);

    // `NULL` in `algorithm-options` before MatrixName sets `ParamValue::NullElement`; after both
    // MatrixName and EvalueThreshold it is ignored.
    let ao_before = text.replacen(
        "algorithm-options {\n        {",
        "algorithm-options {\n        NULL,\n        {",
        1,
    );
    let archives = read_all(ao_before.as_bytes());
    assert_eq!(archives.len(), 1);
    let RequestBody::QueueSearch(search) = &archives[0].as_ref().unwrap().body else {
        panic!("queue-search");
    };
    assert!(matches!(search.matrix_name, Some(ParamValue::NullElement)));
    assert!(matches!(
        search.evalue_threshold,
        Some(ParamValue::NullElement)
    ));

    // `:Type` prefix does not add an extra frame to Bad-char 803.7 trace.
    let typed_bc = text
        .replacen(
            "seq-set {\n          seq {",
            "seq-set {\n          :Seq-entry seq {",
            1,
        )
        .replacen(
            "              title \"",
            "              :Seqdesc title \"\x01",
            1,
        );
    let (_, posts) = read_with_posts(typed_bc.as_bytes());
    assert_eq!(posts.len(), 1, "{posts:?}");
    assert!(
        posts[0].starts_with(
            "Error: (803.7) Blast4-archive.request.body.queue-search.queries.bioseq-set.\
             seq-set.E.seq.descr.E.title"
        ),
        "{:?}",
        posts[0]
    );
}

// NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1133-1221
// NCBI reference (598d8ae6): c++/src/serial/classinfob.cpp:244-252
// `:Type` of another type than the declared one: NCBI's `ReadPointer` reads the value as that
// class when its process has built the class, posts what it posts in it and stops at
// "incompatible member type", and stops at "class not found" otherwise; rpsbproc 0.5.1 ends the
// input at either (exit status 0). LOSAT keeps NCBI's registry of the classes built so far (the
// classes of the values read, and of the members read or passed absent), and reads or stops as
// NCBI does.
#[test]
fn pointers_to_a_value_of_another_type() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let descr = |value: &str| {
        let anchor = "            descr {\n              user {";
        let with = format!("            descr {{\n              {value},\n              user {{");
        text.replacen(anchor, &with, 1)
    };
    let query = "seq-set.E.seq";
    let posted = |input: String, trace: &str| {
        let (archives, posts) = read_with_posts(input.as_bytes());
        assert!(archives.is_empty(), "{trace}: {archives:?}");
        assert_eq!(posts.len(), 1, "{trace}: {posts:?}");
        let head = format!(
            "Error: (803.7) Blast4-archive.request.body.queue-search.queries.bioseq-set.{query}.{trace}\n"
        );
        assert!(posts[0].starts_with(&head), "{trace}: {:?}", posts[0]);
    };
    let silent = |input: String| {
        let (archives, posts) = read_with_posts(input.as_bytes());
        assert!(
            archives.is_empty() && posts.is_empty(),
            "{archives:?} {posts:?}"
        );
    };

    // A `Seq-id` (the query's id was read before it) where a `Seqdesc` belongs.
    posted(descr(":Seq-id local str \"a\x01b\""), "descr.E.local.str");
    silent(descr(":Seq-id local str \"ab\""));
    // The enclosing `Seq-descr`, and the `Bioseq-set` that holds the query.
    posted(descr(":Seq-descr { title \"a\x01b\" }"), "descr.E.E.title");
    posted(
        descr(":Bioseq-set { release \"a\x01b\" }"),
        "descr.E.release",
    );
    // A name that the archive's types do not reach.
    silent(descr(":Nope local str \"a\x01b\""));
    // A `Dbtag`, which no value read so far holds: NCBI's registry has its class once the
    // `Bioseq-set` that holds the query passed its absent OPTIONAL `coll`.
    posted(descr(":Dbtag { db \"a\x01b\", tag id 1 }"), "descr.E.db");
    silent(descr(":Dbtag { db \"ab\", tag id 1 }"));

    // `PDB-seq-id.rel`, a `Date`.
    let id = |rel: &str| {
        text.replacen(
            "            id {\n              local str \"Query_1\"\n            },",
            &format!("            id {{\n              pdb {{ mol \"1ABC\", rel {rel} }}\n            }},"),
            1,
        )
    };
    posted(id(":Seq-id local str \"a\x01b\""), "id.E.pdb.rel.local.str");
    silent(id(":Nope str \"2026\""));
}

// NCBI reference (RpsbProc 0.5.1, 2025-05-13): RpsbProc/src/common/biodata_core.cpp:504-523
// NCBI reference (598d8ae6): c++/src/serial/exception.cpp:86-150
// A `DefLine` field of a `CFastaReader` `User-object` whose `User-field.data` is not a `str`
// (each of the 11 other variants): for a query with a local id, NCBI's `GetStr()` throws
// `CInvalidChoiceSelection::eFail` naming the variant; a query without a local id is processed.
// The first problem in document order decides: a `str` `DefLine` before it does not stop it, a
// non-string `DefLine` before a `NULL` `User-field` throws, a `NULL` `User-field` before it is
// refused (NCBI stops with a NULL pointer stack trace there).
#[test]
fn non_string_cfasta_defline_produces_ncbi_choice_selection_for_all_variants() {
    use crate::rpsbproc::data::CddData;
    use crate::rpsbproc::query::{process_blast_results, DomQuery, ProcessError};

    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let old_defline = "                    label str \"DefLine\",\n                    \
                       data str \">NP_414783.1 protein YkfF [Escherichia coli str.\n \
                       K-12 substr. MG1655]\"";
    assert!(text.contains(old_defline));
    let defline = |data: &str| {
        text.replacen(
            old_defline,
            &format!("                    label str \"DefLine\",\n                    data {data}"),
            1,
        )
    };
    let process = |input: &str| -> std::result::Result<Vec<DomQuery>, ProcessError> {
        let mut archives = read_all(input.as_bytes());
        assert_eq!(archives.len(), 1);
        let RequestBody::QueueSearch(mut search) = archives.remove(0).unwrap().body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(entries) = &mut search.queries else {
            panic!("bioseq-set");
        };
        process_blast_results(entries, &[], &CddData::default())
    };
    let thrown = |input: &str| -> String {
        let Err(ProcessError::Exception(exc)) = process(input) else {
            panic!("expected CInvalidChoiceSelection");
        };
        assert_eq!(exc.site().kind, "CInvalidChoiceSelection::eFail");
        String::from_utf8_lossy(exc.get_msg()).into_owned()
    };
    let message = |variant: &str| {
        format!(
            "CUser_field::C_Data::GetStr(): Invalid choice selection: \
             NCBI-General::User-field.data.{variant}"
        )
    };

    let variants: [(&str, &str); 11] = [
        ("int", "int 42"),
        ("real", "real { 1, 10, 0 }"),
        ("bool", "bool TRUE"),
        ("os", "os '01'H"),
        (
            "object",
            "object { type str \"X\", data { { label str \"k\", data int 1 } } }",
        ),
        ("strs", "strs { \"a\" }"),
        ("ints", "ints { 1 }"),
        ("reals", "reals { { 1, 10, 0 } }"),
        ("oss", "oss { '01'H }"),
        ("fields", "fields { { label str \"k\", data str \"v\" } }"),
        (
            "objects",
            "objects { { type str \"X\", data { { label str \"k\", data int 1 } } } }",
        ),
    ];
    for (variant, data) in variants {
        assert_eq!(thrown(&defline(data)), message(variant), "{variant}");
    }

    // A query without a local id: `ObtainUserDeflineFromBioseq` is not reached.
    let not_local = defline("int 7").replacen(
        "            id {\n              local str \"Query_1\"\n            },",
        "            id {\n              gi 5\n            },",
        1,
    );
    assert!(matches!(process(&not_local), Ok(queries) if queries.len() == 1));

    // The first problem in document order.
    let str_then_int = defline("str \">x\"\n                  },\n                  {\n                    label str \"DefLine\",\n                    data int 7");
    assert_eq!(thrown(&str_then_int), message("int"));
    let int_then_null = defline("int 7\n                  },\n                  NULL,\n                  {\n                    label str \"Other\",\n                    data int 1");
    assert_eq!(thrown(&int_then_null), message("int"));
    let null_then_int = text.replacen(
        old_defline,
        "                    label str \"Other\",\n                    data int 1\n                  },\n                  NULL,\n                  {\n                    label str \"DefLine\",\n                    data int 7",
        1,
    );
    assert!(matches!(
        process(&null_then_int),
        Err(ProcessError::Unsupported(_))
    ));
}

// `ObtainUserDeflineFromBioseq` (biodata_core.cpp:497-530, cited at `fill_sequence`) walks every
// descriptor of a local-id query in order, so a `NULL` `Seqdesc` takes its place among the
// failures of the `CFastaReader` objects (`Query::defline_error`): the first one decides. A `NULL`
// before the first title or before the first source with a taxid is reached by the scans before
// that walk too (`Query::descr_null` is `Some(true)`).
#[test]
fn a_null_seqdesc_takes_its_place_in_the_defline_order() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let start = text.find("            descr {\n").unwrap() + "            descr {\n".len();
    let end = start
        + text[start..]
            .find("\n            },\n            inst {")
            .unwrap();
    let read = |items: &[&str]| -> (Option<DeflineError>, Option<bool>) {
        let descr = items
            .iter()
            .map(|item| format!("              {item}"))
            .collect::<Vec<_>>()
            .join(",\n");
        let input = format!("{}{descr}{}", &text[..start], &text[end..]);
        let mut archives = read_all(input.as_bytes());
        assert_eq!(archives.len(), 1, "{items:?}");
        let RequestBody::QueueSearch(search) = archives.remove(0).unwrap().body else {
            panic!("queue-search");
        };
        let Queries::BioseqSet(entries) = &search.queries else {
            panic!("bioseq-set");
        };
        let SeqEntry::Seq(query) = &entries[0] else {
            panic!("seq");
        };
        (query.defline_error, query.descr_null)
    };
    let title = "title \"q\"";
    let source = "source { org { db { { db \"taxon\", tag id 9606 } } } }";
    let int = "user { type str \"CFastaReader\", data { { label str \"DefLine\", data int 7 } } }";
    let (int_first, null_first) = (
        Some(DeflineError::NonString("int")),
        Some(DeflineError::NullSeqdesc),
    );

    // After the title and the source with a taxid: only the DefLine walk reaches the `NULL`.
    assert_eq!(
        read(&[title, source, int, "NULL"]),
        (int_first, Some(false))
    );
    assert_eq!(
        read(&[title, source, "NULL", int]),
        (null_first, Some(false))
    );
    // Before the title, or with no source that gives a taxid.
    assert_eq!(
        read(&["NULL", int, title, source]),
        (null_first, Some(true))
    );
    assert_eq!(read(&[title, int, "NULL"]), (int_first, Some(true)));
    assert_eq!(read(&[title, source, int]), (int_first, None));
}

// NCBI reference (598d8ae6): c++/src/serial/ptrinfo.cpp:210-227
// An OPTIONAL `CRef<>` member given as `NULL` builds its type as one passed absent does: NCBI's
// reader asks for the type that the pointer is declared with (`GetPointedType`) before it reads
// `NULL`. A `Seq-inst.hist NULL` in the first archive lets the second read `:Seq-hist` where a
// `Seqdesc` belongs, and post in it, as the row `first_level_other_type_passed_at_end` (`hist`
// absent) does; no other value of these archives builds `Seq-hist` (`typed_optional_ref`).
#[test]
fn a_null_optional_pointer_builds_its_type() {
    let text =
        include_str!("../../tests/fixtures/rpsbproc/arch/first_level_other_type_passed_at_end.asn")
            .replacen("local str \"ab\" } } }", "local str \"a\x01b\" } } }", 1);
    // On the line of `seq-data`, so that the post's line number stays.
    let null = text.replacen("TATR\"\n", "TATR\", hist NULL\n", 1);
    assert_ne!(null, text);
    let (archives, posts) = read_with_posts(text.as_bytes());
    assert_eq!(posts.len(), 1, "{posts:?}");
    let (null_archives, null_posts) = read_with_posts(null.as_bytes());
    assert_eq!(null_archives.len(), archives.len());
    assert_eq!(null_posts, posts);
}

// `ParseAlignScores` (cited at `align_score`) reads a hit's score list in order and stops at the
// first `NULL` `Score` (a NULL pointer stack trace) or at the first `score`, `num_ident`,
// `e_value` or `bit_score` whose value is of the other variant (NCBI's choice exception): the
// reader keeps that first one (`Align::score_problem`), whichever of the two it is; what comes
// after it changes nothing, and scores of other names are not looked at.
#[test]
fn the_first_score_problem_is_kept_in_list_order() {
    let text = String::from_utf8(ONE.to_vec()).unwrap();
    let start = text.find("        score {\n").unwrap() + "        score {\n".len();
    let end = start
        + text[start..]
            .find("\n        },\n        segs denseg {")
            .unwrap();
    let read = |items: &[&str]| -> Option<ScoreProblem> {
        let scores = items
            .iter()
            .map(|item| format!("          {item}"))
            .collect::<Vec<_>>()
            .join(",\n");
        let input = format!("{}{scores}{}", &text[..start], &text[end..]);
        let mut archives = read_all(input.as_bytes());
        assert_eq!(archives.len(), 1, "{items:?}");
        let archive = archives.remove(0).unwrap();
        let aligns = archive.results.alignments.unwrap();
        assert_eq!(aligns.len(), 1, "{items:?}");
        aligns[0].score_problem
    };
    let score = "{ id str \"score\", value int 337 }";
    let real_score = "{ id str \"score\", value real { 337, 10, 0 } }";
    let int_e_value = "{ id str \"e_value\", value int 0 }";
    let real_unread = "{ id str \"blast_score\", value real { 337, 10, 0 } }";
    let (null, real_first) = (
        Some(ScoreProblem::Null),
        Some(ScoreProblem::OtherType("score")),
    );

    assert_eq!(read(&[score, real_unread]), None);
    // Either order of a `NULL` and a score of the other variant: the first one is kept.
    assert_eq!(read(&[real_score, "NULL"]), real_first);
    assert_eq!(read(&["NULL", real_score]), null);
    assert_eq!(read(&[score, real_unread, "NULL", real_score]), null);
    assert_eq!(read(&[real_unread, real_score, "NULL"]), real_first);
    // Two of a kind: the first one too.
    assert_eq!(
        read(&[score, int_e_value, real_score, "NULL"]),
        Some(ScoreProblem::OtherType("e_value"))
    );
    assert_eq!(read(&["NULL", "NULL", int_e_value]), null);
}

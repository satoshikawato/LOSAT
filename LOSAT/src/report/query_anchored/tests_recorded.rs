//! The recorded query-anchored sections of NCBI BLAST+ 2.17.0 in
//! `LOSAT/tests/unit/query_anchored_cases/*.tsv`, each compared by the test of its name in
//! `tests_t3b.rs`, `tests_t3c.rs`, `tests_t3c_self.rs` or `tests_x2g.rs`. The head of each file says
//! where its cases come from and what each field is.

use super::*;
use crate::algorithm::tblastx::report::DisplayCode;
use crate::common::{GapEditOp, Hit};
use crate::report::serial::seqalign::{
    empty_row_segments, nucleotide_row_segments, translated_row_segments, Segments,
};
use crate::utils::case_file_tests::CaseFile;
use crate::utils::genetic_code::GeneticCode;
use std::collections::BTreeMap;

/// An HSP: the subject's index, qstart, qend, sstart, send (1-based, in the records), the query's and
/// the subject's frames in their records (0 for a protein) and the BTOP (empty: length 0).
pub(super) type Row<S> = (u32, u32, u32, u32, u32, i8, i8, S);

/// A probe's sequences as the report shows them (letters and label), with their masks and genetic
/// codes.
pub(super) struct Probe {
    /// `blastn`, `blastx`, `tblastn` or `tblastx`.
    pub program: String,
    pub query: (Vec<u8>, String),
    pub subjects: Vec<(Vec<u8>, String)>,
    pub masks: Vec<(SeqKey, Mask)>,
    pub query_code: Option<DisplayCode>,
    pub subject_code: Option<DisplayCode>,
    /// The subject that is the query's own record.
    pub own: Option<u32>,
}

impl Probe {
    fn sequence(&self, seq: SeqKey) -> &(Vec<u8>, String) {
        match seq {
            SeqKey::Query => &self.query,
            SeqKey::Subject(index) => &self.subjects[index as usize],
            SeqKey::Row(_) => unreachable!("no query row of another sequence"),
        }
    }

    /// The HSPs `rows`, in NCBI's order, made into Dense-segs by the report's owners.
    pub(super) fn hsps<S: AsRef<str>>(&self, rows: &[Row<S>]) -> Hsps {
        self.hsps_at(rows, 0)
    }

    /// `hsps` with each subject start moved by `subject_offset` (a subject whose records the
    /// probe's letters are from there on).
    pub(super) fn hsps_at<S: AsRef<str>>(&self, rows: &[Row<S>], subject_offset: u64) -> Hsps {
        let query_len = self.query.0.len();
        let mut hsps = match self.program.as_str() {
            "blastn" => Hsps::of_nucleotides(),
            "tblastn" => Hsps::of_translated_subjects(),
            "blastx" => Hsps::of_translated_query(query_len),
            "tblastx" => Hsps::of_translated_nucleotides(query_len),
            other => panic!("no program {other}"),
        };
        if let Some(own) = self.own {
            hsps.set_query_bioseq(own);
        }
        let mut segments = Segments::default();
        for &(subject, qstart, qend, sstart, send, qframe, sframe, ref btop) in rows {
            let btop = btop.as_ref();
            let blastn = self.program == "blastn";
            let minus = blastn && sstart > send;
            let hit = Hit {
                q_start: qstart as usize,
                q_end: qend as usize,
                s_start: sstart as usize,
                s_end: send as usize,
                e_value: 0.0,
                query_frame: if minus { -1 } else { i32::from(qframe) },
                gap_info: Some(ops_of_btop(btop, minus)),
                ..Hit::blank()
            };
            // The frames as NCBI prints them: BLASTN's strands, and 0 for a protein alone.
            if blastn {
                assert_eq!((qframe, sframe), (1, if minus { -1 } else { 1 }));
            } else {
                let translated = (self.program != "tblastn", self.program != "blastx");
                assert_eq!((qframe != 0, sframe != 0), translated);
            }
            let strands = if blastn {
                nucleotide_row_segments(&hit, &mut segments)
            } else if btop.is_empty() {
                empty_row_segments(&hit, qframe, &mut segments)
            } else {
                let query = (qframe != 0).then_some((qframe, query_len));
                let subject_row =
                    (sframe != 0).then(|| (sframe, self.subjects[subject as usize].0.len()));
                translated_row_segments(&hit, query, subject_row, &mut segments)
            };
            hsps.push_dense_seg(
                SeqKey::Query,
                subject,
                segments.stored_starts(),
                segments.lens(),
                0,
                subject_offset,
                strands,
            );
        }
        hsps
    }
}

impl Sequences for Probe {
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        super::tests::labels_match(self, a, b)
    }

    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        let letters = &self.sequence(seq).0[from as usize..=to as usize];
        out.extend(letters.iter().map(u8::to_ascii_uppercase));
    }

    fn label(&self, seq: SeqKey, out: &mut Vec<u8>) {
        out.extend_from_slice(self.sequence(seq).1.as_bytes());
    }

    fn masks(&self, seq: SeqKey, out: &mut Vec<Mask>) {
        out.extend(self.masks.iter().filter(|of| of.0 == seq).map(|of| of.1));
    }

    fn genetic_code(&self, master: bool) -> Option<DisplayCode> {
        if master {
            self.query_code
        } else {
            self.subject_code
        }
    }
}

/// The edit script of a BTOP string (`reverse`: in the minus-strand context, against the BTOP's
/// plus-strand query order).
fn ops_of_btop(btop: &str, reverse: bool) -> Vec<GapEditOp> {
    let bytes = btop.as_bytes();
    let mut ops: Vec<GapEditOp> = Vec::new();
    let mut push = |op: GapEditOp| match (ops.last_mut(), op) {
        (Some(GapEditOp::Sub(n)), GapEditOp::Sub(m)) => *n += m,
        (Some(GapEditOp::Ins(n)), GapEditOp::Ins(m)) => *n += m,
        (Some(GapEditOp::Del(n)), GapEditOp::Del(m)) => *n += m,
        _ => ops.push(op),
    };
    let mut at = 0;
    while at < bytes.len() {
        if bytes[at].is_ascii_digit() {
            let end = at
                + bytes[at..]
                    .iter()
                    .take_while(|b| b.is_ascii_digit())
                    .count();
            push(GapEditOp::Sub(btop[at..end].parse().expect("a BTOP run")));
            at = end;
        } else {
            push(match (bytes[at], bytes[at + 1]) {
                (b'-', _) => GapEditOp::Del(1),
                (_, b'-') => GapEditOp::Ins(1),
                _ => GapEditOp::Sub(1),
            });
            at += 2;
        }
    }
    if reverse {
        ops.reverse();
    }
    ops
}

/// A genetic code as the rows translate with it.
pub(super) fn code(id: u8) -> DisplayCode {
    DisplayCode::new(&GeneticCode::try_from_id(id).expect("a genetic code"))
}

/// One recorded section.
pub(super) struct Case {
    name: String,
    pub probe: Probe,
    pub rows: Vec<Row<String>>,
    /// `-outfmt`, 1 to 4.
    format: u8,
    line_length: usize,
    /// NCBI's bytes.
    expected: String,
}

/// A file of recorded sections.
pub(super) struct Recorded {
    /// The letters of the sequences by name.
    pub sequences: BTreeMap<String, Vec<u8>>,
    cases: Vec<Case>,
}

/// The value of the next line, a line of `key`: words with one blank between them, from which
/// `read` makes the value.
fn words<T, const N: usize>(
    file: &mut CaseFile,
    key: &str,
    read: impl Fn([&str; N]) -> Option<T>,
) -> T {
    let text = file.text(key);
    let words: Vec<&str> = text.split(' ').collect();
    let value = words.try_into().ok().and_then(read);
    value.unwrap_or_else(|| file.fail(file.at - 1, "a bad value"))
}

/// The file `<file>.tsv`. Each of its cases has to have its test in `tests_<file>.rs`.
pub(super) fn recorded(file: &str) -> Recorded {
    let (path, text, tests, count) = match file {
        "t3b" => (
            "t3b.tsv",
            include_str!("../../../tests/unit/query_anchored_cases/t3b.tsv"),
            include_str!("tests_t3b.rs"),
            12,
        ),
        "t3c" => (
            "t3c.tsv",
            include_str!("../../../tests/unit/query_anchored_cases/t3c.tsv"),
            include_str!("tests_t3c.rs"),
            12,
        ),
        "t3c_self" => (
            "t3c_self.tsv",
            include_str!("../../../tests/unit/query_anchored_cases/t3c_self.tsv"),
            include_str!("tests_t3c_self.rs"),
            8,
        ),
        "x2g" => (
            "x2g.tsv",
            include_str!("../../../tests/unit/query_anchored_cases/x2g.tsv"),
            include_str!("tests_x2g.rs"),
            4,
        ),
        _ => panic!("no file {file}"),
    };
    let mut lines = CaseFile::new(path, text);
    let list = lines.list("sequence", |lines, key| {
        words(lines, key, |[name, letters]| {
            Some((name.to_string(), letters.as_bytes().to_vec()))
        })
    });
    let mut sequences = BTreeMap::new();
    for (name, letters) in list {
        let before = sequences.insert(name, letters);
        assert!(before.is_none(), "{path}: a sequence given twice");
    }
    let cases = lines.cases(|lines, name| {
        let named = |[name, label]: [&str; 2]| Some((sequences.get(name)?.clone(), label.into()));
        let probe = Probe {
            program: lines.text("program"),
            query: words(lines, "query", named),
            subjects: lines.list("subject", |lines, key| words(lines, key, named)),
            masks: lines.list("mask", |lines, key| {
                words(lines, key, |[seq, from, to, frame]| {
                    let seq = match seq {
                        "query" => SeqKey::Query,
                        index => SeqKey::Subject(index.parse().ok()?),
                    };
                    let mask = (from.parse().ok()?, to.parse().ok()?, frame.parse().ok()?);
                    Some((seq, mask))
                })
            }),
            query_code: lines.optional("query_code", CaseFile::parsed).map(code),
            subject_code: lines.optional("subject_code", CaseFile::parsed).map(code),
            own: lines.optional("own", CaseFile::parsed),
        };
        let rows = lines.list("row", |lines, key| {
            words(lines, key, |[subject, qs, qe, ss, se, qf, sf, btop]| {
                Some((
                    subject.parse().ok()?,
                    qs.parse().ok()?,
                    qe.parse().ok()?,
                    ss.parse().ok()?,
                    se.parse().ok()?,
                    qf.parse().ok()?,
                    sf.parse().ok()?,
                    if btop == "empty" { "" } else { btop }.to_string(),
                ))
            })
        });
        Case {
            name,
            probe,
            rows,
            format: lines.parsed("format"),
            line_length: lines.parsed("line_length"),
            expected: lines.text_lines("section"),
        }
    });
    assert_eq!(cases.len(), count, "{path}");
    let tests: String = tests.split_whitespace().collect();
    for Case { name, .. } in &cases {
        let test = format!("#[test]fn{name}(){{check(\"{file}\",\"{name}\"");
        assert!(tests.contains(&test), "{path}: no test compares {name}");
    }
    Recorded { sequences, cases }
}

/// The case `name` of `<file>.tsv`.
pub(super) fn case(file: &str, name: &str) -> Case {
    let mut cases = recorded(file).cases.into_iter();
    let case = cases.find(|case| case.name == name);
    case.unwrap_or_else(|| panic!("{file}.tsv has no case {name}"))
}

/// Compares `write_section` with the section that NCBI wrote in the case `name` of `<file>.tsv`.
pub(super) fn check(file: &str, name: &str) {
    let case = case(file, name);
    let view = View {
        identity: matches!(case.format, 1 | 3),
        anchored: matches!(case.format, 1 | 2),
        html: false,
    };
    let hsps = case.probe.hsps(&case.rows);
    let mut out = Vec::new();
    write_section(&mut out, view, case.line_length, &hsps, &case.probe).expect("the section");
    assert_eq!(String::from_utf8(out).expect("ASCII"), case.expected);
}

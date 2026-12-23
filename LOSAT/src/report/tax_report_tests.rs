//! Tests of the organism report (outfmt 18) against NCBI BLAST+ 2.17.0's bytes (probe of line RG
//! T2, `remaining-gaps-20261112/T/t2/out`), with the taxonomy database `tests/seqdb/taxdb/of18`
//! (`of18.tsv`: the probe's `t2` database).

use super::*;
use crate::api::local_blast::OutputSink;
use crate::seqdb::taxdb::LazyTaxDb;
use crate::seqdb::SearchPath;
use std::path::{Path, PathBuf};

/// `organism_report` of HSPs whose Seq-aligns all read, ended with the report's text.
fn report_of(
    hsps: &[TaxHsp],
    subjects: &dyn TaxSubjects,
    lookups: &mut TaxLookups,
    html: bool,
) -> Result<(Vec<Step>, Text)> {
    let (steps, ending) = organism_report(
        hsps,
        &[],
        subjects,
        lookups,
        html,
        &mut FirstRankRead::default(),
    )?;
    match ending {
        Ending::Report(text) => Ok((steps, text)),
        Ending::Throws(_) => panic!("a report of Seq-aligns that all read does not throw"),
    }
}

fn fixture(variant: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/taxdb")
        .join(variant)
}

/// The organism report's names of the taxonomy database in `dir` (as the search path's current
/// directory and `BLASTDB`), opened at the first lookup.
fn names_in(dir: &Path) -> TabularNames {
    let path = SearchPath::new(dir, Some(dir.as_os_str()), None);
    TabularNames::for_report(
        TaxNamesDb::new(
            std::sync::Arc::new(LazyTaxDb::new(path)),
            None,
            |error: crate::seqdb::SeqDbError, _: &str| anyhow::anyhow!("{error}"),
        ),
        Some("blastp"),
    )
}

/// The names of the fixture taxonomy database `variant` (`None`: no database).
fn names(variant: Option<&str>) -> Option<TabularNames> {
    Some(names_in(&fixture(variant?)))
}

/// The lookups of `names` without a `./.ncbirc` (the test process's directory is not read).
fn lookups(names: Option<&TabularNames>) -> TaxLookups {
    TaxLookups::with_registry(names, "BLASTP", Some("blastp"), None)
}

struct Subjects(Vec<Vec<TaxDefline>>);

impl TaxSubjects for Subjects {
    fn deflines(&self, subject: usize) -> &[TaxDefline] {
        &self.0[subject]
    }

    fn refused(&self, subject: usize, reason: &str) -> anyhow::Error {
        anyhow::anyhow!("subject {subject} {reason}")
    }
}

fn line(label: &str, title: &str, taxid: i32) -> TaxDefline {
    TaxDefline {
        label: label.as_bytes().to_vec(),
        title: TaxTitle::Text(title.as_bytes().to_vec()),
        taxid,
        rank: PrintedRank::none(),
    }
}

fn hsp(subject: usize, evalue: f64, bit_score: f64) -> TaxHsp {
    TaxHsp {
        subject,
        evalue,
        bit_score,
    }
}

/// The organism report (without the caption and the `Query=` block) and its reads and lookups.
fn report(
    subjects: &dyn TaxSubjects,
    hsps: &[TaxHsp],
    names: Option<&TabularNames>,
) -> (Vec<u8>, Vec<Step>) {
    let (steps, text) = report_of(hsps, subjects, &mut lookups(names), false).unwrap();
    let mut out = Vec::new();
    text.insert_into(
        &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut out)).unwrap(),
    )
    .unwrap();
    (out, steps)
}

/// The taxids that `steps` look up, in order.
fn looked_up(steps: &[Step]) -> Vec<i32> {
    steps
        .iter()
        .filter_map(|step| match step {
            Step::LookUp(taxid) => Some(*taxid),
            Step::Read { .. } | Step::FailedRank(_) => None,
        })
        .collect()
}

fn text(lines: &[&str]) -> Vec<u8> {
    lines.concat().into_bytes()
}

#[test]
fn add_spaces_centres_cuts_and_pads_as_ncbi() {
    // probe `blastp.d.ids.t2`: 42 + 16 + 42.
    let caption = add_spaces(b"Tax BLAST report", 100, Place::Center, true, true).flat();
    assert_eq!(
        caption,
        format!("\n{0}Tax BLAST report{0}\n", " ".repeat(42)).into_bytes()
    );
    assert_eq!(
        add_spaces(b"abc", 5, Place::End, false, false).flat(),
        b"abc   "
    );
    // Shorter than the value: cut to `width - 3`, then `...` and one space.
    assert_eq!(
        add_spaces(b"abcdefgh", 6, Place::End, false, false).flat(),
        b"abc... "
    );
    // Widths 0 to 2: `width - 3` wraps and `substr` keeps the whole value.
    for width in 0..3 {
        assert_eq!(
            add_spaces(b"Accession", width, Place::End, false, false).flat(),
            b"Accession... "
        );
    }
    assert_eq!(
        add_spaces(b"Description", 0, Place::Center, false, false).flat(),
        b" Description... "
    );
}

#[test]
fn a_query_without_hsps_has_every_width_zero() {
    // probe `blastp.d.ids.t2`, query pq2.
    let (out, steps) = report(&Subjects(Vec::new()), &[], None);
    assert_eq!(
        out,
        text(&[
            "\n",
            &" ".repeat(43),
            "Organism Report",
            &" ".repeat(43),
            "\n",
            "Accession...  Description... Score... E-value... \n",
        ])
    );
    assert!(steps.is_empty());
}

#[test]
fn rows_group_by_taxid_in_first_seen_order_with_ncbi_widths() {
    // probe `blastp.d.ids.t2` (excerpt): the template tokens of taxid 8888's names and of a
    // title are replaced by the later calls of the chain; a title longer than the description is
    // cut before the replacements, so `<@descr_text@>` survives where the cut keeps it.
    let subjects = Subjects(vec![
        vec![line("XP_000101", "subject one two HSPs", 9606)],
        vec![line("XP_000109", "subject nine", 8888)],
        vec![line("P99902", "subject two", 10090)],
        vec![line(
            "XP_000105",
            "subject five <@score@> s <@evalue@> e <@acc_hd@> a <@descr_text@> d <@taxid@> t",
            32630,
        )],
        vec![line("s7_not_in_taxdb_long_label", "subject seven", 777)],
        vec![line("1ABC_A", "subject six", 4932)],
        vec![line("BAA00110", "subject ten", 12908)],
    ]);
    let names = names(Some("of18"));
    let hsps = [
        hsp(0, 5e-109, 313.2),
        hsp(0, 1e-3, 30.0),
        hsp(1, 7e-57, 168.3),
        hsp(2, 4e-53, 159.1),
        hsp(3, 9e-43, 131.7),
        hsp(4, 2e-40, 120.0),
        hsp(5, 1e-45, 139.4),
        hsp(6, 2e-28, 94.04),
    ];
    let (out, steps) = report(&subjects, &hsps, names.as_ref());
    let want = text(&[
        "\n",
        &" ".repeat(43),
        "Organism Report",
        &" ".repeat(43),
        "\n",
        "Accession                                          Description                        Score E-value \n",
        "\n                                   Homo sapiens (human) [primates]                                   \n",
        " XP_000101                  subject one two HSPs                                       313   5e-109  \n",
        "\n Tok 8888 (b10090 c 1) sp. (b10090 c <@numhits@... \n",
        " XP_000109                  subject nine                                               168   7e-57   \n",
        "\n                                Mus musculus (house mouse) [rodents]                                \n",
        " P99902                     subject two                                                159   4e-53   \n",
        "\n                                     synthetic construct () [-]                                     \n",
        " XP_000105                  subject five 131    s 9e-43    e Accession                   a <@de... 131   9e-43   \n",
        "\n                               Saccharomyces cerevisiae  [ascomycetes]                               \n",
        " 1ABC_A                     subject six                                                139   1e-45   \n",
        "\n                              unclassified sequences () [unclassified]                              \n",
        " BAA00110                   subject ten                                                94.0  2e-28   \n",
    ]);
    assert_eq!(
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&want)
    );
    // Each taxid once, in the order of the definition lines that reach it, each after the read of
    // its subject; the second HSP of subject 0 is skipped (the previous id), so it reads nothing.
    assert_eq!(
        looked_up(&steps),
        [9606, 8888, 10090, 32630, 777, 4932, 12908]
    );
    // Each read of a subject reads its definition lines again at the first (`title_again`).
    assert_eq!(
        steps.iter().step_by(2).copied().collect::<Vec<_>>(),
        (0..7)
            .map(|subject| Step::Read {
                subject,
                title_again: true
            })
            .collect::<Vec<_>>()
    );
}

#[test]
fn a_subject_whose_lookup_throws_feeds_every_hsp_and_keeps_earlier_rows() {
    // probe `s2.blastp.md2.good`: definition lines 9606, 777 (not in the database), 10090. The
    // first line's row is kept, the next HSP of the subject is read again (no previous id), and
    // the third line never widens the columns.
    let subjects = Subjects(vec![vec![
        line("XP_000206", "md2 ok first", 9606),
        line("XP_000207", "md2 not in taxdb", 777),
        line("md2_third_long_label_never_seen", "third", 10090),
    ]]);
    let names = names(Some("of18"));
    let (out, steps) = report(
        &subjects,
        &[hsp(0, 1e-86, 243.4), hsp(0, 9.6, 11.9)],
        names.as_ref(),
    );
    let want = text(&[
        "\n",
        &" ".repeat(43),
        "Organism Report",
        &" ".repeat(43),
        "\n",
        "Accession                                 Description                                Score E-value \n",
        "\n                                   Homo sapiens (human) [primates]                                   \n",
        " XP_000206 md2 ok first                                                                243   1e-86   \n",
        " XP_000206 md2 ok first                                                                11.9  9.6     \n",
    ]);
    assert_eq!(
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&want)
    );
    // Taxid 777 is looked up again at the next HSP, after the subject is read again; the third
    // line's taxid never.
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::LookUp(9606),
            Step::LookUp(777),
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::LookUp(777)
        ]
    );
    // Without the database every lookup fails: no rows, every HSP widens the columns.
    let (out, _) = report(&subjects, &[hsp(0, 1e-86, 243.4), hsp(0, 9.6, 11.9)], None);
    assert!(
        out.ends_with(b"Score E-value \n"),
        "{}",
        String::from_utf8_lossy(&out)
    );
}

#[test]
fn consecutive_hsps_of_a_found_subject_give_one_row() {
    let subjects = Subjects(vec![
        vec![line("s1", "one", 9606)],
        vec![line("s2", "two", 9606)],
    ]);
    let names = names(Some("of18"));
    let hsps = [
        hsp(0, 1e-50, 200.0),
        hsp(0, 123456789.0, 10.0),
        hsp(1, 1e-5, 50.0),
    ];
    let (out, _) = report(&subjects, &hsps, names.as_ref());
    // The second HSP of s1 is skipped, so its 9-byte E-value widens nothing.
    assert!(
        out.windows(b"Score E-value \n".len())
            .any(|w| w == b"Score E-value \n"),
        "{}",
        String::from_utf8_lossy(&out)
    );
    assert_eq!(
        out.split(|&b| b == b'\n')
            .filter(|l| l.starts_with(b" s"))
            .count(),
        2
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1031-1034
/// A database sequence with a definition line without a Seq-id (x1 OID6 of line RG D1c-1c-b:
/// `NP_000110 g1`, then a line without a Seq-id; 3 HSPs, NCBI BLAST+ 2.17.0 probe `x.bp.x1.o18`
/// shows `NP_000110 g1` three times): its walk ends before that line and the sequence is taken as
/// shown, so its row comes once, with its first HSP's scores (approved exception 39 of
/// PD-LOSAT-NCBI-DEFECTS); its later HSPs read it again, as NCBI's do. A sequence whose first
/// line has no Seq-id (x1 OID3) writes no row and is read again at each HSP. Both text and HTML
/// forms follow the same rule.
#[test]
fn a_subject_with_a_line_without_a_seq_id_gives_its_rows_once() {
    use crate::report::db_subject::ParsedSubject;
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let refseq = |accession: &str| {
        vec![ParsedSeqId::Other(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })]
    };
    let subject = |lines: Vec<(Vec<ParsedSeqId>, &str, i32)>| {
        let deflines = lines
            .into_iter()
            .map(|(ids, title, taxid)| BlastDefline {
                ids,
                title: Some(title.as_bytes().to_vec()),
                taxid: Some(taxid),
                ..BlastDefline::default()
            })
            .collect();
        let set = DeflineSet {
            deflines,
            utf8: false,
        };
        Some(std::sync::Arc::new(ParsedSubject::new(set).unwrap()))
    };
    let parsed = [
        subject(vec![
            (refseq("NP_000110"), "g1", 9606),
            (vec![], "g2", 10090),
        ]),
        subject(vec![
            (vec![], "lead", 10090),
            (refseq("NP_000106"), "delta2", 9606),
        ]),
        subject(vec![(refseq("NP_000101"), "alpha", 9606)]),
    ];
    let queries = [TaxQuery {
        title: b"x1",
        title_rank: crate::seqid::rank::PrintedRank::none(),
        length: 150,
        hsps: Some(vec![
            hsp(0, 2.2, 15.4),
            hsp(0, 5.2, 14.6),
            hsp(0, 6.8, 14.2),
            hsp(1, 2.5, 15.2),
            hsp(1, 4.1, 14.8),
            hsp(2, 3.0, 15.0),
        ]),
    }];
    let source = crate::report::defline::SourceTaxname::Unnamed;
    let plain = |subject: usize| TaxPlain::Stored {
        oid: crate::seqdb::Oid::of_unrestricted(subject as u32),
        title: b"",
        source: &source,
        taxid: 9606,
    };
    let table = SubjectTable::new(&queries, &parsed, plain, true, None, "BLASTP");
    let names = names(Some("of18"));
    let hsps = queries[0].hsps.as_deref().unwrap();
    let (out, steps) = report(&table, hsps, names.as_ref());
    let rows: Vec<&[u8]> = out
        .split(|&b| b == b'\n')
        .filter(|row| row.starts_with(b" NP_"))
        .collect();
    let want: [&[u8]; 2] = [
        b" NP_000110 g1                                                                          15.4  2.2     ",
        b" NP_000101 alpha                                                                       15.0  3.0     ",
    ];
    assert_eq!(rows, want, "{}", String::from_utf8_lossy(&out));
    // The taxid of a line without a Seq-id is never looked up. NCBI reads a subject whose walk
    // meets such a line again at each of its next HSPs, its definition lines too where the
    // report shows a line of it (probe `K/kb/i9b2/lbprobe`); the rows are written once.
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::LookUp(9606),
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::Read {
                subject: 1,
                title_again: false
            },
            Step::Read {
                subject: 1,
                title_again: false
            },
            Step::Read {
                subject: 2,
                title_again: true
            }
        ]
    );
    // HTML form shows the same two rows once each and lists both accessions once in accList.
    let (html_steps, html_text) =
        report_of(hsps, &table, &mut lookups(names.as_ref()), true).unwrap();
    let mut html_bytes = Vec::new();
    html_text
        .insert_into(
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut html_bytes)).unwrap(),
        )
        .unwrap();
    let html_str = String::from_utf8_lossy(&html_bytes);
    assert_eq!(html_steps, steps);
    assert_eq!(html_str.matches(">NP_000110</a>").count(), 1, "{html_str}");
    assert_eq!(html_str.matches(">NP_000101</a>").count(), 1, "{html_str}");
    assert!(
        html_str.contains("value=\"NP_000110, NP_000101\""),
        "{html_str}"
    );
    assert!(!html_str.contains("NP_000106"), "{html_str}");
}

#[test]
fn a_description_width_that_wraps_pads_with_ncbis_runs() {
    // probe `wrap.blastp.s.long_name85.t2.as64` (NCBI 2.17.0, 64 GiB; `.sq` of its stdout): an
    // 85-byte label makes the description's `unsigned int` width 4294967295; the header is
    // `Accession<SP*2147483719>Description<SP*2147483642>Score E-value ` and the row
    // ` <label> <title><SP*4294967262>180   7e-63   `. The report keeps the runs as counts: the
    // segments are compared, no byte of the runs is made.
    let label = "N".repeat(85);
    let title = "name-only swissprot id of 85 bytes";
    let subjects = Subjects(vec![vec![line(&label, title, 0)]]);
    let names = names(Some("of18"));
    let (steps, text) = report_of(
        &[hsp(0, 7e-63, 180.3)],
        &subjects,
        &mut lookups(names.as_ref()),
        false,
    )
    .unwrap();
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::LookUp(0)
        ]
    );
    let row = format!(" {label} {title}<SP*4294967262>180   7e-63   \n");
    assert_eq!(
        String::from_utf8(squeezed(&text)).unwrap(),
        [
            &*format!("\n{0}Organism Report{0}\n", " ".repeat(43)),
            "Accession<SP*2147483719>Description<SP*2147483642>Score E-value \n",
            "\n                              Zero taxid sp. (zero common) [zeroblast]                              \n",
            row.as_str(),
        ]
        .concat()
    );
}

/// The text with every run of 64 spaces or more written `<SP*n>`, as the probe's `.sq` files
/// show NCBI's output (`T/t2/scripts/probe.py`).
fn squeezed(text: &Text) -> Vec<u8> {
    let mut out = Vec::new();
    let mut run = 0u64;
    let end_run = |out: &mut Vec<u8>, run: &mut u64| {
        if *run >= 64 {
            out.extend_from_slice(format!("<SP*{run}>").as_bytes());
        } else {
            out.resize(out.len() + *run as usize, b' ');
        }
        *run = 0;
    };
    for seg in &text.0 {
        match seg {
            Seg::Spaces(count) => run += count,
            Seg::Bytes(bytes) => {
                for &byte in bytes {
                    if byte == b' ' {
                        run += 1;
                    } else {
                        end_run(&mut out, &mut run);
                        out.push(byte);
                    }
                }
            }
        }
    }
    end_run(&mut out, &mut run);
    out
}

#[test]
fn a_long_organism_line_is_cut_to_97_bytes() {
    // probe `blastp.d.p55555.t2`.
    let names = names(Some("of18"));
    let mut lookups = lookups(names.as_ref());
    let line = organism_line(lookups.look_up(55555).unwrap().unwrap()).flat();
    assert_eq!(line.len(), 1 + 1 + 97 + 3 + 1 + 1);
    assert!(line.starts_with(b"\n Longus nominus xxx"));
    assert!(line.ends_with(b"... \n"));
}

#[test]
fn bl_taxid_in_a_name_is_refused() {
    // NCBI writes `STaxInfo::blNameTaxid`, an uninitialised `int` (`-1784` in probe
    // `s2.blastp.bltaxid`), where the report shows that taxid's group.
    static COUNTER: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tax-report-{}-{}",
        crate::utils::test_dir::process_id(),
        COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let (index, data) = crate_test_taxdb(&[
        (8889, b"bl <@bl_taxid@> sp.\tc\tb\tEukaryota"),
        (9606, b"Homo sapiens\thuman\tprimates\tEukaryota"),
    ]);
    std::fs::write(dir.join("taxdb.bti"), index).unwrap();
    std::fs::write(dir.join("taxdb.btd"), data).unwrap();
    let names = names_in(&dir);
    // A line of taxid 8889 that the report never reaches (its subject's earlier line throws)
    // is not refused.
    let unreached = Subjects(vec![vec![
        TaxDefline {
            title: TaxTitle::Throws,
            ..line("s0", "", 9606)
        },
        line("s1", "t", 8889),
    ]]);
    let (out, steps) = report(&unreached, &[hsp(0, 1e-5, 50.0)], Some(&names));
    assert_eq!(
        steps,
        [Step::Read {
            subject: 0,
            title_again: false
        }]
    );
    assert!(out.ends_with(b"Accession...  Description... Score... E-value... \n"));
    let reached = Subjects(vec![vec![line("s1", "t", 8889)]]);
    let error = report_of(
        &[hsp(0, 1e-5, 50.0)],
        &reached,
        &mut lookups(Some(&names)),
        false,
    )
    .err()
    .unwrap()
    .to_string();
    assert!(error.contains("<@bl_taxid@>"), "{error}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_title_that_throws_drops_its_subject_before_it_widens() {
    // probe `f1.d1.blastp.s.pd.t2` (T/t2/fix1): a `-subject` title of byte 0x81, which NCBI's
    // HtmlDecode cannot read, under a 45-byte label: no row, the accession column stays 9 wide,
    // and every HSP of the subject is read again and dropped.
    let subjects = Subjects(vec![
        vec![TaxDefline {
            title: TaxTitle::Throws,
            ..line("a_long_local_label_of_the_bad_title_record", "", 0)
        }],
        vec![line("s2good", "two", 0)],
    ]);
    let names = names(Some("of18"));
    let (out, steps) = report(
        &subjects,
        &[
            hsp(0, 0.0, 600.0),
            hsp(0, 1e-10, 60.0),
            hsp(1, 1e-53, 159.1),
        ],
        names.as_ref(),
    );
    let want = text(&[
        "\n",
        &" ".repeat(43),
        "Organism Report",
        &" ".repeat(43),
        "\n",
        "Accession                                 Description                                Score E-value \n",
        "\n                              Zero taxid sp. (zero common) [zeroblast]                              \n",
        " s2good    two                                                                         159   1e-53   \n",
    ]);
    assert_eq!(
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&want)
    );
    // Each HSP of the first subject reads it again; its title throws before the read again of
    // its definition lines (`title_again: false`).
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 0,
                title_again: false
            },
            Step::Read {
                subject: 0,
                title_again: false
            },
            Step::Read {
                subject: 1,
                title_again: true
            },
            Step::LookUp(0)
        ]
    );
}

/// A writer into a buffer that other writers share: the merged stream of a test.
#[derive(Clone, Default)]
struct Merged(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl Write for Merged {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn the_texts_of_a_subjects_read_come_before_its_lookups() {
    // NCBI BLAST+ 2.17.0 with `PRE_FETCH_SEQS_LIMIT=0` (review 2 of T2, `T/t2/review2/ws/out/
    // blastp.off.ncbi.txt`): after `Length=`, each subject's read (`GetBioseqHandle`) writes its
    // text before the lookups of its lines (`GetTaxInfo`), all before `Organism Report`. Here A
    // (9606) and B (99990, whose lookup in `offset_last_past_end` writes the offset error).
    let subjects = Subjects(vec![
        vec![line("AAA00001", "a_title", 9606)],
        vec![line("BBB00001", "b_title", 99990)],
    ]);
    let names = names(Some("offset_last_past_end"));
    let queries = [TaxQuery {
        title: b"q",
        title_rank: crate::seqid::rank::PrintedRank::none(),
        length: 250,
        hsps: Some(vec![hsp(0, 3e-171, 461.0), hsp(1, 1e-3, 30.0)]),
    }];
    let report = TaxReport::new(&queries, &subjects, lookups(names.as_ref()), false).unwrap();
    let reads = vec![vec![
        crate::report::query_warnings::SubjectRead::of_text(0, b"read A\n"),
        crate::report::query_warnings::SubjectRead::of_text(1, b"read B\n"),
    ]];
    let mut cursor = ReadCursor::new(&reads).unwrap();
    let merged = Merged::default();
    report
        .write_query(
            0,
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut merged.clone()))
                .unwrap(),
            &mut merged.clone(),
            Some((&mut cursor, 0)),
            None,
            (b"q", crate::seqid::rank::PrintedRank::none()),
            250,
        )
        .unwrap();
    let merged = String::from_utf8(std::mem::take(&mut *merged.0.lock().unwrap())).unwrap();
    let start = merged.find("Length=250\n").unwrap() + "Length=250\n".len();
    let end = merged
        .find(&format!("\n{}Organism Report", " ".repeat(43)))
        .unwrap();
    assert_eq!(
        &merged[start..end],
        "read A\nread B\nError: [blastp] Error: Offset error at end of taxdb file.\n"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:997-1019
#[test]
fn a_subjects_definition_lines_are_read_twice_at_each_seq_align_before_its_lookups() {
    // RG-KB 9b-2 (probe `K/kb/i9b2/probe`, `blastp.base.f18`): each read of a subject (its load,
    // `ExtractBlastDefline`) and the read again at its first line (`GetDisplayIds`) post the title's
    // replaced bytes, after the load's texts and before the line's lookup; A's HSP after B's reads
    // A again (B is not A); C's titles come before the lookup of its taxid (99990, whose lookup in
    // `offset_last_past_end` writes the offset error).
    let subjects = Subjects(vec![
        vec![line("AAA00001", "a_title", 9606)],
        vec![line("BBB00001", "b_title", 9606)],
        vec![line("CCC00001", "c_title", 99990)],
    ]);
    let names = names(Some("offset_last_past_end"));
    let queries = [TaxQuery {
        title: b"q",
        title_rank: crate::seqid::rank::PrintedRank::none(),
        length: 250,
        hsps: Some(vec![
            hsp(0, 3e-171, 461.0),
            hsp(1, 1e-3, 30.0),
            hsp(0, 1e-2, 28.0),
            hsp(2, 2e-2, 27.0),
        ]),
    }];
    let report = TaxReport::new(&queries, &subjects, lookups(names.as_ref()), false).unwrap();
    let reads = vec![vec![crate::report::query_warnings::SubjectRead::of_text(
        0,
        b"read A\n",
    )]];
    let mut cursor = ReadCursor::new(&reads).unwrap();
    let mut titles = crate::report::query_warnings::TitleDecodes::default();
    let ((pa, ta), (pc, tc)) = (title_posts(&["title A"]), title_posts(&["title C"]));
    titles.insert(0, pa);
    titles.insert(2, pc);
    let merged = Merged::default();
    report
        .write_query(
            0,
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut merged.clone()))
                .unwrap(),
            &mut merged.clone(),
            Some((&mut cursor, 0)),
            Some(&titles),
            (b"q", crate::seqid::rank::PrintedRank::none()),
            250,
        )
        .unwrap();
    let merged = String::from_utf8(std::mem::take(&mut *merged.0.lock().unwrap())).unwrap();
    let start = merged.find("Length=250\n").unwrap() + "Length=250\n".len();
    let end = merged
        .find(&format!("\n{}Organism Report", " ".repeat(43)))
        .unwrap();
    assert_eq!(
        &merged[start..end],
        format!("read A\n{ta}{ta}{ta}{ta}{tc}{tc}Error: [blastp] Error: Offset error at end of taxdb file.\n")
    );
}

#[test]
fn a_refused_title_is_refused_where_ncbi_makes_or_shows_it() {
    let refused = |shown_only| TaxDefline {
        title: TaxTitle::Refused {
            reason: "has a title".into(),
            shown_only,
        },
        ..line("s", "", 777)
    };
    let names = names(Some("of18"));
    let run = |subject: TaxDefline| {
        report_of(
            &[hsp(0, 1e-5, 50.0)],
            &Subjects(vec![vec![subject]]),
            &mut lookups(names.as_ref()),
            false,
        )
    };
    // Taxid 777 is not in the database: NCBI drops the row and never shows the title.
    assert!(run(refused(true)).is_ok());
    assert!(run(refused(false)).is_err());
    let shown = TaxDefline {
        taxid: 9606,
        ..refused(true)
    };
    assert_eq!(
        run(shown).err().unwrap().to_string(),
        "subject 0 has a title"
    );
}

#[test]
fn the_tax_browser_url_reads_ncbirc_as_ncbi() {
    use crate::blastinput::ncbi_registry::{read_registry, Layer};
    assert_eq!(
        tax_browser_url(None),
        b"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi".to_vec()
    );
    let read = read_registry(b"[BLASTFMTUTIL]\nPROTOCOL=http:\n", Layer::SystemWide).unwrap();
    assert_eq!(
        tax_browser_url(Some(&read)),
        b"http://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi".to_vec()
    );
    // An empty PROTOCOL is the scheme (`GetProtocol`'s `HasEntry` counts it); an empty browser URL
    // is NCBI's (the caller tests whether `Get` gives an empty string). NCBI BLAST+ 2.17.0,
    // `./.ncbirc` `[BLASTFMTUTIL]` `PROTOCOL=`,
    // outfmt 18 of a taxid whose name holds `<@taxBrowserURL@>` (line RG, review of T4a0 `pe`):
    // `Url //www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi rid 0 ...`.
    let read = read_registry(
        b"[BLASTFMTUTIL]\nPROTOCOL=\n[TAX_BROWSER]\nBLASTFMTUTIL=\n",
        Layer::SystemWide,
    )
    .unwrap();
    assert_eq!(
        tax_browser_url(Some(&read)),
        b"//www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi".to_vec()
    );
    let read = read_registry(
        b"[TAX_BROWSER]\nBLASTFMTUTIL=<@protocol@>//x/<@rid@>\n",
        Layer::SystemWide,
    )
    .unwrap();
    assert_eq!(tax_browser_url(Some(&read)), b"https://x/<@rid@>".to_vec());
}

/// A taxonomy database of `rows` (taxid, record), as `make_taxdb.py` writes it.
fn crate_test_taxdb(rows: &[(i32, &[u8])]) -> (Vec<u8>, Vec<u8>) {
    let mut index = Vec::new();
    index.extend(0x8739u32.to_be_bytes());
    index.extend((rows.len() as u32).to_be_bytes());
    index.extend([0u8; 16]);
    let mut data = Vec::new();
    for (taxid, record) in rows {
        index.extend((*taxid as u32).to_be_bytes());
        index.extend((data.len() as u32).to_be_bytes());
        data.extend(*record);
    }
    (index, data)
}

/// A query whose batch NCBI did not search (no valid context) has a null Seq-align-set, which
/// NCBI's report dereferences after the query's `Query=` block (NCBI BLAST+ 2.17.0, line RG T2
/// fix 5's `T/t2/fix5/probe_d2.sh`: `Length=60` and then NCBI's null pointer exception, exit
/// status 255, in all five programs): the report writes up to there and refuses, while a searched
/// query without hits gets its headers.
#[test]
fn a_query_that_ncbi_did_not_search_is_refused_after_its_query_block() {
    let subjects = Subjects(vec![vec![line("AAA00001", "a_title", 9606)]]);
    let queries = [
        TaxQuery {
            title: b"q1",
            title_rank: crate::seqid::rank::PrintedRank::none(),
            length: 250,
            hsps: Some(Vec::new()),
        },
        TaxQuery {
            title: b"xn all N",
            title_rank: crate::seqid::rank::PrintedRank::none(),
            length: 60,
            hsps: None,
        },
    ];
    let report = TaxReport::new(&queries, &subjects, lookups(None), false).unwrap();
    let mut out = Vec::new();
    for q_idx in 0..2 {
        let mut sink = OutputSink::Writer(&mut out);
        let written = report.write_query(
            q_idx,
            &mut crate::cli::NcbiOstream::sink(&mut sink).unwrap(),
            &mut io::sink(),
            None,
            None,
            (queries[q_idx].title, queries[q_idx].title_rank),
            queries[q_idx].length,
        );
        let text = String::from_utf8_lossy(&out).into_owned();
        match q_idx {
            0 => {
                written.unwrap();
                assert!(text.contains("Organism Report"), "{text}");
            }
            _ => {
                let error = written.unwrap_err();
                assert!(error.is::<TaxReportRefusal>(), "{error}");
                assert!(
                    error
                        .to_string()
                        .ends_with("this is not supported by LOSAT's BLASTP"),
                    "{error}"
                );
                let caption = format!("\n{}Tax BLAST report{}\n", " ".repeat(42), " ".repeat(42));
                assert!(
                    text.ends_with(&format!("{caption}\nQuery= xn all N\n\nLength=60\n")),
                    "{text}"
                );
            }
        }
    }
}

/// psiblast `-phi_pattern` with a matrix and gap costs without PHI-BLAST's statistics: NCBI
/// searches no query and its report stops with the same null pointer exception (NCBI BLAST+
/// 2.17.0, `PS/tmp/rev8b/ncbi/n.b90.18`); LOSAT's refusal names NCBI's message (PS8b fix round 1).
#[test]
fn the_refusal_of_an_unsearched_phi_query_names_ncbis_message() {
    let subjects = Subjects(vec![vec![line("AAA00001", "a_title", 9606)]]);
    let queries = [TaxQuery {
        title: b"q1",
        title_rank: crate::seqid::rank::PrintedRank::none(),
        length: 250,
        hsps: None,
    }];
    let report = TaxReport::new(&queries, &subjects, lookups(None), false)
        .unwrap()
        .with_unsearched_cause("Matrix BLOSUM90 not allowed in PHI-BLAST\n");
    let mut out = Vec::new();
    let mut sink = OutputSink::Writer(&mut out);
    let error = report
        .write_query(
            0,
            &mut crate::cli::NcbiOstream::sink(&mut sink).unwrap(),
            &mut io::sink(),
            None,
            None,
            (queries[0].title, queries[0].title_rank),
            queries[0].length,
        )
        .unwrap_err();
    assert!(error.is::<TaxReportRefusal>(), "{error}");
    assert!(
        error.to_string().starts_with(
            "the organism report (outfmt 18) of a query that is not searched (-phi_pattern: \"Matrix BLOSUM90 not allowed in PHI-BLAST\"), where NCBI BLAST+ stops with a null pointer exception"
        ),
        "{error}"
    );
}

/// `Subjects` whose loads throw for the subjects `thrown` (a batch whose prefetch is off).
struct ThrowingSubjects(Subjects, Vec<usize>);

impl TaxSubjects for ThrowingSubjects {
    fn deflines(&self, subject: usize) -> &[TaxDefline] {
        self.0.deflines(subject)
    }

    fn refused(&self, subject: usize, reason: &str) -> anyhow::Error {
        self.0.refused(subject, reason)
    }

    fn throws(&self, subject: usize) -> bool {
        self.1.contains(&subject)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:995-1023 (`x_InitTaxInfoMap`: the `catch` of each HSP's load, `continue`)
// where the load of a subject throws (`DB contains no accession info.`, a batch whose prefetch is
// off; review 2 of line DBID pfoff-2, M2, probe `bp.fmt.U2.18`): the report leaves out each HSP of
// that subject before any read or lookup, and the subject is not the previous id, so the report
// goes on as if the HSPs were not there.
#[test]
fn the_hsps_of_a_subject_whose_load_throws_are_left_out() {
    let subjects = ThrowingSubjects(
        Subjects(vec![
            vec![line("NP_000001", "thrown subject", 9606)],
            vec![line("XP_000002", "found subject", 10090)],
        ]),
        vec![0],
    );
    let hsps = [
        hsp(0, 1e-50, 150.0),
        hsp(1, 1e-40, 120.0),
        hsp(0, 1e-30, 90.0),
        hsp(1, 1e-20, 60.0),
    ];
    let names = names(Some("of18"));
    let (steps, _) = report_of(&hsps, &subjects, &mut lookups(names.as_ref()), false).unwrap();
    // 0's HSPs read and look nothing up and leave the previous id (1) as it was, so 1's second
    // HSP is skipped as the previous id's.
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 1,
                title_again: true
            },
            Step::LookUp(10090)
        ]
    );
}

/// The HTML organism report (`-html`) of `subjects`' `hsps` read through `lookups`.
fn report_html(subjects: &Subjects, hsps: &[TaxHsp], mut lookups: TaxLookups) -> Vec<u8> {
    let (_, text) = report_of(hsps, subjects, &mut lookups, true).unwrap();
    let mut out = Vec::new();
    text.insert_into(
        &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut out)).unwrap(),
    )
    .unwrap();
    out
}

/// The subjects and HSPs of query q1 of NCBI's probe `bp.di.f18.tax.h` (line RG T4,
/// `T/t4/out/bp.di.f18.tax.h.out`), in report order.
fn t4_query_one() -> (Subjects, Vec<TaxHsp>) {
    let subjects = Subjects(vec![
        vec![line("XP_000101", "subject one two HSPs", 9606)],
        vec![line(
            "s3_local_identifier",
            "subject three with a title that is longer than the description column",
            9606,
        )],
        vec![line(
            "XP_000111",
            "subject eleven strong then planted weak HSP",
            9606,
        )],
        vec![line("P99902", "subject two", 10090)],
        vec![line("tag_s8", "subject eight", 10090)],
        vec![line("AAB00104", "subject four", 562)],
        vec![line(
            "XP_000105",
            "subject five <@score@> s <@evalue@> e <@acc_hd@> a <@descr_text@> d <@taxid@> t",
            32630,
        )],
        vec![line("BAA00110", "subject ten", 12908)],
    ]);
    let hsps = vec![
        hsp(0, 5e-109, 313.2),
        hsp(1, 4e-87, 247.3),
        hsp(2, 1e-71, 211.1),
        hsp(3, 4e-53, 159.1),
        hsp(4, 1e-48, 147.5),
        hsp(5, 3e-45, 138.3),
        hsp(6, 9e-43, 131.7),
        hsp(7, 2e-28, 94.04),
    ];
    (subjects, hsps)
}

#[test]
fn the_html_report_is_ncbis_table_with_open_links_and_hidden_inputs() {
    // NCBI BLAST+ 2.17.0 `blastp -outfmt 18 -html` (probe `bp.di.f18.tax.h`, query q1): the
    // header's `<a>` stays open, the description is the title's first 60 bytes with the later
    // replacements filled in it, the inputs follow `</table>`, and there is no newline.
    let names = names(Some("of18"));
    let (subjects, hsps) = t4_query_one();
    assert_eq!(
        String::from_utf8(report_html(&subjects, &hsps, lookups(names.as_ref()))).unwrap(),
        [
            "<table><caption><h2>Organism Report</h2></caption>",
            "<tr><th>Accession</th><th>Descr</th><th>Score</th><th>E-value</th></tr>",
            "<tr><th colspan=\"4\"><a href=\"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=9606\" name=\"9606\" title=\"Show taxonomy info for Homo sapiens (taxid 9606)\" target=\"lnktx0\">Homo sapiens (human) [primates]</th></tr>",
            "<tr><td><a title=\"Show report for XP_000101\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/XP_000101?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">XP_000101</a></td><td>subject one two HSPs</td><td>313</td><td>5e-109</td></tr>",
            "<tr><td><a title=\"Show report for s3_local_identifier\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/s3_local_identifier?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">s3_local_identifier</a></td><td>subject three with a title that is longer than the descripti</td><td>247</td><td>4e-87</td></tr>",
            "<tr><td><a title=\"Show report for XP_000111\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/XP_000111?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">XP_000111</a></td><td>subject eleven strong then planted weak HSP</td><td>211</td><td>1e-71</td></tr>",
            "<tr><th colspan=\"4\"><a href=\"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=10090\" name=\"10090\" title=\"Show taxonomy info for Mus musculus (taxid 10090)\" target=\"lnktx0\">Mus musculus (house mouse) [rodents]</th></tr>",
            "<tr><td><a title=\"Show report for P99902\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/P99902?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">P99902</a></td><td>subject two</td><td>159</td><td>4e-53</td></tr>",
            "<tr><td><a title=\"Show report for tag_s8\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/tag_s8?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">tag_s8</a></td><td>subject eight</td><td>147</td><td>1e-48</td></tr>",
            "<tr><th colspan=\"4\"><a href=\"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=562\" name=\"562\" title=\"Show taxonomy info for Escherichia coli (taxid 562)\" target=\"lnktx0\">Escherichia coli () [enterobacteria]</th></tr>",
            "<tr><td><a title=\"Show report for AAB00104\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/AAB00104?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">AAB00104</a></td><td>subject four</td><td>138</td><td>3e-45</td></tr>",
            "<tr><th colspan=\"4\"><a href=\"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=32630\" name=\"32630\" title=\"Show taxonomy info for synthetic construct (taxid 32630)\" target=\"lnktx0\">synthetic construct () [-]</th></tr>",
            "<tr><td><a title=\"Show report for XP_000105\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/XP_000105?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">XP_000105</a></td><td>subject five 131 s 9e-43 e <@acc_hd@> a <@descr_t</td><td>131</td><td>9e-43</td></tr>",
            "<tr><th colspan=\"4\"><a href=\"https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=12908\" name=\"12908\" title=\"Show taxonomy info for unclassified sequences (taxid 12908)\" target=\"lnktx0\">unclassified sequences () [unclassified]</th></tr>",
            "<tr><td><a title=\"Show report for BAA00110\" target=\"lnktx0\" href=\"https://www.ncbi.nlm.nih.gov/protein/BAA00110?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">BAA00110</a></td><td>subject ten</td><td>94.0</td><td>2e-28</td></tr></table>",
            "<input type=\"hidden\" id=\"txForSeq_9606\" value=\"XP_000101, s3_local_identifier, XP_000111\" />",
            "<input type=\"hidden\" id=\"txForSeq_10090\" value=\"P99902, tag_s8\" />",
            "<input type=\"hidden\" id=\"txForSeq_562\" value=\"AAB00104\" />",
            "<input type=\"hidden\" id=\"txForSeq_32630\" value=\"XP_000105\" />",
            "<input type=\"hidden\" id=\"txForSeq_12908\" value=\"BAA00110\" />",
        ]
        .concat()
    );
    // Query pq2 of the same probe: no hits, the table's header row only.
    assert_eq!(
        report_html(&Subjects(Vec::new()), &[], lookups(names.as_ref())),
        b"<table><caption><h2>Organism Report</h2></caption><tr><th>Accession</th><th>Descr</th><th>Score</th><th>E-value</th></tr></table>".to_vec()
    );
}

#[test]
fn the_html_report_takes_the_scheme_and_the_browser_of_ncbirc() {
    // Probes `bp.di.f18.rc_p_http.h`, `rc_p_empty.h` and `rc_taxbr.h` (each `./.ncbirc` in
    // `T/t4/rc/<case>`): the first organism header and the first row.
    use crate::blastinput::ncbi_registry::{read_registry, Layer};
    let names = names(Some("of18"));
    let (subjects, hsps) = t4_query_one();
    let first = |ncbirc: &[u8]| {
        let read = read_registry(ncbirc, Layer::SystemWide).unwrap();
        let lookups =
            TaxLookups::with_registry(names.as_ref(), "BLASTP", Some("blastp"), Some(&read));
        let out = report_html(&subjects, &hsps[..1], lookups);
        let at = find(&out, b"<tr><th colspan", 0).unwrap();
        String::from_utf8(out[at..find(&out, b"</td><td>subject", at).unwrap()].to_vec()).unwrap()
    };
    let expected = |browser: &str, scheme: &str| {
        format!(
            "<tr><th colspan=\"4\"><a href=\"{browser}?id=9606\" name=\"9606\" title=\"Show taxonomy info for Homo sapiens (taxid 9606)\" target=\"lnktx0\">Homo sapiens (human) [primates]</th></tr><tr><td><a title=\"Show report for XP_000101\" target=\"lnktx0\" href=\"{scheme}//www.ncbi.nlm.nih.gov/protein/XP_000101?report=fwwwtax&amp;log$=taxrep&amp;RID=0\">XP_000101</a>"
        )
    };
    let ncbi = "//www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi";
    assert_eq!(
        first(b"[BLASTFMTUTIL]\nPROTOCOL=http:\n"),
        expected(&format!("http:{ncbi}"), "http:")
    );
    assert_eq!(first(b"[BLASTFMTUTIL]\nPROTOCOL=\n"), expected(ncbi, ""));
    assert_eq!(
        first(b"[TAX_BROWSER]\nBLASTFMTUTIL=<@protocol@>//tax.example/browse\n"),
        expected("https://tax.example/browse", "https:")
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
/// A file of the taxonomy database that does not open (`taxdb.btd` of mode 000) throws at every
/// lookup, which the organism report's `catch` takes as a taxid not found: no row, every HSP
/// widens the columns, and no error (NCBI BLAST+ 2.17.0 writes the same report as with a taxid
/// that is not found: review 1 of line WQA D18b, L1, `-subject -outfmt 18`).
#[cfg(unix)]
#[test]
fn a_taxonomy_file_that_does_not_open_leaves_every_hsp_out() {
    use std::os::unix::fs::PermissionsExt;
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_tax_report_unopened_{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for name in ["taxdb.bti", "taxdb.btd"] {
        std::fs::copy(fixture("of18").join(name), dir.join(name)).unwrap();
    }
    let btd = dir.join("taxdb.btd");
    std::fs::set_permissions(&btd, std::fs::Permissions::from_mode(0o000)).unwrap();
    let superuser = std::fs::File::open(&btd).is_ok();
    let subjects = Subjects(vec![vec![line("XP_000206", "md2 ok first", 9606)]]);
    let names = names_in(&dir);
    let result = report_of(
        &[hsp(0, 1e-86, 243.4), hsp(0, 9.6, 11.9)],
        &subjects,
        &mut lookups(Some(&names)),
        false,
    );
    std::fs::set_permissions(&btd, std::fs::Permissions::from_mode(0o644)).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    if superuser {
        // A user that reads every file.
        return;
    }
    let (steps, text) = result.expect("the report's catch takes the throw");
    let mut out = Vec::new();
    text.insert_into(
        &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut out)).unwrap(),
    )
    .unwrap();
    let (none, _) = report(&subjects, &[hsp(0, 1e-86, 243.4), hsp(0, 9.6, 11.9)], None);
    assert_eq!(
        String::from_utf8_lossy(&out),
        String::from_utf8_lossy(&none)
    );
    assert_eq!(looked_up(&steps), [9606, 9606]);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:995-1023
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1130-1155
/// Where a file of the taxonomy database does not open, NCBI's load of a database sequence that
/// looks a positive taxid up throws at each HSP, with the batch's prefetch on or off: the report
/// leaves such a subject's HSPs out before it widens the columns (outfmt 18 with `-db` and
/// `taxdb.btd` of mode 000 gives the header of zero widths, `Accession...`; review 1 of line WQA
/// D18b, probe 12 `btd.bx.18`). A sequence without a positive taxid is loaded, and its lookup
/// throws after it widens them.
#[test]
fn loads_that_throw_at_a_positive_taxid_leave_its_subjects_out() {
    let source = crate::report::defline::SourceTaxname::Unnamed;
    let queries = [TaxQuery {
        title: b"q",
        title_rank: crate::seqid::rank::PrintedRank::none(),
        length: 10,
        hsps: Some(vec![hsp(0, 1e-50, 150.0), hsp(1, 1e-40, 120.0)]),
    }];
    let plain = |subject: usize| TaxPlain::Stored {
        oid: crate::seqdb::Oid::of_unrestricted(subject as u32),
        title: b"title",
        source: &source,
        taxid: [9606, 0][subject],
    };
    let table = |throws: bool| {
        SubjectTable::new(&queries, &[], plain, true, None, "BLASTP").with_loads_that_throw(throws)
    };
    let hsps = queries[0].hsps.as_deref().unwrap();
    let (steps, _) = report_of(hsps, &table(true), &mut lookups(None), false).unwrap();
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 1,
                title_again: true
            },
            Step::LookUp(0)
        ]
    );
    let (steps, _) = report_of(hsps, &table(false), &mut lookups(None), false).unwrap();
    assert_eq!(
        steps,
        [
            Step::Read {
                subject: 0,
                title_again: true
            },
            Step::LookUp(9606),
            Step::Read {
                subject: 1,
                title_again: true
            },
            Step::LookUp(0)
        ]
    );
}

/// The posts of one read of a title (`TitleDecodes` holds posts, whose texts are made where they
/// are written), one for each of `names`, which each text names, and those texts.
fn title_posts(names: &[&str]) -> (crate::report::serial::encoder::ReplacedPosts, String) {
    use crate::report::serial::encoder::{ReplacedChar, ReplacedPosts, StreamPosition};
    let posts = ReplacedPosts::new(
        "blastp",
        names
            .iter()
            .map(|name| ReplacedChar {
                trace: name.to_string(),
                byte: 1,
                position: StreamPosition::Byte(0),
                string: std::sync::Arc::from(&[][..]),
                fixed: 0,
            })
            .collect(),
    );
    let text = String::from_utf8(posts.text()).unwrap();
    (posts, text)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:944-947
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1031-1034
// blast_formatter's walk ranks each line's ids before the line's row. Where that read is the run's
// first of an unreadable value, NCBI posts it and its `catch` drops the rest of the subject, which
// is not the previous id: its next HSP reads it again, so the rows before the failed read come
// twice (as at a title that throws). A failed read at or before the first shown line also drops
// that line's read again (`GetDisplayIds`), and the lines after the last shown one read too
// (`rank_after`). The `Query=` block reads first: where it reads, no walk fails.
#[test]
fn a_walks_failed_rank_read_drops_the_rest_of_its_subject_and_posts_it() {
    use crate::seqid::rank::{enter, GiRank, RunRank};
    use crate::seqid::ParsedSeqId;
    struct After(Subjects, Vec<PrintedRank>);
    impl TaxSubjects for After {
        fn deflines(&self, subject: usize) -> &[TaxDefline] {
            self.0.deflines(subject)
        }
        fn refused(&self, subject: usize, reason: &str) -> anyhow::Error {
            self.0.refused(subject, reason)
        }
        fn rank_after(&self, subject: usize) -> PrintedRank {
            self.1[subject]
        }
    }
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Default,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let gi = [ParsedSeqId::Gi(12)];
    let reads = PrintedRank::of(&gi);
    let ranked = |label: &str, title: &str| TaxDefline {
        rank: reads,
        ..line(label, title, 9606)
    };
    // Subject 0: a line without a gi, then a gi line; subject 1: a gi line first; subject 2: one
    // line, the walk's gi line after it hidden by the positive list.
    let subjects = After(
        Subjects(vec![
            vec![line("A1", "a", 9606), ranked("A2", "b")],
            vec![ranked("B1", "c")],
            vec![line("C1", "d", 9606)],
        ]),
        vec![PrintedRank::none(), PrintedRank::none(), reads],
    );
    let names = names(Some("of18"));
    let walk = |hsps: &[TaxHsp]| {
        let _run = enter(RunRank::new(prefer));
        let (steps, ending) = organism_report(
            hsps,
            &[],
            &subjects,
            &mut lookups(names.as_ref()),
            false,
            &mut FirstRankRead::of_run(),
        )
        .unwrap();
        let Ending::Report(text) = ending else {
            panic!("a report");
        };
        let mut out = Vec::new();
        text.insert_into(
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut out)).unwrap(),
        )
        .unwrap();
        (String::from_utf8(out).unwrap(), steps)
    };
    let rows = |out: &str, label: &str| {
        out.lines()
            .filter(|row| row.split_whitespace().next() == Some(label))
            .count()
    };
    // Subject 0's second line fails: A1 comes at both HSPs, A2 at the second alone.
    let (out, steps) = walk(&[hsp(0, 1e-5, 50.0), hsp(0, 1e-4, 40.0)]);
    let read = |subject, title_again| Step::Read {
        subject,
        title_again,
    };
    assert_eq!(
        steps,
        [
            read(0, true),
            Step::LookUp(9606),
            Step::FailedRank(reads),
            read(0, true)
        ]
    );
    assert_eq!((rows(&out, "A1"), rows(&out, "A2")), (2, 1), "{out}");
    // Subject 1's first line fails: no read again of its lines and no row; subject 0 then reads
    // with the rank that every read after the failed one gives.
    let (out, steps) = walk(&[hsp(1, 1e-5, 50.0), hsp(0, 1e-4, 40.0)]);
    assert_eq!(
        steps,
        [
            read(1, false),
            Step::FailedRank(reads),
            read(0, true),
            Step::LookUp(9606)
        ]
    );
    assert_eq!(
        (rows(&out, "B1"), rows(&out, "A1"), rows(&out, "A2")),
        (0, 1, 1),
        "{out}"
    );
    // Subject 2's hidden line after its row fails: C1 comes at both HSPs.
    let (out, steps) = walk(&[hsp(2, 1e-5, 50.0), hsp(2, 1e-4, 40.0)]);
    assert_eq!(
        steps,
        [
            read(2, true),
            Step::LookUp(9606),
            Step::FailedRank(reads),
            read(2, true)
        ]
    );
    assert_eq!(rows(&out, "C1"), 2, "{out}");

    // The whole report: the failed read posts after the report written so far, and a query whose
    // `Query=` block reads first fails no walk.
    let queries = |title_rank| {
        [TaxQuery {
            title: b"q",
            title_rank,
            length: 250,
            hsps: Some(vec![hsp(1, 1e-5, 50.0)]),
        }]
    };
    let written = |title_rank| {
        let _run = enter(RunRank::new(prefer));
        let queries = queries(title_rank);
        let report = TaxReport::new(&queries, &subjects, lookups(names.as_ref()), false).unwrap();
        let merged = Merged::default();
        let result = report.write_query(
            0,
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut merged.clone()))
                .unwrap(),
            &mut merged.clone(),
            None,
            None,
            (b"q", title_rank),
            250,
        );
        let merged = String::from_utf8(std::mem::take(&mut *merged.0.lock().unwrap())).unwrap();
        (result, merged)
    };
    let (result, merged) = written(PrintedRank::none());
    result.unwrap();
    let post = format!("Error: {}\n", crate::seqid::rank::RankError(param).post());
    let start = merged.find("Length=250\n").unwrap() + "Length=250\n".len();
    assert!(merged[start..].starts_with(&post), "{merged}");
    assert_eq!(rows(&merged, "B1"), 0, "{merged}");
    // The `Query=` block's read fails and ends the run there, before the report.
    let (result, merged) = written(reads);
    let error = result.unwrap_err();
    let error = error.downcast_ref::<io::Error>().expect("the block's read");
    assert_eq!(
        crate::seqid::rank::RankError::of_io_error(error),
        Some(&crate::seqid::rank::RankError(param))
    );
    assert!(!merged.contains("Error reading"), "{merged}");
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3393-3413
// NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
// With both variables unreadable, NCBI's first read of `PreferAccessionOverGi` fails, and its next
// read gives that parameter's default and reads `AvoidGi`, which fails too: the run's first two
// reads fail (NCBI BLAST+ 2.17.0 blast_formatter -outfmt 18 posts both, row sre_dj_18). The walk
// counts them: a subject whose gi line fails is read again at its next HSP, whose read fails
// again, and its third HSP reads with the run's settled rank and gives the row.
#[test]
fn both_unreadable_variables_fail_two_walk_reads_and_post_both() {
    use crate::seqid::rank::{enter, failures_left, GiRank, RankError, RunRank};
    use crate::seqid::ParsedSeqId;
    let junk = || crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let avoid = GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", junk(), GiRank::Default);
    let both = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk(),
        avoid,
    );
    let (GiRank::Unreadable(prefer_param), GiRank::Unreadable(avoid_param)) = (both, avoid) else {
        panic!("unreadable ranks");
    };
    let gi = [ParsedSeqId::Gi(12)];
    let reads = PrintedRank::of(&gi);
    let subjects = Subjects(vec![vec![TaxDefline {
        rank: reads,
        ..line("B1", "c", 9606)
    }]]);
    let names = names(Some("of18"));
    let hsps = [hsp(0, 1e-5, 50.0), hsp(0, 1e-4, 40.0), hsp(0, 1e-3, 30.0)];
    {
        let _run = enter(RunRank::new(both));
        assert_eq!(failures_left(), 2);
        let mut first_read = FirstRankRead::of_run();
        let (steps, _) = organism_report(
            &hsps,
            &[],
            &subjects,
            &mut lookups(names.as_ref()),
            false,
            &mut first_read,
        )
        .unwrap();
        let read = |title_again| Step::Read {
            subject: 0,
            title_again,
        };
        assert_eq!(
            steps,
            [
                read(false),
                Step::FailedRank(reads),
                read(false),
                Step::FailedRank(reads),
                read(true),
                Step::LookUp(9606)
            ]
        );
        assert!(!first_read.pending());
        // Making the report reads nothing of the run.
        assert_eq!(failures_left(), 2);
    }
    // One unreadable variable: one failed read, the second HSP gives the row, the third is the
    // previous id's.
    {
        let _run = enter(RunRank::new(avoid));
        assert_eq!(failures_left(), 1);
        let (steps, _) = organism_report(
            &hsps,
            &[],
            &subjects,
            &mut lookups(names.as_ref()),
            false,
            &mut FirstRankRead::of_run(),
        )
        .unwrap();
        assert_eq!(
            steps,
            [
                Step::Read {
                    subject: 0,
                    title_again: false
                },
                Step::FailedRank(reads),
                Step::Read {
                    subject: 0,
                    title_again: true
                },
                Step::LookUp(9606)
            ]
        );
    }
    // The written report posts both reads, `PreferAccessionOverGi` first, and its row once.
    let _run = enter(RunRank::new(both));
    let queries = [TaxQuery {
        title: b"q",
        title_rank: PrintedRank::none(),
        length: 250,
        hsps: Some(hsps.to_vec()),
    }];
    let report = TaxReport::new(&queries, &subjects, lookups(names.as_ref()), false).unwrap();
    let merged = Merged::default();
    report
        .write_query(
            0,
            &mut crate::cli::NcbiOstream::sink(&mut OutputSink::Writer(&mut merged.clone()))
                .unwrap(),
            &mut merged.clone(),
            None,
            None,
            (b"q", PrintedRank::none()),
            250,
        )
        .unwrap();
    let merged = String::from_utf8(std::mem::take(&mut *merged.0.lock().unwrap())).unwrap();
    let posts = format!(
        "Error: {}\nError: {}\n",
        RankError(prefer_param).post(),
        RankError(avoid_param).post()
    );
    let start = merged.find("Length=250\n").unwrap() + "Length=250\n".len();
    assert!(merged[start..].starts_with(&posts), "{merged}");
    assert_eq!(
        merged
            .lines()
            .filter(|row| row.split_whitespace().next() == Some("B1"))
            .count(),
        1,
        "{merged}"
    );
    assert_eq!(failures_left(), 0);
}

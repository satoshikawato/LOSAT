//! The operations that id-scope-plan-20261229/proto/p1/dump.py wrote, played on [`Scopes`].
//! A line: C id program format | X loader id answer | D loader oid length damage lines | S scope loaders subjects |
//! U, Q scope number length serial lines | N scope | R scope id answer | P scope id answer length | K scope ids outcome answers |
//! Y scope serial warnings | Z scope | T id type | H id. An answer: - | !kind | ?rule | origin:number:length:chosen:shown:serial.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::sync::Arc;
use std::time::Instant;

use super::{Answer, BioseqId, Index, Origin, Record, Records, Scopes, Throw, ThrowKind};
use crate::seqid::defline_set::{BlastDefline, DeflineSet};
use crate::seqid::model::{
    Dbtag, GiimportId, IdPat, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId, PdbSeqId, TextseqId,
};

fn unquote(text: &str) -> Vec<u8> {
    let (mut out, mut bytes) = (Vec::new(), text.bytes());
    while let Some(byte) = bytes.next() {
        match (byte, byte == b'%' && text.len() > 1) {
            (_, true) => {
                let hex = [bytes.next().unwrap(), bytes.next().unwrap()];
                out.push(u8::from_str_radix(std::str::from_utf8(&hex).unwrap(), 16).unwrap());
            }
            (b'%', _) => {}
            (byte, _) => out.push(byte),
        }
    }
    out
}

fn tag(text: &[u8]) -> ObjectId {
    let number = std::str::from_utf8(text)
        .ok()
        .and_then(|text| text.parse::<i32>().ok());
    match number.filter(|number| *number >= 0 && number.to_string().as_bytes() == text) {
        Some(number) => ObjectId::Id(number),
        None => ObjectId::Str(text.to_vec()),
    }
}

fn id(text: &str) -> ParsedSeqId {
    let parts: Vec<Option<Vec<u8>>> = text
        .split('~')
        .skip(1)
        .map(|part| (part != "-").then(|| unquote(part)))
        .collect();
    let number = |part: &Option<Vec<u8>>| {
        part.as_ref()
            .map(|text| std::str::from_utf8(text).unwrap().parse::<i32>().unwrap())
    };
    let own = || TextseqId {
        accession: parts[0].clone(),
        version: number(&parts[1]),
        name: parts[2].clone(),
        release: parts[3].clone(),
    };
    let whole = || parts[0].clone().unwrap_or_default();
    match text.split('~').next().unwrap() {
        "pdb" => {
            let (mol, chain_id) = (whole(), parts[1].clone());
            let chain = number(&parts[2]).or(match chain_id.as_deref() {
                Some([letter]) => Some(i32::from(*letter)),
                _ => None,
            });
            ParsedSeqId::Pdb(PdbSeqId {
                mol,
                chain,
                rel: None,
                chain_id,
            })
        }
        "gi" => ParsedSeqId::Gi(std::str::from_utf8(&whole()).unwrap().parse().unwrap()),
        "lcl" => ParsedSeqId::Local(tag(&whole())),
        "gnl" => {
            let whole = whole();
            let at = whole
                .iter()
                .position(|&byte| byte == b'|')
                .unwrap_or(whole.len());
            ParsedSeqId::General(Dbtag {
                db: whole[..at].to_vec(),
                tag: tag(whole.get(at + 1..).unwrap_or_default()),
            })
        }
        "gb" => ParsedSeqId::Genbank(own()),
        "emb" => ParsedSeqId::Embl(own()),
        "dbj" => ParsedSeqId::Ddbj(own()),
        "ref" => ParsedSeqId::Other(own()),
        "pir" => ParsedSeqId::Pir(own()),
        "prf" => ParsedSeqId::Prf(own()),
        "tpg" => ParsedSeqId::Tpg(own()),
        "tpe" => ParsedSeqId::Tpe(own()),
        "tpd" => ParsedSeqId::Tpd(own()),
        "gpp" => ParsedSeqId::Gpipe(own()),
        "nat" => ParsedSeqId::NamedAnnotTrack(own()),
        "sp" | "tr" => ParsedSeqId::Swissprot(own()),
        "bbm" => ParsedSeqId::Gibbmt(number(&parts[0]).unwrap()),
        "gim" => ParsedSeqId::Giim(GiimportId {
            id: number(&parts[0]).unwrap(),
            db: None,
            release: None,
        }),
        // country|number|sequence
        "pat" => {
            let whole = String::from_utf8(whole()).unwrap();
            let own: Vec<&str> = whole.split('|').collect();
            ParsedSeqId::Patent(PatentSeqId {
                seqid: own[2].parse().unwrap(),
                cit: IdPat {
                    country: own[0].into(),
                    id: PatentNumber::Number(own[1].into()),
                    doc_type: None,
                },
            })
        }
        other => panic!("no id type {other}"),
    }
}

fn record(length: &str, lines: &str) -> Record {
    let line = |ids: &str| BlastDefline {
        ids: ids
            .split(',')
            .filter(|text| !text.is_empty())
            .map(id)
            .collect(),
        ..BlastDefline::default()
    };
    let deflines = lines.split(';').map(line).collect();
    Record {
        lines: Arc::new(DeflineSet {
            deflines,
            ..DeflineSet::default()
        }),
        length: length.parse().unwrap(),
    }
}

fn throw(text: &str) -> Throw {
    let kind = if text == "!serial" {
        ThrowKind::Serial
    } else {
        ThrowKind::Database
    };
    Throw {
        kind,
        text: text.into(),
    }
}

#[derive(Default)]
struct Case {
    index: HashMap<(u8, ParsedSeqId), String>,
    records: HashMap<(u8, u32), (Record, String)>,
}

impl Index for Case {
    fn oid(&self, loader: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        match self.index.get(&(loader, id.clone())).map(String::as_str) {
            Some("-") => Ok(None),
            Some(text) if text.starts_with('!') => Err(throw(text)),
            Some(oid) => Ok(Some(oid.parse().unwrap())),
            None => Err(Throw {
                kind: ThrowKind::Serial,
                text: format!("not asked by the model: {id:?}").into(),
            }),
        }
    }
}

impl Records for Case {
    fn length(&self, loader: u8, oid: u32) -> u32 {
        self.records[&(loader, oid)].0.length
    }
    fn record(&self, loader: u8, oid: u32) -> Result<Record, Throw> {
        let (record, damage) = &self.records[&(loader, oid)];
        if damage == "header%20cut" {
            Err(throw("!serial"))
        } else {
            Ok(record.clone())
        }
    }
    fn letters(&self, loader: u8, oid: u32) -> Result<(), Throw> {
        if self.records[&(loader, oid)].1 == "-" {
            Ok(())
        } else {
            Err(throw("!database"))
        }
    }
}

struct Play {
    state: Scopes,
    serials: HashMap<String, BioseqId>,
}

impl Play {
    /// The answer in the dump's words, with the serial of the dump's own answer where it is the
    /// same Bioseq.
    fn text(&mut self, answer: &Answer, asked: &ParsedSeqId, wanted: &str) -> String {
        let found = match answer {
            Answer::NotFound => return "-".into(),
            Answer::Throws(throw) if throw.text.starts_with("not asked") => {
                return throw.text.to_string()
            }
            Answer::Throws(throw) => {
                return format!(
                    "!{}",
                    if throw.kind == ThrowKind::Serial {
                        "serial"
                    } else {
                        "database"
                    }
                )
            }
            Answer::Undetermined(why) => return format!("?{why:?}"),
            Answer::Found(found) => found,
        };
        let origin = match found.origin {
            Origin::Query => "q".into(),
            Origin::Subject => "s".into(),
            Origin::Loader(loader) => format!("L{loader}"),
        };
        let Some(bioseq) = found.bioseq else {
            let shown = wanted.split(':').nth(4).unwrap_or("-");
            return format!("{origin}:{}:{}:0:{shown}:-", found.number, found.length);
        };
        let serial = wanted.rsplit(':').next().unwrap();
        let same = *self.serials.entry(serial.into()).or_insert(bioseq) == bioseq;
        let serial = if same {
            serial.into()
        } else {
            format!("bioseq {bioseq}")
        };
        format!(
            "{origin}:{}:{}:{}:{}:{serial}",
            found.number,
            found.length,
            found.line,
            self.state.line_shown(bioseq, asked)
        )
    }
}

/// Whether the two texts are one answer: a rule of the model stands for a [`super::Reason`].
fn same(wanted: &str, got: &str) -> bool {
    wanted == got
        || wanted.starts_with("?1.15") && got == "?HandleOrder"
        || wanted.starts_with("?5.9") && got == "?LoadOrder"
}

#[test]
#[ignore = "needs the file of dump.py in LOSAT_SCOPE_REPLAY"]
fn replays_the_model() {
    let text = format!(
        "\n{}",
        std::fs::read_to_string(std::env::var("LOSAT_SCOPE_REPLAY").unwrap()).unwrap()
    );
    // Per program: operations, equal ones, cases, cases with a difference.
    let mut sums: BTreeMap<String, [usize; 4]> = BTreeMap::new();
    let mut report = String::new();
    for case in text.split("\nC\t").skip(1) {
        let mut lines = case.lines();
        let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let sum = sums.entry(head[1].into()).or_default();
        sum[2] += 1;
        let mut db = Case::default();
        let mut play = Play {
            state: Scopes::default(),
            serials: HashMap::new(),
        };
        let mut loaders = 0;
        let mut subjects: Vec<Vec<&str>> = Vec::new();
        let mut differs = false;
        for (at, line) in lines.enumerate() {
            let f: Vec<&str> = line.split('\t').collect();
            if f[0] != "U" && !subjects.is_empty() {
                let records: Vec<Record> = subjects.iter().map(|f| record(f[3], f[5])).collect();
                let added = play
                    .state
                    .add_subjects(subjects[0][1].parse().unwrap(), 10, records);
                for (f, bioseq) in subjects.drain(..).zip(added) {
                    play.serials.insert(f[4].into(), bioseq);
                }
            }
            let scope = || f[1].parse::<usize>().unwrap();
            // (wanted, got) of each answer of the operation.
            let mut answers: Vec<(String, String)> = Vec::new();
            match f[0] {
                "X" => drop(
                    db.index
                        .insert((f[1].parse().unwrap(), id(f[2])), f[3].into()),
                ),
                "D" => {
                    let key = (f[1].parse().unwrap(), f[2].parse().unwrap());
                    let mut own = record(f[3], f[5]);
                    if f[4] == "header%20empty" {
                        own.lines = Arc::default();
                    }
                    db.records.insert(key, (own, f[4].into()));
                }
                "S" => {
                    let own: Vec<(i32, u8)> = f[2]
                        .split(',')
                        .filter_map(|part| part.split_once(':'))
                        .map(|(p, l)| (p.parse().unwrap(), l.parse().unwrap()))
                        .collect();
                    while own.iter().any(|&(_, loader)| loader >= loaders) {
                        loaders = play.state.add_loader() + 1;
                    }
                    assert_eq!(play.state.add_scope(&own), scope());
                }
                "U" => subjects.push(f),
                "N" => play.state.end_queries(scope()),
                "Q" => {
                    let bioseq =
                        play.state
                            .add_query(scope(), f[2].parse().unwrap(), record(f[3], f[5]));
                    play.serials.insert(f[4].into(), bioseq);
                }
                "R" | "P" => {
                    let asked = id(f[2]);
                    let got = match (f[0], f.get(4)) {
                        ("R", _) => play.state.resolve(&db, scope(), &asked),
                        (_, Some(&"1")) => play.state.peek_length(&db, scope(), &asked),
                        _ => play.state.peek(&db, scope(), &asked),
                    };
                    answers.push((f[3].into(), play.text(&got, &asked, f[3])));
                }
                "K" => {
                    let ids: Vec<ParsedSeqId> = f[2]
                        .split(',')
                        .filter(|text| !text.is_empty())
                        .map(id)
                        .collect();
                    let got = play
                        .state
                        .prefetch(&db, scope(), &ids.iter().collect::<Vec<_>>());
                    let outcome = got.map_or_else(
                        |throw| play.text(&Answer::Throws(throw), &ids[0], ""),
                        |()| "ok".into(),
                    );
                    if f[3].starts_with('?') {
                        let unsure =
                            ids.iter()
                                .find_map(|id| match play.state.resolved(scope(), id) {
                                    Some(answer @ Answer::Undetermined(_)) => {
                                        Some(play.text(&answer, id, ""))
                                    }
                                    _ => None,
                                });
                        answers.push((f[3].into(), unsure.unwrap_or(outcome)));
                    } else {
                        answers.push((f[3].into(), outcome));
                        for (asked, wanted) in ids.iter().zip(f[4].split(',')) {
                            let got = play.state.resolved(scope(), asked);
                            answers.push((
                                wanted.into(),
                                got.map_or("=".into(), |got| play.text(&got, asked, wanted)),
                            ));
                        }
                    }
                }
                "Y" => {
                    let bound = play.state.synonyms(scope(), play.serials[f[2]]);
                    let mut got: Vec<String> = bound
                        .iter()
                        .map(|bound| {
                            let own = bound.id.textseq().cloned().unwrap_or_default();
                            let upper = |part: Option<Vec<u8>>| {
                                String::from_utf8(part.unwrap_or_default().to_ascii_uppercase())
                                    .unwrap()
                            };
                            let version = own
                                .version
                                .map_or(String::new(), |version| format!(".{version}"));
                            format!("{}{version}|{}", upper(own.accession), upper(own.name))
                        })
                        .collect();
                    got.sort();
                    let mut wanted: Vec<String> = f[3]
                        .split(',')
                        .filter(|text| !text.is_empty())
                        .map(|text| String::from_utf8(unquote(text)).unwrap())
                        .collect();
                    wanted.sort();
                    answers.push((wanted.join(","), got.join(",")));
                }
                "Z" => play.state.reset(scope()),
                "T" => {
                    let kind = play.state.written(&id(f[1]));
                    let kind = match kind {
                        ParsedSeqId::Genbank(_) => "gb",
                        ParsedSeqId::Embl(_) => "emb",
                        ParsedSeqId::Ddbj(_) => "dbj",
                        _ => f[2],
                    };
                    answers.push((f[2].into(), kind.into()));
                }
                "H" => play.state.hold(&id(f[1])),
                other => panic!("{other}"),
            }
            if !answers.is_empty() {
                let equal = answers.iter().all(|(wanted, got)| same(wanted, got));
                sum[0] += 1;
                sum[1] += usize::from(equal);
                if !equal && !std::mem::replace(&mut differs, true) {
                    let (wanted, got) = answers
                        .iter()
                        .find(|(wanted, got)| !same(wanted, got))
                        .unwrap();
                    let line: String = line.chars().take(150).collect();
                    writeln!(
                        report,
                        "DIFF {} {} {} #{at} {line} | model {wanted} | rust {got}",
                        head[1], head[2], head[0]
                    )
                    .unwrap();
                }
            }
        }
        sum[3] += usize::from(differs);
    }
    print!("{report}");
    for (program, [operations, equal, cases, differ]) in sums {
        println!("SUM {program}: operations {operations} equal {equal} cases {cases} with a difference {differ}");
    }
}

/// Records of one line with one Seq-id, by OID; the index reads the OID from the accession.
struct Made {
    packed: bool,
}

impl Made {
    fn id(&self, oid: u32) -> ParsedSeqId {
        let accession = Some(format!("AB{oid:06}").into_bytes());
        match self.packed {
            true => ParsedSeqId::Genbank(TextseqId {
                accession,
                version: Some(1),
                ..TextseqId::default()
            }),
            false => {
                let name = Some(format!("N{oid}_HUMAN").into_bytes());
                ParsedSeqId::Swissprot(TextseqId {
                    accession,
                    name,
                    release: Some(b"reviewed".to_vec()),
                    version: Some(1),
                })
            }
        }
    }
}

impl Index for Made {
    fn oid(&self, _: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        let accession = id.textseq().and_then(|text| text.accession.as_deref());
        Ok(accession.and_then(|text| std::str::from_utf8(&text[2..]).ok()?.parse().ok()))
    }
}

impl Records for Made {
    fn length(&self, _: u8, _: u32) -> u32 {
        100
    }
    fn record(&self, _: u8, oid: u32) -> Result<Record, Throw> {
        let deflines = vec![BlastDefline {
            ids: vec![self.id(oid)],
            ..BlastDefline::default()
        }];
        Ok(Record {
            lines: Arc::new(DeflineSet {
                deflines,
                ..DeflineSet::default()
            }),
            length: 100,
        })
    }
    fn letters(&self, _: u8, _: u32) -> Result<(), Throw> {
        Ok(())
    }
}

#[test]
#[ignore = "a measurement"]
fn measures_an_operation() {
    for packed in [true, false] {
        let db = Made { packed };
        for (batches, hits) in [(100_000u32, 5u32), (100, 5_000)] {
            // The caller's own work: the ids and records that the traits make.
            let start = Instant::now();
            for oid in 0..batches * hits {
                std::hint::black_box((
                    db.id(oid % 900_000),
                    db.record(0, oid % 900_000).is_ok(),
                    db.record(0, oid % 900_000).is_ok(),
                ));
            }
            let caller = start.elapsed();
            let mut state = Scopes::default();
            let loader = state.add_loader();
            let scope = state.add_scope(&[(10, loader)]);
            let (mut operations, mut full) = (0u64, (0, 0));
            let start = Instant::now();
            for batch in 0..batches {
                let query = record("100", &format!("lcl~Query_{}~-~-~-", batch + 1));
                let own = query.lines.deflines[0].ids[0].clone();
                state.add_query(scope, batch, query);
                state.peek_length(&db, scope, &own);
                state.resolve(&db, scope, &own);
                let ids: Vec<ParsedSeqId> = (0..hits)
                    .map(|hit| db.id((batch * hits + hit) % 900_000))
                    .collect();
                state
                    .prefetch(&db, scope, &ids.iter().collect::<Vec<_>>())
                    .unwrap();
                state.resolve(&db, scope, &own);
                for id in &ids {
                    assert!(matches!(state.resolve(&db, scope, id), Answer::Found(_)));
                }
                if batch + 1 == batches {
                    full = state.bytes();
                    let start = Instant::now();
                    std::hint::black_box(state.clone());
                    println!(
                        "COPY packed {packed} hits {hits}: {:.1} us",
                        start.elapsed().as_secs_f64() * 1e6
                    );
                }
                state.reset(scope);
                operations += 5 + 2 * u64::from(hits);
            }
            let took = start.elapsed();
            let (bytes, handles) = state.bytes();
            println!(
                "TIME packed {packed} batches {batches} hits {hits}: {:.3} us an operation ({operations}), whole {:.0} ms, of it the caller's {:.0} ms; before the last reset {} B in {} handles, at the end {bytes} B in {handles}",
                took.as_secs_f64() * 1e6 / operations as f64, took.as_secs_f64() * 1e3, caller.as_secs_f64() * 1e3, full.0, full.1
            );
        }
    }
}

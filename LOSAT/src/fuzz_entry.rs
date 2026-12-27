//! The fuzz targets of `LOSAT/fuzz`: libFuzzer calls [`start`] once, then [`run`] for every input.
//! Compiled only under `cfg(losat_fuzz)`, which `LOSAT/fuzz/build.rs` sets: no build of the
//! product and no user's fuzzing of a crate that depends on `losat` holds this module.
//!
//! The targets are one program, whose crate root is `lib.rs`: for a library rustc generates the code
//! of every trait implementation and of what it calls, so of every search; for a program, that of
//! what its `main` reaches, here the readers. `LOSAT_FUZZ_TARGET` names the target.
//!
//! No NCBI counterpart: test plumbing. The readings are those of the damaged-input tests
//! (`seqdb/exercise_tests.rs`).
//!
//! An input of a target that reads database files is a byte that chooses one of the target's fixture
//! databases (modulo their number), then chunks: the number of a file of the fixture (one byte,
//! modulo their number, in the order of their paths), a length (4 bytes, little-endian) and the file's
//! bytes. A length past the end takes what is left; of two chunks of one file the last counts; a file
//! without a chunk is the fixture's own. So one input can damage two files that must agree. An
//! input of `seqdb_lists` is the bytes of one id list file.
//!
//! Two more environment variables turn a target into a tool instead (`LOSAT/fuzz/README.md`):
//! `LOSAT_FUZZ_SEEDS=<dir>` writes the target's seed inputs to `<dir>` and ends the process;
//! `LOSAT_FUZZ_UNPACK=<dir>` writes the files of each input run to `<dir>` and does not read them.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use crate::seqdb::exercise_tests::{
    exercise, file_gis, read_isams, read_lists, read_lmdb_files, read_sqlite, read_taxdb, read_tx,
    sqlite_taxids, string_keys, IsamQueries, Tally, Trace,
};
use crate::seqdb::{SeqDb, SeqType};

/// Reads the files of a fixture in a directory; how many readers opened.
type Reader = Box<dyn Fn(&Path) -> usize + Send>;

/// A fixture database: its files on disk, each as the fixture has it or as the last input had it.
struct Fixture {
    name: &'static str,
    dir: PathBuf,
    /// The path under `dir` and the intact bytes of each file.
    files: Vec<(String, Vec<u8>)>,
    /// Whether the file on disk is not the intact one.
    changed: Vec<bool>,
    read: Reader,
}

impl Fixture {
    /// Copies the files of `stems` (`<directory>/<stem>` under `LOSAT/tests/<root>`: the files of
    /// that name, or whose name is the stem and an extension) to a directory of `work`.
    fn new(
        work: &Path,
        name: &'static str,
        root: &str,
        stems: &[&str],
        read: impl FnOnce(&Path) -> Reader,
    ) -> Self {
        let tests = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join(root);
        let mut files = BTreeMap::new();
        for path in stems {
            let (sub, stem) = path.rsplit_once('/').expect("<directory>/<stem>");
            let before = files.len();
            for entry in std::fs::read_dir(tests.join(sub)).unwrap() {
                let entry = entry.unwrap();
                let file = entry.file_name().into_string().unwrap();
                // Sources and descriptions, which no reader of a database opens.
                let source = [".fa", ".faa", ".fna", ".map", ".pjs", ".njs"];
                let rest = file.strip_prefix(stem);
                if rest.is_some_and(|rest| rest.is_empty() || rest.starts_with('.'))
                    && !source.iter().any(|ext| file.ends_with(ext))
                {
                    files.insert(
                        format!("{sub}/{file}"),
                        std::fs::read(entry.path()).unwrap(),
                    );
                }
            }
            assert!(files.len() > before, "{name}: no fixture files for {path}");
        }
        let dir = work.join(name);
        write_files(&dir, files.iter().map(|(file, bytes)| (file, &bytes[..])));
        let read = read(&dir);
        assert!(read(&dir) > 0, "{name}: the intact files must open");
        assert!(files.len() <= 256, "{name}: a chunk names a file in a byte");
        Self {
            name,
            dir,
            changed: vec![false; files.len()],
            files: files.into_iter().collect(),
            read,
        }
    }

    /// The files that the chunks of an input give, by number.
    fn chunks<'d>(&self, mut data: &'d [u8]) -> BTreeMap<usize, &'d [u8]> {
        let mut chunks = BTreeMap::new();
        while let Some((&file, rest)) = data.split_first() {
            let Some((length, rest)) = rest.split_first_chunk::<4>() else {
                break;
            };
            let length = (u32::from_le_bytes(*length) as usize).min(rest.len());
            let (bytes, rest) = rest.split_at(length);
            chunks.insert(usize::from(file) % self.files.len(), bytes);
            data = rest;
        }
        chunks
    }

    /// The input whose chunks are the intact files `numbers`; `fixture` is this one's number.
    fn seed(&self, fixture: usize, numbers: impl Iterator<Item = usize>) -> Vec<u8> {
        let mut input = vec![fixture as u8];
        for number in numbers {
            let bytes = &self.files[number].1;
            input.push(number as u8);
            input.extend((bytes.len() as u32).to_le_bytes());
            input.extend(bytes);
        }
        input
    }

    fn run(&mut self, data: &[u8]) {
        let chunks = self.chunks(data);
        for (number, (file, intact)) in self.files.iter().enumerate() {
            let bytes = chunks.get(&number).copied();
            if bytes.is_some() || self.changed[number] {
                std::fs::write(self.dir.join(file), bytes.unwrap_or(intact))
                    .expect("write a fuzzed file (is /dev/shm full?)");
            }
            self.changed[number] = bytes.is_some();
        }
        (self.read)(&self.dir);
    }

    fn unpack(&self, data: &[u8], to: &Path) {
        let chunks = self.chunks(data);
        write_files(
            to,
            self.files.iter().enumerate().map(|(number, (file, own))| {
                (file, chunks.get(&number).copied().unwrap_or(&own[..]))
            }),
        );
        let named: Vec<&str> = chunks.keys().map(|&n| self.files[n].0.as_str()).collect();
        eprintln!(
            "{}: files of the input: {named:?}; the others are the fixture's",
            self.name
        );
    }
}

fn write_files<'f>(dir: &Path, files: impl Iterator<Item = (&'f String, &'f [u8])>) {
    for (file, bytes) in files {
        let path = dir.join(file);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(path, bytes).unwrap();
    }
}

/// The directory of this process's files, in memory where there is `/dev/shm`. libFuzzer ends a
/// process without running destructors, so each start removes the directories of processes that
/// ended.
fn work_dir() -> PathBuf {
    const PREFIX: &str = "losat-fuzz-";
    let shm = Path::new("/dev/shm");
    let parent = if shm.is_dir() {
        shm.to_path_buf()
    } else {
        crate::utils::test_dir::temp_dir()
    };
    if Path::new("/proc/self").exists() {
        for entry in std::fs::read_dir(&parent).unwrap().flatten() {
            let name = entry.file_name();
            let pid = name.to_str().and_then(|name| name.strip_prefix(PREFIX));
            if pid.is_some_and(|pid| {
                pid.parse::<u32>().is_ok() && !Path::new("/proc").join(pid).exists()
            }) {
                let _ = std::fs::remove_dir_all(entry.path());
            }
        }
    }
    parent.join(format!("{PREFIX}{}", crate::utils::test_dir::process_id()))
}

/// Opens the database `open` (a path under the fixture's directory) and reads its sequences,
/// headers, blocks and masks.
fn volumes(open: &'static str, seqtype: SeqType, masks: bool) -> impl FnOnce(&Path) -> Reader {
    move |_| {
        Box::new(move |dir| {
            let path = dir.join(open);
            let mut tally = Tally::default();
            exercise(
                path.parent().unwrap(),
                path.to_str().unwrap(),
                seqtype,
                masks,
                &mut tally,
            );
            tally.opened
        })
    }
}

/// Reads the string and numeric ISAMs of the version 4 database `ids/<stem>`, whose intact files
/// give the ids looked up.
fn isams(stem: &'static str, seqtype: SeqType) -> impl FnOnce(&Path) -> Reader {
    move |dir| {
        let dir = dir.join("ids");
        let letter = match seqtype {
            SeqType::Protein => 'p',
            SeqType::Nucleotide => 'n',
        };
        let file = |ext| std::fs::read(dir.join(format!("{stem}.{letter}{ext}"))).unwrap();
        let name = dir.join(stem);
        let queries = IsamQueries::new(
            string_keys(&file("sd")),
            &file_gis(&file("nd")),
            SeqDb::open(name.to_str().unwrap(), seqtype)
                .unwrap()
                .num_seqs(),
        );
        traced(move |dir, trace| read_isams(&dir.join("ids"), stem, seqtype, &queries, trace))
    }
}

/// A reader that notes what it reads in a [`Trace`].
fn traced(read: impl Fn(&Path, &mut Trace) + Send + 'static) -> Reader {
    Box::new(move |dir| {
        let mut trace = Trace::default();
        read(dir, &mut trace);
        trace.finish().0
    })
}

fn sqlite(name: &'static str) -> impl FnOnce(&Path) -> Reader {
    move |_| {
        let taxids = sqlite_taxids(name);
        Box::new(move |dir| {
            let bytes = std::fs::read(dir.join("taxsqlite").join(name)).unwrap();
            usize::from(read_sqlite(&bytes, &taxids))
        })
    }
}

/// The databases of `seqdb_volume`: volumes of both versions and types, mask columns, alias files
/// over volumes and over aliases, and aliases that name a GI, TI, taxid, Seq-id or OID list.
fn volume_fixtures(work: &Path) -> Vec<Fixture> {
    use SeqType::{Nucleotide, Protein};
    let db = |name, stems: &[&str], open, seqtype, masks| {
        Fixture::new(work, name, "seqdb", stems, volumes(open, seqtype, masks))
    };
    let list = |name, stems: &[&str], open, seqtype| {
        Fixture::new(
            work,
            name,
            "db_search",
            stems,
            volumes(open, seqtype, false),
        )
    };
    vec![
        db("prot_v4", &["db/prot_v4"], "db/prot_v4", Protein, false),
        db("prot_v5", &["db/prot_v5"], "db/prot_v5", Protein, false),
        db("nucl_v4", &["db/nucl_v4"], "db/nucl_v4", Nucleotide, false),
        db("nucl_v5", &["db/nucl_v5"], "db/nucl_v5", Nucleotide, false),
        db(
            "mask_nucl_v4",
            &["db/mask_nucl_v4"],
            "db/mask_nucl_v4",
            Nucleotide,
            true,
        ),
        db(
            "mask_nucl_v5",
            &["db/mask_nucl_v5"],
            "db/mask_nucl_v5",
            Nucleotide,
            true,
        ),
        db(
            "mask_prot_v4",
            &["db/mask_prot_v4"],
            "db/mask_prot_v4",
            Protein,
            true,
        ),
        db("nucl_mv", &["db/nucl_mv"], "db/nucl_mv", Nucleotide, false),
        db(
            "alias_nested",
            &["db/alias_nested", "db/prot_v4", "db/prot_mv", "db/prot_old"],
            "db/alias_nested",
            Protein,
            false,
        ),
        list(
            "alias_gi",
            &["idlist/g4_gi", "idlist/g4", "idlist/gi_a"],
            "idlist/g4_gi",
            Protein,
        ),
        list(
            "alias_ti",
            &["idlist/gt_ti", "idlist/gt", "idlist/ti_a"],
            "idlist/gt_ti",
            Protein,
        ),
        list(
            "alias_taxid",
            &["idlist/g_tx", "idlist/g", "idlist/tx_a"],
            "idlist/g_tx",
            Protein,
        ),
        list(
            "alias_seqid",
            &["idlist/g4_sqff", "idlist/g4", "idlist/sq_ff"],
            "idlist/g4_sqff",
            Protein,
        ),
        list(
            "alias_oid_p",
            &["oidlist/p_k", "oidlist/k", "taxfilter/tfp"],
            "oidlist/p_k",
            Protein,
        ),
        list(
            "alias_oid_n",
            &["oidlist/n_n", "oidlist/n", "taxfilter/tfn"],
            "oidlist/n_n",
            Nucleotide,
        ),
    ]
}

/// The databases of `seqdb_lookup`: the ISAM files of version 4 and the LMDB files of version 5.
fn lookup_fixtures(work: &Path) -> Vec<Fixture> {
    vec![
        Fixture::new(
            work,
            "isam_p",
            "db_search",
            &["ids/prot_v4"],
            isams("prot_v4", SeqType::Protein),
        ),
        Fixture::new(
            work,
            "isam_n",
            "db_search",
            &["ids/nucl_v4"],
            isams("nucl_v4", SeqType::Nucleotide),
        ),
        // The 7 OIDs of `p5`: a damaged count would size the bitmap (`read_lmdb_files`).
        Fixture::new(work, "lmdb_p5", "seqdb", &["lmdb/p5"], |_| {
            traced(|dir, trace| read_lmdb_files(&dir.join("lmdb"), 7, trace))
        }),
        Fixture::new(work, "lmdb_tx", "seqdb", &["lmdb/tx"], |_| {
            traced(|dir, trace| read_tx(&dir.join("lmdb"), trace))
        }),
    ]
}

/// The files of `seqdb_tax`: the taxonomy names and the taxonomy tree.
fn tax_fixtures(work: &Path) -> Vec<Fixture> {
    vec![
        Fixture::new(work, "taxdb", "seqdb/taxdb", &["good/taxdb"], |_| {
            traced(|dir, trace| read_taxdb(&dir.join("good"), trace))
        }),
        Fixture::new(
            work,
            "sqlite_p512",
            "seqdb",
            &["taxsqlite/p512.sqlite3"],
            sqlite("p512.sqlite3"),
        ),
        Fixture::new(
            work,
            "sqlite_utf16",
            "seqdb",
            &["taxsqlite/utf16.sqlite3"],
            sqlite("utf16.sqlite3"),
        ),
    ]
}

/// What the process fuzzes.
enum Target {
    /// Files of the fixture that the input's first byte chooses.
    Files(Vec<Fixture>),
    /// The bytes of an id list file.
    Lists,
}

struct State {
    target: Target,
    unpack: Option<PathBuf>,
}

static STATE: OnceLock<Mutex<State>> = OnceLock::new();

/// Prepares the target `name`: copies its fixtures and reads them once, so that what a process
/// computes once is computed from intact files.
fn start(name: &str) {
    let work = work_dir();
    let target = match name {
        "seqdb_volume" => Target::Files(volume_fixtures(&work)),
        "seqdb_lookup" => Target::Files(lookup_fixtures(&work)),
        "seqdb_tax" => Target::Files(tax_fixtures(&work)),
        "seqdb_lists" => Target::Lists,
        _ => panic!("no fuzz target {name}"),
    };
    if let Some(dir) = std::env::var_os("LOSAT_FUZZ_SEEDS") {
        write_seeds(&target, Path::new(&dir));
        let _ = std::fs::remove_dir_all(&work);
        std::process::exit(0);
    }
    let unpack = std::env::var_os("LOSAT_FUZZ_UNPACK").map(PathBuf::from);
    let state = Mutex::new(State { target, unpack });
    assert!(STATE.set(state).is_ok(), "start is called once");
}

/// Reads one input. Every error is an answer; a panic, a hang, an allocation past the fuzzer's
/// limit or a sanitizer's report is a finding.
fn run(data: &[u8]) {
    let mut state = STATE.get().expect("start comes first").lock().unwrap();
    let State { target, unpack } = &mut *state;
    match target {
        Target::Files(fixtures) => {
            let Some((&fixture, chunks)) = data.split_first() else {
                return;
            };
            let count = fixtures.len();
            let fixture = &mut fixtures[usize::from(fixture) % count];
            match unpack {
                Some(dir) => fixture.unpack(chunks, dir),
                None => fixture.run(chunks),
            }
        }
        Target::Lists => match unpack {
            Some(dir) => {
                std::fs::create_dir_all(&*dir).unwrap();
                std::fs::write(dir.join("list"), data).unwrap();
            }
            None => read_lists(data, &mut Trace::default()),
        },
    }
}

/// Writes the seed inputs of `target` to `dir`: of each fixture one input of each file and one of
/// all its files; the id lists as they are.
fn write_seeds(target: &Target, dir: &Path) {
    std::fs::create_dir_all(dir).unwrap();
    let write = |name: String, bytes: &[u8]| std::fs::write(dir.join(name), bytes).unwrap();
    match target {
        Target::Files(fixtures) => {
            for (number, fixture) in fixtures.iter().enumerate() {
                let all = 0..fixture.files.len();
                for file in all.clone() {
                    let name = fixture.files[file].0.replace('/', "-");
                    write(
                        format!("{}--{name}", fixture.name),
                        &fixture.seed(number, file..file + 1),
                    );
                }
                write(format!("{}--all", fixture.name), &fixture.seed(number, all));
            }
        }
        Target::Lists => {
            let lists = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/idlist");
            for file in crate::seqdb::exercise_tests::ID_LIST_FILES {
                write(file.to_string(), &std::fs::read(lists.join(file)).unwrap());
            }
        }
    }
}

libfuzzer_sys::fuzz_target!(
    init: start(&std::env::var("LOSAT_FUZZ_TARGET").expect("LOSAT_FUZZ_TARGET names the target")),
    |data: &[u8]| run(data)
);

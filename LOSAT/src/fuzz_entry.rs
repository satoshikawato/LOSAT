//! The fuzz targets of `LOSAT/fuzz`: libFuzzer calls [`start`] once, then [`run`] for every input.
//! Compiled only under `cfg(losat_fuzz)`, which `LOSAT/fuzz/build.rs` sets: no build of the
//! product and no user's fuzzing of a crate that depends on `losat` holds this module.
//!
//! The targets are one program, whose crate root is `lib.rs`: for a library rustc generates the code
//! of every trait implementation and of what it calls, so of every search; for a program, that of
//! what its `main` reaches, here the readers. `LOSAT_FUZZ_TARGET` names the target.
//!
//! No NCBI counterpart: test plumbing. The readings are those of the damaged-input tests (the
//! `exercise_tests.rs` of each reader's module).
//!
//! An input of a target that reads database files is a byte that chooses one of the target's fixture
//! databases (modulo their number), then chunks: the number of a file of the fixture (one byte,
//! modulo their number, in the order of their paths), a length (4 bytes, little-endian) and the file's
//! bytes. A length past the end takes what is left; of two chunks of one file the last counts; a file
//! without a chunk is the fixture's own. So one input can damage two files that must agree.
//!
//! The fixtures of `seqdb_rps` and `dbindex` hold files of up to 670 KB, so their inputs change places
//! of the intact files instead ([`Form::Places`]). A chunk is the number of a file (as above), an
//! offset (4 bytes, little-endian, modulo the file's length), a length (one byte) and that many bytes,
//! which are laid over the file at the offset; a length of 0 cuts the file at the offset. The chunks
//! of one file change it in turn; bytes past its end are dropped.
//!
//! An input of the other targets is the bytes of one file (of `defline_ber`, of one record of a header
//! file), after no byte (`seqdb_lists`, `asn_pssm`, `defline_ber`), one byte or two (`asn_document`)
//! that say how it is read ([`OneFile`]).
//!
//! `LOSAT_FUZZ_COUNT=<file>` makes `seqdb_rps` add a line to the file for each input: its fixture and
//! how far it came.
//!
//! Two more environment variables turn a target into a tool instead (`LOSAT/fuzz/README.md`):
//! `LOSAT_FUZZ_SEEDS=<dir>` writes the target's seed inputs to `<dir>` and ends the process;
//! `LOSAT_FUZZ_UNPACK=<dir>` writes the files of each input run to `<dir>` and does not read them.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use crate::algorithm::rpsblast::exercise_tests::SmallSearch;
use crate::read_trace_tests::Trace;
use crate::seqdb::exercise_tests::{
    exercise, file_gis, header_records, read_isams, read_lists, read_lmdb_files, read_pigs,
    read_sqlite, read_taxdb, read_tx, sqlite_taxids, string_keys, IsamQueries, Tally,
};
use crate::seqdb::gi_mask::exercise_tests::read_gi_masks;
use crate::seqdb::rps::exercise_tests::{read_rps, Opened};
use crate::seqdb::{SeqDb, SeqType};

/// Reads the files of a fixture in a directory; how many readers opened.
type Reader = Box<dyn Fn(&Path) -> usize + Send>;

/// How the chunks of an input give the files of a fixture (the head of this file).
#[derive(Clone, Copy, PartialEq)]
enum Form {
    /// A chunk is a whole file.
    Files,
    /// A chunk changes a place of the intact file.
    Places,
}

/// A fixture database: its files on disk, each as the fixture has it or as the last input had it.
struct Fixture {
    name: &'static str,
    dir: PathBuf,
    /// The path under `dir` and the intact bytes of each file.
    files: Vec<(String, Vec<u8>)>,
    /// Whether the file on disk is not the intact one.
    changed: Vec<bool>,
    form: Form,
    read: Reader,
    /// Files that `read` opens too and no input changes, as paths under `dir`; `unpack` writes them.
    beside: Vec<String>,
    /// How a program reads the files of the fixture in a directory.
    command: Box<dyn Fn(&Path) -> String + Send>,
}

impl Fixture {
    /// Copies the files of `stems` (`<directory>/<stem>` under `LOSAT/tests/<root>`: the files of
    /// that name, or whose name is the stem and an extension) to a directory of `work`. The first
    /// stem is what `read` opens.
    fn new(
        work: &Path,
        name: &'static str,
        root: &str,
        stems: &[&'static str],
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
        Self::of_files(work, name, stems[0], files.into_iter().collect(), read)
    }

    /// The fixture of `files` (each a path under its directory and its bytes).
    fn of_files(
        work: &Path,
        name: &'static str,
        open: &'static str,
        files: Vec<(String, Vec<u8>)>,
        read: impl FnOnce(&Path) -> Reader,
    ) -> Self {
        let dir = work.join(name);
        write_files(&dir, files.iter().map(|(file, bytes)| (file, &bytes[..])));
        let read = read(&dir);
        assert!(read(&dir) > 0, "{name}: the intact files must open");
        assert!(files.len() <= 256, "{name}: a chunk names a file in a byte");
        Self {
            name,
            dir,
            changed: vec![false; files.len()],
            files,
            form: Form::Files,
            read,
            beside: Vec::new(),
            command: Box::new(move |dir| format!("open {}", dir.join(open).display())),
        }
    }

    /// The fixture with inputs of the form [`Form::Places`].
    fn places(self) -> Self {
        Self {
            form: Form::Places,
            ..self
        }
    }

    /// The fixture with the files `beside` and the command that reads it.
    fn read_by(
        self,
        beside: Vec<String>,
        command: impl Fn(&Path) -> String + Send + 'static,
    ) -> Self {
        Self {
            beside,
            command: Box::new(command),
            ..self
        }
    }

    /// The files that the chunks of an input give, by number.
    fn chunks<'d>(&self, mut data: &'d [u8]) -> BTreeMap<usize, Cow<'d, [u8]>> {
        let mut chunks: BTreeMap<usize, Cow<'d, [u8]>> = BTreeMap::new();
        if self.form == Form::Places {
            while let Some((&[file, a, b, c, d, length], rest)) = data.split_first_chunk() {
                let number = usize::from(file) % self.files.len();
                let intact = &self.files[number].1;
                let at = u32::from_le_bytes([a, b, c, d]) as usize % intact.len().max(1);
                let (bytes, rest) = rest.split_at(usize::from(length).min(rest.len()));
                let file = chunks
                    .entry(number)
                    .or_insert_with(|| Cow::Owned(intact.clone()))
                    .to_mut();
                if length == 0 {
                    file.truncate(at);
                } else {
                    for (to, &byte) in file.iter_mut().skip(at).zip(bytes) {
                        *to = byte;
                    }
                }
                data = rest;
            }
            return chunks;
        }
        while let Some((&file, rest)) = data.split_first() {
            let Some((length, rest)) = rest.split_first_chunk::<4>() else {
                break;
            };
            let length = (u32::from_le_bytes(*length) as usize).min(rest.len());
            let (bytes, rest) = rest.split_at(length);
            chunks.insert(usize::from(file) % self.files.len(), Cow::Borrowed(bytes));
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

    /// The seeds of a fixture whose inputs change places: of each file, by a name of their own, its
    /// own bytes at the header, in the middle and at the end (for the mutations to change), and a cut.
    fn place_seeds(&self, fixture: usize) -> Vec<(String, Vec<u8>)> {
        let mut seeds = Vec::new();
        for (number, (name, bytes)) in self.files.iter().enumerate() {
            let head = |at: usize, length: usize| {
                let mut input = vec![fixture as u8, number as u8];
                input.extend((at as u32).to_le_bytes());
                input.push(length as u8);
                input
            };
            let name = name.replace('/', "-");
            let mut places = vec![0, 32, 64, 128, 512];
            // The first cells of a `.loo` file, the first words of an index's hash table and lists,
            // the start of the overflow array, the last sections.
            places.extend([1 << 12, 1 << 18, (1 << 18) + 64, 40 + 16 * ((1 << 15) + 1)]);
            places.extend([bytes.len() / 2, bytes.len().saturating_sub(64)]);
            for at in places.into_iter().filter(|&at| at < bytes.len()) {
                let own = &bytes[at..(at + 64).min(bytes.len())];
                let input = [&head(at, own.len())[..], own].concat();
                seeds.push((format!("{name}-{at}"), input));
            }
            if !bytes.is_empty() {
                seeds.push((format!("{name}-cut"), head(bytes.len() / 2, 0)));
            }
        }
        seeds
    }

    fn run(&mut self, data: &[u8]) {
        let chunks = self.chunks(data);
        for (number, (file, intact)) in self.files.iter().enumerate() {
            let bytes = chunks.get(&number).map(|bytes| &bytes[..]);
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
                (
                    file,
                    chunks.get(&number).map_or(&own[..], |bytes| &bytes[..]),
                )
            }),
        );
        for file in &self.beside {
            let bytes = std::fs::read(self.dir.join(file)).unwrap();
            write_files(to, std::iter::once((file, &bytes[..])));
        }
        let named: Vec<&str> = chunks.keys().map(|&n| self.files[n].0.as_str()).collect();
        eprintln!(
            "{}: {}; files of the input: {named:?}; the others are the fixture's",
            self.name,
            (self.command)(to)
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
    let db = |name, stems: &[&'static str], seqtype, masks| {
        let read = volumes(stems[0], seqtype, masks);
        Fixture::new(work, name, "seqdb", stems, read)
    };
    let list = |name, stems: &[&'static str], seqtype| {
        let read = volumes(stems[0], seqtype, false);
        Fixture::new(work, name, "db_search", stems, read)
    };
    vec![
        db("prot_v4", &["db/prot_v4"], Protein, false),
        db("prot_v5", &["db/prot_v5"], Protein, false),
        db("nucl_v4", &["db/nucl_v4"], Nucleotide, false),
        db("nucl_v5", &["db/nucl_v5"], Nucleotide, false),
        db("mask_nucl_v4", &["db/mask_nucl_v4"], Nucleotide, true),
        db("mask_nucl_v5", &["db/mask_nucl_v5"], Nucleotide, true),
        db("mask_prot_v4", &["db/mask_prot_v4"], Protein, true),
        db("nucl_mv", &["db/nucl_mv"], Nucleotide, false),
        db(
            "alias_nested",
            &["db/alias_nested", "db/prot_v4", "db/prot_mv", "db/prot_old"],
            Protein,
            false,
        ),
        list(
            "alias_gi",
            &["idlist/g4_gi", "idlist/g4", "idlist/gi_a"],
            Protein,
        ),
        list(
            "alias_ti",
            &["idlist/gt_ti", "idlist/gt", "idlist/ti_a"],
            Protein,
        ),
        list(
            "alias_taxid",
            &["idlist/g_tx", "idlist/g", "idlist/tx_a"],
            Protein,
        ),
        list(
            "alias_seqid",
            &["idlist/g4_sqff", "idlist/g4", "idlist/sq_ff"],
            Protein,
        ),
        list(
            "alias_oid_p",
            &["oidlist/p_k", "oidlist/k", "taxfilter/tfp"],
            Protein,
        ),
        list(
            "alias_oid_n",
            &["oidlist/n_n", "oidlist/n", "taxfilter/tfn"],
            Nucleotide,
        ),
    ]
}

/// The databases of `seqdb_lookup`: the ISAM files of version 4, the PIG ISAM and the LMDB files of
/// version 5.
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
        Fixture::new(work, "isam_pig", "db_search", &["idlist/gp"], |_| {
            traced(|dir, trace| read_pigs(&dir.join("idlist"), trace))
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

/// The databases of `seqdb_rps`: profile databases of one volume, of a delta database with and without
/// the frequency ratios, and of blastdbcheck's CDD test. `prof_rps`, of the same format in three times
/// the bytes, is left out for its size.
///
/// The search, slower than the reading, runs only where the damage can change it, and not where a
/// profile can score more than half of `INT4_MAX` and no more than `INT4_MAX`
/// ([`Opened::HighScores`]): there the overflow checks of this build would report 32-bit scores that
/// wrap around in the product as in NCBI BLAST+.
fn rps_fixtures(work: &Path) -> Vec<Fixture> {
    let count = std::env::var_os("LOSAT_FUZZ_COUNT").map(PathBuf::from);
    let profiles = |name, root: &str, path: &'static str, freq| {
        let (sub, stem) = path.rsplit_once('/').unwrap();
        let count = count.clone();
        Fixture::new(work, name, root, &[path], |dir| {
            let search = SmallSearch::new(&dir.join(sub), stem, freq);
            let mut intact = Trace::default();
            let opened = read_rps(&dir.join(sub), stem, &mut intact);
            assert_eq!(opened, Opened::Yes, "{name}");
            let intact = intact.finish();
            traced(move |dir, trace| {
                let opened = read_rps(&dir.join(sub), stem, trace);
                let mut end = match opened {
                    Opened::Yes if trace.finish() == intact => "intact",
                    Opened::Yes => "refused",
                    Opened::No => "not-opened",
                    Opened::HighScores => "high-scores",
                };
                if end == "refused" {
                    let before = trace.opened;
                    search.run(trace);
                    if trace.opened > before {
                        end = "reported";
                    }
                }
                if let Some(count) = &count {
                    append_line(count, &format!("{name} {end}\n"));
                }
            })
        })
        .places()
        .read_by(vec![format!("{sub}/{}", SmallSearch::QUERY)], move |dir| {
            SmallSearch::command(&dir.join(sub), stem, freq).join(" ")
        })
    };
    vec![
        profiles("delta", "db_search", "delta/deltatest", true),
        profiles("nocbs", "db_search", "delta/deltatest_nocbs", false),
        profiles("cdd", "fixtures/blastdbcheck/files", "cdd/db", true),
    ]
}

/// Adds a line to a file that the processes of a `-fork` run write together.
fn append_line(path: &Path, line: &str) {
    use std::io::Write;
    let mut options = std::fs::OpenOptions::new();
    let mut file = options.append(true).create(true).open(path).unwrap();
    file.write_all(line.as_bytes()).unwrap();
}

/// The databases of `seqdb_gi_mask`: a nucleotide database of one volume, one of three volumes, a
/// protein one of five, one of four with two masks, and a mask of many data volumes.
fn gi_mask_fixtures(work: &Path) -> Vec<Fixture> {
    use SeqType::{Nucleotide, Protein};
    let masks = |name, root: &str, stems: &[&'static str], mask, seqtype| {
        let (sub, open) = stems[0].rsplit_once('/').unwrap();
        Fixture::new(work, name, root, stems, |dir| {
            let read =
                traced(move |dir, trace| read_gi_masks(&dir.join(sub), open, seqtype, mask, trace));
            // The database, its masks and their descriptions, which the files of the masks give.
            assert_eq!(
                read(dir),
                3,
                "{name}: the masks of the intact files must open"
            );
            read
        })
    };
    const READ: &str = "seqdb/gi_mask_read/db";
    vec![
        masks("sv4", READ, &["sv4/db", "sv4/gm1"], "gm1", Nucleotide),
        masks("g01", READ, &["g01/db", "g01/ad"], "ad", Nucleotide),
        masks("m09", READ, &["m09/db", "m09/pm1"], "pm1", Protein),
        masks(
            "m01",
            READ,
            &["m01/db", "m01/m1", "m01/m2"],
            "m2",
            Nucleotide,
        ),
        masks("d20", READ, &["d20/db", "d20/m"], "m", Nucleotide),
    ]
}

/// The indexes of `dbindex`, each beside the database whose sequences it counts.
fn index_fixtures(work: &Path) -> Vec<Fixture> {
    use crate::dbindex::exercise_tests::{index_files, read_index, STEM};
    let database = ["nin", "nsq", "nhr"].map(|extension| format!("{STEM}.{extension}"));
    index_files()
        .into_iter()
        .map(|(name, files)| {
            Fixture::of_files(work, name, STEM, files, |dir| {
                let tests = Path::new(LOSAT).join("tests/seqdb/db");
                for file in &database {
                    std::fs::copy(tests.join(file), dir.join(file)).unwrap();
                }
                traced(|dir, trace| {
                    read_index(dir, trace);
                    crate::algorithm::blastn::blast_engine::load_index(&dir.join(STEM), trace);
                })
            })
            .places()
            .read_by(database.to_vec(), |dir| {
                format!("blastn -use_index true -db {}", dir.join(STEM).display())
            })
        })
        .collect()
}

/// A target whose input is one file, after `head` bytes that say how it is read.
struct OneFile {
    head: usize,
    /// Reads the file (the second argument) as the head says.
    read: fn(&[u8], &[u8], &mut Trace),
    /// How a head reads the file: a command line (for `sh`) where a program reads such a file, with
    /// `FILE` in place of its path, else words.
    describe: fn(&[u8]) -> String,
    /// The files under `LOSAT/tests` that seeds are made of, each a directory and the ends of the
    /// names taken, with the heads that read them.
    seeds: Vec<(&'static str, &'static [&'static str], Heads)>,
    /// The inputs, without their heads, that a seed file (its path and its inflated bytes) gives.
    inputs: fn(&Path, Vec<u8>) -> Vec<Vec<u8>>,
}

/// The head of a seed, from the name of its file, the file's number among those of its directory and
/// the seed's bytes.
type Heads = fn(&str, usize, &[u8]) -> Vec<u8>;

/// The seed of a file that is read as a whole ([`OneFile::inputs`]).
fn whole(_: &Path, file: Vec<u8>) -> Vec<Vec<u8>> {
    vec![file]
}

/// LOSAT's directory, for the paths in the command lines printed.
const LOSAT: &str = env!("CARGO_MANIFEST_DIR");

/// The largest seed file, and the most seeds of a target that read their file and that do not.
const MAX_SEED: u64 = 64 << 10;
const MAX_SEEDS: [usize; 2] = [800, 60];

const TEXT: &[&str] = &[".asn", ".asn.gz", ".smp", ".ss"];
const BINARY: &[&str] = &[".asnb", ".asnb.gz", ".bin"];
const XML: &[&str] = &[".xml", ".xml.gz"];
const PSSM: &str = "tests/fixtures/pssm";
const PROFILES: &str = "tests/fixtures/makeprofiledb/in";
const STRATEGIES: &str = "tests/fixtures/strategy/import/ss";
const ARCHIVES: &str = "tests/blast_formatter/in";
const ARCHIVES_FROM: &str = "tests/blast_formatter";
const RPSBPROC: &str = "tests/fixtures/rpsbproc/arch";
const ENTRIES: &str = "tests/fixtures/asn1/makeblastdb/in";
/// The entries of the cases of the object manager and of the titles.
const ENTRIES_OM: &str = "tests/fixtures/asn1/makeblastdb/in/om";
const ENTRIES_D3C6: &str = "tests/fixtures/asn1/makeblastdb/in/d3c6";
/// Seq-entries that probe the rules of the binary reader (lengths, tags, order of members).
const ENTRIES_BER: &str = "tests/fixtures/asn1/ber";
const MASKS: &str = "tests/seqdb/mask_parse";

/// The number of the value of `values` that `is` holds for.
fn number_of<T>(values: &[T], is: impl Fn(&T) -> bool) -> u8 {
    values.iter().position(is).expect("a known name") as u8
}

fn document() -> OneFile {
    use crate::report::serial::asn_types::exercise_tests::{read_values, FORMS, ROOTS};
    use crate::report::serial::asn_types::{table::named, type_info};
    fn form(name: &str) -> u8 {
        match name.strip_suffix(".gz").unwrap_or(name) {
            name if name.ends_with(".xml") => 2,
            name if name.ends_with(".asnb") || name.ends_with(".bin") => 1,
            _ => 0,
        }
    }
    fn head(name: &str, root: u16) -> Vec<u8> {
        vec![form(name), number_of(&ROOTS, |&of| of == root)]
    }
    OneFile {
        head: 2,
        read: |head, file, trace| read_values(head[0], head[1], file, trace),
        describe: |head| {
            let root = ROOTS[usize::from(head[1]) % ROOTS.len()];
            format!(
                "{} of the type {}",
                FORMS[usize::from(head[0]) % FORMS.len()],
                type_info(root).name()
            )
        },
        seeds: vec![
            (PSSM, &[".asn", ".asnb", ".xml", ".gz"], |name, _, _| {
                head(name, named::PSSMWITHPARAMETERS)
            }),
            (ARCHIVES, &[".asn", ".asnb", ".xml"], |name, _, _| {
                head(name, named::BLAST4_ARCHIVE)
            }),
            (ENTRIES, TEXT, |name, _, _| head(name, named::SEQ_ENTRY)),
            (ENTRIES, BINARY, |name, _, _| head(name, named::SEQ_ENTRY)),
            (ENTRIES, TEXT, |name, _, _| head(name, named::BIOSEQ_SET)),
            (ENTRIES_OM, &[".asn", ".asnb"], |name, _, _| {
                head(name, named::SEQ_ENTRY)
            }),
            (ENTRIES_D3C6, &[".asn", ".asnb"], |name, _, _| {
                head(name, named::SEQ_ENTRY)
            }),
            (ENTRIES_BER, BINARY, |name, _, _| {
                head(name, named::SEQ_ENTRY)
            }),
            (MASKS, &[".asn", ".asnt", ".asnb"], |name, _, _| {
                head(name, named::BLAST_DB_MASK_INFO)
            }),
            ("tests/seqdb/db", &[".phr", ".nhr"], |_, _, _| {
                vec![1, number_of(&ROOTS, |&of| of == named::BLAST_DEF_LINE_SET)]
            }),
        ],
        inputs: whole,
    }
}

fn pssm() -> OneFile {
    OneFile {
        head: 0,
        read: |_, file, trace| {
            crate::algorithm::pssm_search::exercise_tests::read_pssm_file(file, trace)
        },
        describe: |_| {
            format!(
                "psiblast -in_pssm FILE -db {LOSAT}/tests/seqdb/db/prot_v4; \
                 echo FILE > LIST; makeprofiledb -in LIST -out DB # -binary: a binary file"
            )
        },
        seeds: vec![
            (PSSM, TEXT, |_, _, _| vec![]),
            (PSSM, BINARY, |_, _, _| vec![]),
            (PSSM, XML, |_, _, _| vec![]),
            (PROFILES, TEXT, |_, _, _| vec![]),
            (PROFILES, BINARY, |_, _, _| vec![]),
        ],
        inputs: whole,
    }
}

/// The formats of blast_formatter, then rpsbproc.
fn archive() -> OneFile {
    use crate::blast_formatter::exercise_tests::{format_archive_as, FORMATS};
    const RPSBPROC_HEAD: u8 = FORMATS.len() as u8;
    /// The formats in turn, the turn shifted by one after each round: `one_file_seeds` may
    /// take every n-th file, which must not give one format alone where n is their number.
    fn format_of(number: usize) -> u8 {
        ((number + number / FORMATS.len()) % FORMATS.len()) as u8
    }
    // Half of the archives name their database by its path from this directory. The process stays in
    // its own, where libFuzzer finds the corpus.
    std::env::set_var("BLASTDB", Path::new(LOSAT).join(ARCHIVES_FROM));
    OneFile {
        head: 1,
        read: |head, file, trace| match head[0] % (RPSBPROC_HEAD + 1) {
            RPSBPROC_HEAD => crate::rpsbproc::exercise_tests::read_archives(file, trace),
            format => format_archive_as(format, file, trace),
        },
        describe: |head| match head[0] % (RPSBPROC_HEAD + 1) {
            RPSBPROC_HEAD => {
                format!("rpsbproc -i FILE -d {LOSAT}/tests/fixtures/rpsbproc/data")
            }
            format => format!(
                "BLASTDB={LOSAT}/{ARCHIVES_FROM} blast_formatter -archive FILE -outfmt {}",
                FORMATS[usize::from(format)]
            ),
        },
        seeds: vec![
            (ARCHIVES, TEXT, |_, number, _| vec![format_of(number)]),
            (ARCHIVES, BINARY, |_, number, _| vec![format_of(number)]),
            (ARCHIVES, XML, |_, number, _| vec![format_of(number)]),
            ("tests/fixtures/archive_read", &[""], |_, number, _| {
                vec![format_of(number)]
            }),
            (RPSBPROC, TEXT, |_, _, _| vec![RPSBPROC_HEAD]),
            (RPSBPROC, XML, |_, _, _| vec![RPSBPROC_HEAD]),
        ],
        inputs: whole,
    }
}

fn strategy() -> OneFile {
    use crate::api::exercise_tests::{read_strategy_file, PROGRAMS};
    /// The number of the program that a strategy in text names.
    fn program_of(strategy: &[u8]) -> Option<usize> {
        const BEFORE: &[u8] = b"program \"";
        let at = strategy.windows(BEFORE.len()).position(|w| w == BEFORE)?;
        let name = strategy[at + BEFORE.len()..].split(|&b| b == b'"').next()?;
        PROGRAMS
            .iter()
            .position(|(_, program)| program.as_bytes() == name)
    }
    OneFile {
        head: 1,
        read: |head, file, trace| read_strategy_file(head[0], file, trace),
        describe: |head| {
            let (_, name) = PROGRAMS[usize::from(head[0]) % PROGRAMS.len()];
            format!("{name} -import_search_strategy FILE")
        },
        // A strategy goes to the program that it names: most others refuse it before they read its
        // options. The programs take those that name none in turn.
        seeds: vec![(STRATEGIES, &[".ss"], |_, number, strategy| {
            vec![program_of(strategy).unwrap_or(number % PROGRAMS.len()) as u8]
        })],
        inputs: whole,
    }
}

fn seq_entry() -> OneFile {
    use crate::writedb::exercise_tests::{read_makeblastdb_input, KINDS};
    OneFile {
        head: 1,
        read: |head, file, trace| read_makeblastdb_input(head[0], file, trace),
        describe: |head| match usize::from(head[0]) % KINDS.len() {
            2 => format!(
                "makeblastdb -in {LOSAT}/tests/seqdb/mask_nucl.fna -dbtype nucl {} FILE -out DB",
                KINDS[2]
            ),
            kind => format!(
                "makeblastdb -in FILE {} -dbtype nucl -out DB # -dbtype prot: protein entries",
                KINDS[kind]
            ),
        },
        seeds: vec![
            (ENTRIES, TEXT, |_, _, _| vec![0]),
            (ENTRIES, BINARY, |_, _, _| vec![1]),
            (ENTRIES_OM, TEXT, |_, _, _| vec![0]),
            (ENTRIES_OM, BINARY, |_, _, _| vec![1]),
            (ENTRIES_D3C6, TEXT, |_, _, _| vec![0]),
            (ENTRIES_D3C6, BINARY, |_, _, _| vec![1]),
            (ENTRIES_BER, BINARY, |_, _, _| vec![1]),
            (MASKS, &[".asn", ".asnt", ".asnb"], |_, _, _| vec![2]),
        ],
        inputs: whole,
    }
}

fn defline() -> OneFile {
    OneFile {
        head: 0,
        read: |_, file, trace| crate::seqid::exercise_tests::read_deflines(file, trace),
        describe: |_| "a record of the header file (.phr, .nhr) of a database".to_string(),
        seeds: vec![
            (
                "tests/seqdb/db",
                &[
                    "prot_v4.phr",
                    "prot_ids_v4.phr",
                    "seqp.phr",
                    "user-column-db.phr",
                    "nucl_v4.nhr",
                    "seqn.nhr",
                ],
                |_, _, _| vec![],
            ),
            (
                "tests/db_search/ids",
                &["prot_v4.phr", "nucl_v4.nhr"],
                |_, _, _| vec![],
            ),
        ],
        // The database of the header file is opened, whose index says where each record ends.
        inputs: |path, _| {
            let protein = path.extension().is_some_and(|ext| ext == "phr");
            header_records(&path.with_extension(""), protein)
        },
    }
}

fn lists() -> OneFile {
    OneFile {
        head: 0,
        read: |_, file, trace| read_lists(file, trace),
        describe: |_| "an id list".to_string(),
        seeds: vec![(
            "tests/db_search/idlist",
            &crate::seqdb::exercise_tests::ID_LIST_FILES,
            |_, _, _| vec![],
        )],
        inputs: whole,
    }
}

/// The seed inputs of a target of one file, each under a name of its own: of its files of at most
/// [`MAX_SEED`] bytes, inflated where they are compressed, at most [`MAX_SEEDS`] that a reader opens
/// and that none does, spread evenly over each directory's names, whose first letters are the kind of
/// a case.
fn one_file_seeds(target: &OneFile) -> Vec<(String, Vec<u8>)> {
    use std::io::Read;
    let mut read: [Vec<(String, Vec<u8>)>; 2] = Default::default();
    // Of all seeds of the target: a file taken twice with other heads gives two names.
    let mut number = 0;
    for (dir, ends, heads) in &target.seeds {
        let path = Path::new(LOSAT).join(dir);
        let mut names: Vec<String> = std::fs::read_dir(&path)
            .unwrap()
            .map(|entry| entry.unwrap())
            .filter(|entry| entry.file_type().unwrap().is_file())
            .map(|entry| entry.file_name().into_string().unwrap())
            .filter(|name| ends.iter().any(|end| name.ends_with(end)))
            .collect();
        names.sort();
        for (place, name) in names.iter().enumerate() {
            let path = path.join(name);
            let file = std::fs::File::open(&path).unwrap();
            let bytes: Box<dyn Read> =
                match crate::blastinput::compressed::compression_of_name(Path::new(name)) {
                    Some(compression) => compression.decoder(file),
                    None => Box::new(file),
                };
            let mut file = Vec::new();
            // A file that does not inflate is a seed as far as it goes.
            let _ = bytes.take(MAX_SEED + 1).read_to_end(&mut file);
            if file.len() as u64 > MAX_SEED {
                continue;
            }
            for bytes in (target.inputs)(&path, file) {
                let head = heads(name, place, &bytes);
                let mut trace = Trace::default();
                (target.read)(&head, &bytes, &mut trace);
                let label = format!("{number:04}-{}-{name}", dir.replace('/', "-"));
                number += 1;
                read[usize::from(trace.opened == 0)].push((label, [head, bytes].concat()));
            }
        }
    }
    read.into_iter()
        .zip(MAX_SEEDS)
        .flat_map(|(seeds, most)| {
            let count = seeds.len();
            let taken = count.min(most);
            let mut seeds: Vec<_> = seeds.into_iter().map(Some).collect();
            (0..taken).filter_map(move |place| seeds[place * count / taken].take())
        })
        .collect()
}

/// What the process fuzzes.
enum Target {
    /// Files of the fixture that the input's first byte chooses.
    Files(Vec<Fixture>),
    /// One file.
    One(OneFile),
}

struct State {
    target: Target,
    unpack: Option<PathBuf>,
}

static STATE: OnceLock<Mutex<State>> = OnceLock::new();

/// Prepares the target `name`. One that reads database files copies its fixtures and reads them once,
/// so that what a process computes once is computed from intact files; a target of one file reads
/// nothing before its first input.
fn start(name: &str) {
    let work = work_dir();
    let target = match name {
        "seqdb_volume" => Target::Files(volume_fixtures(&work)),
        "seqdb_lookup" => Target::Files(lookup_fixtures(&work)),
        "seqdb_tax" => Target::Files(tax_fixtures(&work)),
        "seqdb_rps" => Target::Files(rps_fixtures(&work)),
        "seqdb_gi_mask" => Target::Files(gi_mask_fixtures(&work)),
        "dbindex" => Target::Files(index_fixtures(&work)),
        "seqdb_lists" => Target::One(lists()),
        "asn_document" => Target::One(document()),
        "asn_pssm" => Target::One(pssm()),
        "asn_archive" => Target::One(archive()),
        "asn_strategy" => Target::One(strategy()),
        "asn_seq_entry" => Target::One(seq_entry()),
        "defline_ber" => Target::One(defline()),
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
        Target::One(target) => {
            let Some((head, file)) = data.split_at_checked(target.head) else {
                return;
            };
            match unpack {
                Some(dir) => {
                    std::fs::create_dir_all(&*dir).unwrap();
                    let path = std::path::absolute(dir.join("file")).unwrap();
                    std::fs::write(&path, file).unwrap();
                    let path = path.display().to_string();
                    let how = (target.describe)(head).replace("FILE", &path);
                    eprintln!("{path}: {how}");
                }
                None => (target.read)(head, file, &mut Trace::default()),
            }
        }
    }
}

/// Writes the seed inputs of `target` to `dir`: of each fixture one input of each file and one of
/// all its files; of the targets of one file, [`one_file_seeds`].
fn write_seeds(target: &Target, dir: &Path) {
    std::fs::create_dir_all(dir).unwrap();
    let write = |name: String, bytes: &[u8]| std::fs::write(dir.join(name), bytes).unwrap();
    match target {
        Target::Files(fixtures) => {
            for (number, fixture) in fixtures.iter().enumerate() {
                if fixture.form == Form::Places {
                    for (name, input) in fixture.place_seeds(number) {
                        write(format!("{}--{name}", fixture.name), &input);
                    }
                    continue;
                }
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
        Target::One(target) => {
            for (name, input) in one_file_seeds(target) {
                write(name, &input);
            }
        }
    }
}

libfuzzer_sys::fuzz_target!(
    init: start(&std::env::var("LOSAT_FUZZ_TARGET").expect("LOSAT_FUZZ_TARGET names the target")),
    |data: &[u8]| run(data)
);

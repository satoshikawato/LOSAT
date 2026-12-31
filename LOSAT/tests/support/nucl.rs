//! Nucleotide inputs that several files search: pieces of the genomes in `tests/fasta/`, each made
//! the same way in every run, and the pseudorandom letters of made-up sequences.

use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use super::{
    fasta, letters, losat, makeblastdb, scratch, LosatCommand, TempFile, TempPath, PREVIOUS_DEFAULT,
};

/// Pseudorandom numbers (xorshift64*); the value is the seed and must not be 0.
pub struct Prng(pub u64);

impl Prng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    /// A number below `end`, from the upper half of the next one.
    pub fn below(&mut self, end: usize) -> usize {
        (self.next() >> 32) as usize % end
    }

    /// One of `ACGT`, from the two upper bits of the next number.
    pub fn letter(&mut self) -> u8 {
        b"ACGT"[(self.next() >> 62) as usize]
    }
}

/// The other strand; letters other than upper-case `ACGT` stay as they are.
pub fn reverse_complement(letters: &[u8]) -> Vec<u8> {
    let complement = |&letter: &u8| match letter {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    };
    letters.iter().rev().map(complement).collect()
}

/// The letters of the first record of `tests/fasta/<name>` as bytes.
pub fn genome(name: &str) -> Vec<u8> {
    letters(&fasta(name)).into_bytes()
}

/// Appends one record with `width` letters per line. The title and the letters are bytes: some
/// tests write ones that are not UTF-8.
pub fn push_record(text: &mut Vec<u8>, title: &[u8], letters: &[u8], width: usize) {
    text.push(b'>');
    text.extend_from_slice(title);
    text.push(b'\n');
    for line in letters.chunks(width) {
        text.extend_from_slice(line);
        text.push(b'\n');
    }
}

/// `lc874_9800.fna` in `dir`: 9,800 letters of LC738874 on one line.
pub fn lc874_9800(dir: &Path) -> PathBuf {
    let query = dir.join("lc874_9800.fna");
    let letters = &letters(&fasta("LC738874.fasta"))[20_000..29_800];
    std::fs::write(&query, format!(">lc874_9800\n{letters}\n")).expect("write the query");
    query
}

/// `short.fna` in `dir`: 700 queries of 24 letters from all of LC738868, every third one from the
/// other strand.
pub fn short_queries(dir: &Path) -> PathBuf {
    let genome = genome("LC738868.fasta").to_ascii_uppercase();
    let step = (genome.len() - 24) / 700;
    let mut text = Vec::new();
    for i in 0..700 {
        let mut word = genome[i * step..i * step + 24].to_vec();
        if i % 3 == 1 {
            word = reverse_complement(&word);
        }
        push_record(&mut text, format!("q{i}").as_bytes(), &word, 24);
    }
    let query = dir.join("short.fna");
    std::fs::write(&query, text).expect("write the queries");
    query
}

/// Queries that the readers and the masks treat differently: 16 pieces of LC738874 (900 to 4,499
/// letters, every fourth one with a run of N and lower-case letters), a line with digits, a record
/// without letters, one of N only and one of two letters.
pub fn mixed_queries() -> Vec<u8> {
    let genome = genome("LC738874.fasta");
    let mut text = Vec::new();
    for i in 0..16usize {
        let start = i * 11_000 + 137 * i;
        let len = 900 + (i * 1_531) % 3_600;
        let mut letters = genome[start..start + len].to_vec();
        if i % 4 == 0 {
            let at = len / 2;
            letters.splice(at..at, std::iter::repeat_n(b'N', 25));
            letters[at + 40..at + 140].make_ascii_lowercase();
        }
        let title = format!("piece{i} title words {i}");
        push_record(&mut text, title.as_bytes(), &letters, 61);
        if i == 6 {
            // A line the reader keeps with a warning for its digits.
            text.extend_from_slice(b"ACGT12ACGT\n");
        }
        if i == 9 {
            text.extend_from_slice(b">without letters\n");
            push_record(&mut text, b"onlyN", &[b'N'; 600], 61);
        }
    }
    push_record(&mut text, b"two", b"AC", 61);
    text
}

/// 28 queries, each on one line: 24 pieces of LC738874 of 900 to 4,500 letters, every third with a
/// microsatellite, every fourth with a run of `N`s and lower case letters, then a poly-A query
/// (`polyA`), a query of two letters (`two`), a short one of 20 letters (`short`) and one of
/// 300 `N` followed by 400 letters (`mostlyN`).
pub fn repeat_queries(label: &str) -> TempFile {
    let genome = genome("LC738874.fasta");
    let mut text = Vec::new();
    let mut put = |title: String, seq: Vec<u8>| {
        push_record(&mut text, title.as_bytes(), &seq, seq.len());
    };
    for i in 0..24usize {
        let start = i * 11_000 + 137 * i;
        let len = 900 + (i * 1_531) % 3_600;
        let mut seq = genome[start..start + len].to_vec();
        if i % 3 == 0 {
            let at = len / 3;
            let unit: &[u8] = [b"CA".as_slice(), b"GAA", b"T", b"ACGGT"][(i / 3) % 4];
            let run: Vec<u8> = unit.iter().copied().cycle().take(180).collect();
            seq.splice(at..at, run);
        }
        if i % 4 == 0 {
            let at = len / 2;
            seq.splice(at..at, std::iter::repeat_n(b'N', 25));
            for byte in &mut seq[at + 40..at + 140] {
                *byte = byte.to_ascii_lowercase();
            }
        }
        put(format!("piece{i}"), seq);
    }
    put("polyA".into(), vec![b'A'; 700]);
    put("two".into(), b"AC".to_vec());
    put("short".into(), b"ACGTACGTACGTTTGACAGT".to_vec());
    let mut mostly_n = vec![b'N'; 300];
    mostly_n.extend_from_slice(&genome[5_000..5_400]);
    put("mostlyN".into(), mostly_n);
    let path = TempFile::keep_on_failure(label, "queries.fa");
    std::fs::write(&path, text).expect("write the queries");
    path
}

/// One search of [`repeat_queries`] against LC738868, `-outfmt 6` on standard output, with the
/// variables of [`PREVIOUS_DEFAULT`] and then `switches`. Returns the report and the standard error.
pub fn repeat_search(
    queries: &Path,
    extra: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(queries)
        .subject(fasta("LC738868.fasta"))
        .args(extra)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(PREVIOUS_DEFAULT)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// `count` pieces of LC738874 and Sakai in turn (200 to 2,599 letters, 50 to 80 letters per line,
/// every fifth one with a run of N and lower-case letters, number 17 without a title); `after`
/// gives the text that follows the piece of that number.
pub fn many_queries(count: usize, after: impl Fn(usize) -> &'static [u8]) -> Vec<u8> {
    let genomes = [genome("LC738874.fasta"), genome("Sakai.fna")];
    let mut text = Vec::new();
    for i in 0..count {
        let genome = &genomes[i % 2];
        let len = 200 + (i * 977) % 2_400;
        let start = (i * 7_919) % (genome.len() - len);
        let mut letters = genome[start..start + len].to_vec();
        if i % 5 == 0 {
            let at = len / 3;
            letters.splice(at..at, std::iter::repeat_n(b'N', 30));
            letters[at + 40..at + 120].make_ascii_lowercase();
        }
        let title = match i {
            17 => String::new(),
            _ => format!("piece{i} words of piece {i}"),
        };
        push_record(&mut text, title.as_bytes(), &letters, 50 + i % 31);
        text.extend_from_slice(after(i));
    }
    text
}

/// 300 short reads of LC738874, every third one with a changed letter in its middle, and
/// overlapping windows of 4,000 letters of the same genome, each a subject of its own: a read lies in
/// many of them.
pub struct ReadsAndWindows {
    pub reads: PathBuf,
    /// The windows as a FASTA file and as a database.
    pub windows: PathBuf,
    pub db: PathBuf,
    _dir: TempPath,
}

impl ReadsAndWindows {
    /// Reads of `shortest` to `shortest + 12` letters and `windows` windows.
    pub fn new(label: &str, shortest: usize, windows: usize) -> ReadsAndWindows {
        let dir = scratch(label);
        let genome = genome("LC738874.fasta");
        let mut text = Vec::new();
        for i in 0..300 {
            let len = shortest + i % 13;
            let mut read = genome[i * 27..i * 27 + len].to_vec();
            if i % 3 == 0 {
                let middle = &mut read[len / 2];
                *middle = if *middle == b'A' { b'C' } else { b'A' };
            }
            push_record(&mut text, format!("r{i}").as_bytes(), &read, len);
        }
        let reads = dir.join("reads.fna");
        std::fs::write(&reads, text).expect("write the reads");
        let mut text = Vec::new();
        for j in 0..windows {
            let window = &genome[j * 30..j * 30 + 4_000];
            push_record(&mut text, format!("w{j}").as_bytes(), window, 4_000);
        }
        let windows = dir.join("windows.fna");
        std::fs::write(&windows, text).expect("write the windows");
        let db = dir.join("windows");
        makeblastdb(&windows, "nucl", &db, &[]);
        ReadsAndWindows {
            reads,
            windows,
            db,
            _dir: dir,
        }
    }
}

/// The file `name` with `text`, in the directory of this process. nextest runs each test in a
/// process of its own, and a process that wrote a file again while another one's search read it
/// would cut its input.
pub fn process_file(name: &str, text: impl AsRef<[u8]>) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("blastn_inputs")
        .join(std::process::id().to_string());
    std::fs::create_dir_all(&dir).expect("work directory");
    let file = dir.join(name);
    std::fs::write(&file, text).expect("input file");
    file
}

/// `count` queries cut at even steps from LC738868, `length(i)` letters each: every third one from
/// the other strand, number 7 of each 40 with ten lower-case letters. Returns the file `<name>.fa`.
pub fn cut_queries(name: &str, count: usize, length: impl Fn(usize) -> usize) -> PathBuf {
    let subject = subject_letters();
    let step = (subject.len() - 40) / count;
    let mut text = Vec::new();
    for i in 0..count {
        let len = length(i);
        let mut letters = subject[i * step..i * step + len].to_vec();
        if i % 3 == 1 {
            letters = reverse_complement(&letters);
        }
        if i % 40 == 7 {
            letters[..10].make_ascii_lowercase();
        }
        push_record(&mut text, format!("{name}_{i}").as_bytes(), &letters, len);
    }
    process_file(&format!("{name}.fa"), text)
}

/// The letters of the subject LC738868 (306,008 bases, no ambiguity).
pub fn subject_letters() -> Vec<u8> {
    genome("LC738868.fasta").to_ascii_uppercase()
}

/// A file made once in this process: 600 24-mers of LC738868, then 200 queries of 18 to 30 letters,
/// then 20 more 24-mers (19,673 letters: a query block over 8000 letters takes the diagonal hash).
pub fn seed_queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| {
        cut_queries("short", 820, |i| match i {
            600..800 => 18 + (i * 7) % 13,
            _ => 24,
        })
    })
}

/// As [`seed_queries`], 100 24-mers (2,400 letters: a query block under 8000 letters takes the
/// diagonal array).
pub fn few_seed_queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| cut_queries("few", 100, |_| 24))
}

/// `length` pseudorandom bases (xorshift64, the lowest two bits); `seed` must not be 0.
pub fn random_bases(seed: u64, length: usize) -> Vec<u8> {
    let mut state = seed;
    (0..length)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state % 4) as usize]
        })
        .collect()
}

/// The first `bases` letters of the one-record file `tests/fasta/<name>` under its title, 60 letters
/// per line.
#[track_caller]
pub fn genome_start(name: &str, bases: usize) -> String {
    let (title, letters) = super::records(&fasta(name)).swap_remove(0);
    let mut text = Vec::new();
    push_record(
        &mut text,
        title.as_bytes(),
        &letters.as_bytes()[..bases],
        60,
    );
    String::from_utf8(text).expect("ASCII letters")
}

/// The inputs of the searches with a compressed lookup table (word sizes 5 to 7): the first 30
/// proteins of AP027131 and the first 150 of the related AP027133, and the first 30,000 and 60,000
/// bases of the two genomes.
pub struct RelatedGenomes {
    pub dir: TempPath,
    pub proteins: PathBuf,
    pub subjects: PathBuf,
    pub genome: PathBuf,
    pub subject_genome: PathBuf,
}

impl RelatedGenomes {
    pub fn new(label: &str) -> RelatedGenomes {
        let dir = scratch(label);
        let write = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).expect("write an input");
            path
        };
        let proteins = super::first_records(&fasta("AP027131.faa"), 30);
        let subjects = super::first_records(&fasta("AP027133.faa"), 150);
        RelatedGenomes {
            proteins: write("proteins.faa", proteins),
            subjects: write("subjects.faa", subjects),
            genome: write("genome.fna", genome_start("AP027131.fasta", 30_000)),
            subject_genome: write("subject_genome.fna", genome_start("AP027133.fasta", 60_000)),
            dir,
        }
    }
}

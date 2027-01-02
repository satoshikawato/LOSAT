//! The profile databases of `tests/db_search/rps/`, which are stored compressed, and what the tests
//! that make sequences for them share.

use std::io::Read as _;
use std::path::{Path, PathBuf};

use super::{crate_dir, nucl::Prng, test_file};

/// The sequences of the three profiles of `rps_mini` (CDD:101, CDD:102, CDD:103).
pub const RPS_MINI: [&str; 3] = [
    "MQLILSHHLTMAGRVELVTGPMFAGKSTYLKNIYQQENGGNKHCLFVKHSLETRYGCGTGTIVTHAGEVIEGCTTVSSIKELISVLPEVVDVILIDEGQFFTDLVLVNRLADKGKRIVIAALDGTSDQQMFSPIHKLLPYTNSIVKLASKCMICKIDTKEAPFTVRFGNDNDNNVICVGGAEMYAAACRD",
    "IFNVSVKKVSQGGDKRRGAAAIYISDWHLDVKDFIDCRKNAGNEDLRTRDLFPAIWVSDLFMERVKAGKNWSLMCPHECPGLSDVHGEEFKALYEKYEAEGKGKEVVKARALFDQINSARIETGTPYVCFKDTINRKSNQENVGIIKSSNLCTEIVQYSDSEETAVCNLASIAVNKFVKY",
    "HRQIMQLRDRLVLEKMKNKTTDSLLLLDVIDECNQIVLSEYRPIDIAVASWKNSNSNRQTPITRIEESLGLRFIENLDAEKTNNKTWCTNTSPNMNVTAAGMDYFPEIVCDINMQFAAKVNDDMHIAPASLEYMLQVLPIMLIDRPYIGAHITAGKCRTLEDILSELEKDFSVEKDEEIIRTHWTFKGQK",
];

/// The standard genetic code in NCBI's order (`TCAG` for each base of the codon).
pub const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
pub const BASES: &[u8; 4] = b"TCAG";
pub const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// A number below `end`, from bit 33 of the next number: the frozen NCBI rows of the sequences made
/// here belong to these numbers, not to those of `Prng::below`.
pub fn below(prng: &mut Prng, end: usize) -> usize {
    (prng.next() >> 33) as usize % end
}

/// The bytes of the database file `name`, such as `rps_mini.rps`.
#[track_caller]
pub fn inflated(name: &str) -> Vec<u8> {
    let path = test_file(&format!("db_search/rps/{name}.gz"));
    let file =
        std::fs::File::open(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    let mut bytes = Vec::new();
    flate2::read::GzDecoder::new(file)
        .read_to_end(&mut bytes)
        .expect("inflate a database file");
    bytes
}

/// Writes every file of the database `name` into `dir` and gives its path there.
#[track_caller]
pub fn inflate_database(name: &str, dir: &Path) -> PathBuf {
    inflate_without(name, None, dir);
    dir.join(name)
}

/// Writes the files of the database `name` into `dir`, without those whose names end with `left_out`.
#[track_caller]
fn inflate_without(name: &str, left_out: Option<&str>, dir: &Path) {
    let mut files = 0;
    for entry in std::fs::read_dir(test_file("db_search/rps")).expect("read db_search/rps") {
        let file = entry.expect("a directory entry").file_name();
        let file = file.to_str().expect("a UTF-8 name");
        if let Some(plain) = file.strip_suffix(".gz") {
            if plain.split_once('.').is_some_and(|(stem, _)| stem == name)
                && !left_out.is_some_and(|end| plain.ends_with(end))
            {
                std::fs::write(dir.join(plain), inflated(plain)).expect("write a database file");
                files += 1;
            }
        }
    }
    assert!(files > 0, "no files of {name}");
}

/// The databases of a case's `{rps:NAMES[-EXT]}` in the new folder `dir/rpsdb`, whose path it gives:
/// NAMES (separated by `+`) are databases of `tests/db_search/rps`, written without their files of
/// extension EXT (`-aux`: no `.aux` file); a NAME with a `/` is a file of `LOSAT/` copied there (an
/// alias file, or a file in place of one left out).
#[track_caller]
pub fn databases(spec: &str, dir: &Path) -> PathBuf {
    let (names, left_out) = match spec.split_once('-') {
        Some((names, extension)) => (names, Some(format!(".{extension}"))),
        None => (spec, None),
    };
    let target = dir.join("rpsdb");
    std::fs::create_dir_all(&target).expect("the databases' folder");
    for name in names.split('+') {
        if name.contains('/') {
            let file = crate_dir().join(name);
            let copy = target.join(file.file_name().expect("a file name"));
            std::fs::copy(&file, copy).unwrap_or_else(|error| panic!("copy {name}: {error}"));
        } else {
            inflate_without(name, left_out.as_deref(), &target);
        }
    }
    target
}

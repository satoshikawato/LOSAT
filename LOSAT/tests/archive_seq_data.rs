//! The nucleotide `Seq-data` of the BLAST archive (outfmt 11) and of the search strategy file
//! (`-export_search_strategy`), packed four letters a byte (`ncbi2na`) or two (`ncbi4na`)
//! (`src/report/archive/bioseq.rs`).
//!
//! The property under test is that every query and subject comes back from both files letter for
//! letter, in upper case, as `ncbi2na` when it holds only A, C, G and T and else as `ncbi4na`:
//! BLASTN and TBLASTX with `-subject`, whose queries and subjects are all Bioseqs of the archive, of
//! lengths 1 to 9 around each group of four letters and longer, in upper and lower case
//! (`-lcase_masking`), with ambiguity codes.

use crate::support::nucl::random_bases;
use crate::support::{losat, scratch, write_fasta, LosatCommand};

/// The coding and the letters of every nucleotide `Seq-data` of `text` (ASN.1 text), in its order.
fn nucleotide_seq_data(text: &str) -> Vec<(&str, String)> {
    text.match_indices("seq-data ncbi")
        .map(|(at, _)| {
            let (_, length) = text[..at].rsplit_once("length ").expect("a length");
            let length = length.trim_end().trim_end_matches(',');
            let length = length.parse::<usize>().expect("the length");
            let (coding, rest) = text[at + "seq-data ".len()..]
                .split_once(" '")
                .expect("the coding");
            let (hex, _) = rest.split_once("'H").expect("the end of the data");
            let digits = hex.chars().filter_map(|digit| digit.to_digit(16));
            let codes: Vec<u32> = match coding {
                "ncbi2na" => digits.flat_map(|two| [two >> 2, two & 3]).collect(),
                _ => digits.collect(),
            };
            let letters: &[u8] = match coding {
                "ncbi2na" => b"ACGT",
                "ncbi4na" => b"-ACMGRSVTWYHKDBN",
                other => panic!("{other}"),
            };
            let letter = |code: u32| char::from(letters[code as usize]);
            (coding, codes.into_iter().map(letter).take(length).collect())
        })
        .collect()
}

#[test]
fn the_archive_and_the_strategy_file_hold_the_letters_of_every_record() {
    let dir = scratch("losat-archive-seq-data");
    let long = random_bases(7, 403);
    let mut lower = long.clone();
    lower[100..161].make_ascii_lowercase();
    let mut ambiguous = long.clone();
    for (at, letter) in [
        (0, b'N'),
        (41, b'R'),
        (77, b'M'),
        (99, b's'),
        (123, b'W'),
        (150, b'B'),
        (181, b'd'),
        (202, b'y'),
        (250, b'H'),
        (301, b'V'),
        (402, b'K'),
    ] {
        ambiguous[at] = letter;
    }
    let mut queries: Vec<(String, Vec<u8>)> = (1..=9)
        .map(|length| {
            (
                format!("short{length}"),
                random_bases(length as u64, length),
            )
        })
        .collect();
    queries.push(("short_n".to_string(), b"ACGNT".to_vec()));
    queries.push(("long".to_string(), long.clone()));
    queries.push(("lower".to_string(), lower.clone()));
    queries.push(("ambiguous".to_string(), ambiguous.clone()));
    let subjects = [
        (
            "s_long",
            [random_bases(3, 50), long.clone(), random_bases(5, 51)].concat(),
        ),
        ("s_lower", lower),
        ("s_ambiguous", ambiguous),
    ];
    let query = dir.join("q.fa");
    let subject = dir.join("s.fa");
    write_fasta(query.clone(), &queries, 60);
    write_fasta(subject.clone(), &subjects, 60);
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let expected: Vec<(&str, String)> = queries
        .iter()
        .map(|(_, letters)| letters)
        .chain(subjects.iter().map(|(_, letters)| letters))
        .map(|letters| {
            let letters = String::from_utf8(letters.to_ascii_uppercase()).unwrap();
            let two_bit = letters.chars().all(|letter| "ACGT".contains(letter));
            (if two_bit { "ncbi2na" } else { "ncbi4na" }, letters)
        })
        .collect();
    for program in ["blastn", "tblastx"] {
        let strategy = dir.join(format!("{program}.asn"));
        let run = losat()
            .args([program, "-query", query, "-subject", subject])
            .args(["-lcase_masking", "-outfmt", "11", "-num_threads", "1"])
            .args(["-export_search_strategy", strategy.to_str().unwrap()])
            .run();
        assert_eq!(run.code, Some(0), "{program}: {}", run.stderr);
        assert_eq!(nucleotide_seq_data(&run.text()), expected, "{program}");
        let strategy = std::fs::read_to_string(&strategy).expect("read the strategy file");
        assert_eq!(
            nucleotide_seq_data(&strategy),
            expected,
            "{program}: the strategy file"
        );
    }
}

use super::acc_info::names::{ACC_INFO_NAMES, F_FALLBACK};
use super::*;
use crate::seqid::model::{Dbtag, ObjectId};

fn fnv1a64(data: &[u8]) -> u64 {
    data.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3)
    })
}

/// The guide knows every type name (no value is a fallback), a special is read only for a prefix or
/// wildcard that says so, and the masks are of the characters that `matches_wildcard` reads.
#[test]
fn the_tables_hold_what_the_lookups_read() {
    let values = PREFIXES
        .iter()
        .map(|row| row.1)
        .chain(WILDCARDS.iter().map(|row| row.1))
        .chain(SMALL_SPECIALS.iter().map(|row| row.1))
        .chain(BIG_SPECIALS.iter().map(|row| row.2));
    for value in values {
        assert_eq!(value & F_FALLBACK, 0, "{value:#x}");
        assert_ne!(name_of(value & !F_SPECIALS), "?", "{value:#x}");
    }
    assert!(WILDCARDS
        .iter()
        .flat_map(|(mask, _)| mask)
        .all(|&c| c.is_ascii_uppercase() || matches!(c, b'_' | b'?' | 0)));
    for format in &FORMATS {
        let letters = (format.fmt >> 16) as usize;
        let small = SMALL_SPECIALS[format.small_specials.clone()].iter();
        let big = BIG_SPECIALS[format.big_specials.clone()].iter();
        for key in small
            .map(|row| &row.0[..letters])
            .chain(big.map(|row| &row.0[..letters]))
        {
            assert_ne!(find(format.fmt, key) & F_SPECIALS, 0, "{key:?}");
        }
    }
}

/// `CSeq_id::IdentifyAccession` answers as NCBI BLAST+ 2.17.0's own library does (the file says how
/// it was made). The tables come from a script that models NCBI's loading; these answers do not.
#[test]
fn accessions_get_the_values_that_ncbi_gives() {
    let answers = include_str!("../../../tests/accguide/ncbi_answers.tsv");
    let mut read = 0;
    for line in answers.lines().filter(|line| !line.starts_with('#')) {
        let (accession, value) = line.split_once('\t').expect("<accession> TAB <value>");
        let value = AccInfo::from_str_radix(value, 16).expect("a value in hexadecimal");
        let got = identify_accession(accession.as_bytes(), parse_flags::ANY_RAW, &mut |_| {});
        assert_eq!(format!("{got:08x}"), format!("{value:08x}"), "{accession}");
        read += 1;
    }
    assert_eq!(read, 964);
}

/// `x_InitGeneral`: the databases of nucleotide sequences, in any case; any other is `eAcc_general`.
#[test]
fn general_databases_have_ncbi_s_types() {
    for (db, expected) in [
        ("SRA", GENERAL_NUC),
        ("sra", GENERAL_NUC),
        ("ti", GENERAL_NUC),
        ("TR_ASSM_CH", GENERAL_NUC),
        ("trace_assm", GENERAL_NUC),
        ("Trace_Chgr", GENERAL_NUC),
        ("TRACE", GENERAL),
        ("SRA2", GENERAL),
        ("CDD", GENERAL),
        ("", GENERAL),
    ] {
        let id = ParsedSeqId::General(Dbtag {
            db: db.as_bytes().to_vec(),
            tag: ObjectId::Str(b"1".to_vec()),
        });
        let got = identify_seq_id(&id, parse_flags::ANY_RAW, &mut |_| {});
        assert_eq!(got, expected, "{db:?}");
    }
}

fn ident(acc: &str) -> AccInfo {
    identify_accession(
        acc.as_bytes(),
        parse_flags::RAW_TEXT | parse_flags::FALLBACK_OK,
        &mut |w| panic!("unexpected warning {w:?}"),
    )
}

fn name_of(info: AccInfo) -> &'static str {
    ACC_INFO_NAMES
        .iter()
        .find(|(_, value)| *value == info)
        .map(|(name, _)| *name)
        .unwrap_or("?")
}

/// Accessions and the types the guide's lines give them (the rule or special quoted).
#[test]
fn accessions_get_the_types_of_the_guide() {
    for (acc, expected) in [
        ("XP_011520000.1", "refseq_prot_predicted"), // 3+9 XP_ refseq_prot_predicted
        ("NP_000549", "refseq_prot"),                // 3+6 NP_ refseq_prot
        ("NC_000913.3", "refseq_chromosome"),        // 3+6 NC_ refseq_chromosome
        ("WP_000000001.1", "refseq_unique_prot"),    // 3+9 WP_ refseq_unique_prot
        ("P69906", "swissprot"),                     // x_IdentifyAccession
        ("A0A024R161", "swissprot"),
        ("1ABC", "pdb"),
        ("1ABC_A", "pdb"),
        ("1234567A", "prf"),
        ("N00001", "gb_embl"),     // special N00001 gb_embl
        ("N00006", "gb_ddbj"),     // special N00006 gb_ddbj
        ("F38006", "embl_dirsub"), // special F38006 embl_dirsub
        ("L48736", "gb_gss"),      // special L48736-L48796 gb_gss
        ("L48796", "gb_gss"),
        ("AAA12345", "gb_prot"),   // 3+5 A?? gb_prot
        ("CAA12345", "embl_prot"), // 3+5 C?? embl_prot * (no special)
        ("BAA12345", "ddbj_prot"), // 3+5 B?? ddbj_prot
        ("UNIREF50_A0A5A9P0L4", "unknown"),
        ("CHR1", "unknown"),
        ("123456", "unknown"), // no fParse_RawGI
        ("NC_000914.1:1-50", "unknown"),
    ] {
        assert_eq!(name_of(ident(acc)), expected, "{acc}");
    }
    assert_eq!(
        identify_accession(b"123456", parse_flags::ANY_RAW, &mut |_| {}),
        GI
    );
}

#[test]
fn wildcards_match_as_ncbi_s() {
    assert!(matches_wildcard(b"ABC", b"A??"));
    assert!(matches_wildcard(b"A1C", b"A??"));
    assert!(matches_wildcard(b"A?C", b"A??"));
    assert!(!matches_wildcard(b"ABC", b"B??"));
    assert!(!matches_wildcard(b"AB\0", b"A??"));
    assert!(!matches_wildcard(b"AB_", b"A??"));
    assert!(matches_wildcard(b"AB_", b"??_"));
    assert!(!matches_wildcard(b"ABCD", b"A??"));
    assert!(!matches_wildcard(b"AB", b"A??"));
}

/// The ranges of a small special, from every block.
fn all_ranges(blocks: &Range<u16>) -> Vec<(u32, u32)> {
    RANGE_BLOCKS[usize::from(blocks.start)..usize::from(blocks.end)]
        .iter()
        .flat_map(ranges)
        .collect()
}

/// FNV-1a 64 of every format, key, value and range of the tables, each list after its length, each
/// item after its length in bytes (`make_accguide.py` writes the same stream).
fn fingerprint() -> u64 {
    let mut bytes = Vec::new();
    let mut put = |data: &[u8]| {
        bytes.extend_from_slice(&(data.len() as u32).to_le_bytes());
        bytes.extend_from_slice(data);
    };
    let count = |n: usize| (n as u32).to_le_bytes();
    put(&count(FORMATS.len()));
    for format in &FORMATS {
        let letters = (format.fmt >> 16) as usize;
        let size = normal_size(format.fmt);
        put(&format.fmt.to_le_bytes());
        put(&count(format.prefixes.len()));
        for (key, value) in &PREFIXES[format.prefixes.clone()] {
            put(&key[..letters]);
            put(&value.to_le_bytes());
        }
        put(&count(format.wildcards.len()));
        for (key, value) in &WILDCARDS[format.wildcards.clone()] {
            put(&key[..letters]);
            put(&value.to_le_bytes());
        }
        put(&count(format.big_specials.len()));
        for (last, first, value) in &BIG_SPECIALS[format.big_specials.clone()] {
            put(&last[..size]);
            put(&first[..size]);
            put(&value.to_le_bytes());
        }
        let options = &SMALL_SPECIALS[format.small_specials.clone()];
        put(&count(options.chunk_by(|a, b| a.0 == b.0).count()));
        for of_key in options.chunk_by(|a, b| a.0 == b.0) {
            put(&of_key[0].0[..letters]);
            put(&count(of_key.len()));
            for (_, value, blocks) in of_key {
                let ranges = all_ranges(blocks);
                put(&value.to_le_bytes());
                put(&count(ranges.len()));
                for (left, right) in ranges {
                    put(&left.to_le_bytes());
                    put(&right.to_le_bytes());
                }
            }
        }
    }
    fnv1a64(&bytes)
}

/// The fingerprint of NCBI's built-in guide, as `make_accguide.py` prints it: run it again when the
/// guide or a value changes. LOSAT's own port of `SAccGuide`'s loading, which read the guide's lines
/// at run time until 2026-12-28 (last in 547817c670), gave the same one.
const GUIDE_FINGERPRINT: u64 = 0xe9e2_88a9_4ded_e627;

/// The tables hold NCBI's guide, entry for entry, in the order that the lookups search.
#[test]
fn the_tables_have_ncbi_s_fingerprint() {
    assert_eq!(fingerprint(), GUIDE_FINGERPRINT);
    assert!(FORMATS.is_sorted_by(|a, b| a.fmt < b.fmt));
    for format in &FORMATS {
        assert!(PREFIXES[format.prefixes.clone()].is_sorted_by(|a, b| a.0 < b.0));
        assert!(SMALL_SPECIALS[format.small_specials.clone()].is_sorted_by(|a, b| a.0 <= b.0));
        assert!(BIG_SPECIALS[format.big_specials.clone()].is_sorted_by(|a, b| a.0 < b.0));
    }
    // Each option's ranges are in order over its blocks, and each block is of one option.
    let mut next = 0;
    for (key, _, blocks) in &SMALL_SPECIALS {
        assert_eq!(blocks.start, next, "{key:?}");
        assert!(blocks.start < blocks.end, "{key:?}");
        next = blocks.end;
        assert!(all_ranges(blocks).is_sorted_by(|a, b| a.0 <= a.1 && a.1 + 1 < b.0));
    }
    assert_eq!(usize::from(next), RANGE_BLOCKS.len());
    assert_eq!(
        RANGE_BLOCKS.as_flattened().len(),
        include_bytes!("ranges.bin").len()
    );
}

/// `Find` answers from the ranges: at both ends of every range of every small special and next to
/// them, the first option of the key that holds the bit, else the value of the prefix; and at both
/// ends of every big special.
#[test]
fn lookups_find_every_special_at_its_ends() {
    let mut lookups = 0usize;
    for format in &FORMATS {
        let letters = (format.fmt >> 16) as usize;
        let digits = (format.fmt & 0xffff) as usize;
        let options = &SMALL_SPECIALS[format.small_specials.clone()];
        for of_key in options.chunk_by(|a, b| a.0 == b.0) {
            let key = &of_key[0].0[..letters];
            let of_prefix = find(format.fmt, key);
            let of_key: Vec<_> = of_key
                .iter()
                .map(|(_, value, blocks)| (*value, all_ranges(blocks)))
                .collect();
            for &(left, right) in of_key.iter().flat_map(|(_, ranges)| ranges) {
                for bit in [left.wrapping_sub(1), left, right, right + 1] {
                    if u64::from(bit) >= 10u64.pow(digits as u32) {
                        continue;
                    }
                    let holds = |ranges: &Vec<(u32, u32)>| {
                        let place = ranges.partition_point(|range| range.1 < bit);
                        ranges.get(place).is_some_and(|range| range.0 <= bit)
                    };
                    let expected = of_key
                        .iter()
                        .find(|(_, ranges)| holds(ranges))
                        .map_or(of_prefix, |(value, _)| *value);
                    let mut acc = key.to_vec();
                    acc.extend_from_slice(format!("{bit:0digits$}").as_bytes());
                    assert_eq!(
                        find(format.fmt, &acc),
                        expected,
                        "{}",
                        String::from_utf8_lossy(&acc)
                    );
                    lookups += 1;
                }
            }
        }
        let size = normal_size(format.fmt);
        for (last, first, value) in &BIG_SPECIALS[format.big_specials.clone()] {
            assert_eq!(find(format.fmt, &first[..size]), *value);
            assert_eq!(find(format.fmt, &last[..size]), *value);
            lookups += 2;
        }
    }
    assert!(lookups > 1_500_000, "{lookups}");
}

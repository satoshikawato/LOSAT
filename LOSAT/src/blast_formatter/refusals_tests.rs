//! The list of blast_formatter's refusals: the formats it writes are not refused, every other
//! format of NCBI's blast_formatter is, and the texts are LOSAT's (no NCBI footer).

use super::*;

#[test]
fn the_written_formats_are_not_refused() {
    for number in WRITTEN_FORMATS {
        assert_eq!(output_format(number), None, "{number}");
    }
    for number in NCBI_FORMATS {
        assert_eq!(
            output_format(number).is_none(),
            WRITTEN_FORMATS.contains(&number),
            "{number}"
        );
    }
}

#[test]
fn the_documented_refusals_are_one_of_each_kind() {
    let documented = documented();
    assert_eq!(documented[0], Refusal::Rid);
    let formats: Vec<i32> = documented
        .iter()
        .filter_map(|refusal| match refusal {
            Refusal::OutputFormat(number) => Some(*number),
            _ => None,
        })
        .collect();
    assert!(formats.is_empty(), "{formats:?}");
    assert!(documented.contains(&Refusal::FatalMessage));
    assert!(documented.contains(&Refusal::SeqLocQuery));
    for refusal in &documented {
        assert!(!refusal.manual_words().is_empty(), "{refusal:?}");
    }
}

#[test]
fn the_texts_are_losat_s() {
    assert_eq!(
        Refusal::OutputFormat(19).reason(),
        "output format 19 is not supported by LOSAT's BLAST_FORMATTER (it writes 0, 1, 2, 3, 4, \
         5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18 and 20)"
    );
    assert_eq!(
        Refusal::Rid.reason(),
        "-rid (the results of a search on NCBI's servers) is not supported by LOSAT's \
         BLAST_FORMATTER"
    );
    assert_eq!(
        Refusal::Database("nt".to_string()).reason(),
        "the database 'nt' of the BLAST archive cannot be opened here; NCBI BLAST+ then asks \
         NCBI's servers for its sequences, which is not supported by LOSAT's BLAST_FORMATTER"
    );
    assert_eq!(
        Refusal::NotInDatabase {
            database: "in/db/s3gb".to_string(),
            id: "gb|U00096.3|".to_string(),
        }
        .reason(),
        "the Seq-id 'gb|U00096.3|' of the BLAST archive is not in the database 'in/db/s3gb'; \
         NCBI BLAST+ then asks NCBI's servers for its sequence, which is not supported by \
         LOSAT's BLAST_FORMATTER"
    );
    // A table row of a local or SRA Seq-id that nothing holds: NCBI's table follows a null
    // pointer at its accession (its other formats write the subject as an empty Bioseq handle).
    assert_eq!(
        Refusal::NotCovered {
            format: TABULAR_FORMATS,
            what: crate::blast_formatter::tabular::NO_BIOSEQ_ROW.to_string(),
        }
        .reason(),
        "the tabular output formats (6, 7, 10 and 20) of a BLAST archive with a row of a local \
         or SRA subject Seq-id that neither the request nor the database holds (NCBI BLAST+ \
         follows a null pointer at its accession fields; LOSAT does not write the other tables \
         yet) are not supported by LOSAT's BLAST_FORMATTER"
    );
    // A refusal travels as an error to `catch_all`, which writes its reason.
    let error: anyhow::Error = Refusal::FatalMessage.into();
    assert_eq!(format!("{error:#}"), Refusal::FatalMessage.reason());
    for refusal in documented() {
        let reason = refusal.reason();
        assert!(reason.contains("LOSAT's BLAST_FORMATTER"), "{reason}");
        assert!(!reason.contains("user manual"), "{reason}");
    }
}

#[test]
fn one_format_is_and_several_formats_are_not_covered() {
    let one = Refusal::NotCovered {
        format: ORGANISM_FORMAT,
        what: "discontinuous Seq-aligns".to_string(),
    };
    assert_eq!(
        one.reason(),
        "the organism report (18) of a BLAST archive with discontinuous Seq-aligns is not \
         supported by LOSAT's BLAST_FORMATTER"
    );
    let several = Refusal::NotCovered {
        format: TABULAR_FORMATS,
        what: "x".to_string(),
    };
    assert!(several.reason().contains("with x are not supported"));
    assert_eq!(one.manual_words(), "organism report");
    assert_eq!(
        Refusal::NotCovered {
            format: SAM_FORMAT,
            what: String::new(),
        }
        .manual_words(),
        "SAM output format"
    );
}

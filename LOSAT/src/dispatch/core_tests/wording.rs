//! The test of LOSAT's refusals of a punctuation-only title against `wording`'s rule that LOSAT's
//! texts name nothing of NCBI's C++ Toolkit: it renders them from their producers, the programs'
//! among them (BLASTP's check of the shown subjects' titles, the pairwise format's check of a
//! record's title).
//!
//! No NCBI counterpart: test plumbing.

// The predicate of the names of NCBI's Toolkit (`names_internals`), which `wording`'s tests
// use too.
#[path = "../../../tests/toolkit_names_support/mod.rs"]
mod toolkit_names_support;
use toolkit_names_support::names_internals;

// LOSAT's own refusals of a punctuation-only title (the sites that previously named NCBI's
// `x_CleanAndCompress`) are rendered from their live producers and checked by the same
// `names_internals` predicate as `wording`'s `frozen_messages_name_no_internals_of_ncbis_toolkit`.
// None of them has a frozen `.err` file, so this test pins them directly without scanning
// comments.
#[test]
fn punctuation_title_refusals_name_no_internals_of_ncbis_toolkit() {
    use std::sync::Arc;

    use crate::algorithm::blastp::blast_engine::check_shown_subject_titles;
    use crate::blast_formatter::check_bioseq_record_title;
    use crate::blastinput::database::{
        check_shown_parsed_subject, check_shown_protein_title, tabular_subject_id,
    };
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::record::FastaRecord;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::report::db_subject::{check_pairwise_records, ParsedSubject};
    use crate::report::defline::{database_subject_id, BioseqFacts, SourceTaxname};
    use crate::report::serial::asn_types::table::member;
    use crate::report::serial::asn_types::Value;
    use crate::report::tax_report::{generated_title as tax_generated_title, TaxTitle};
    use crate::seqdb::Oid;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ObjectId, ParsedSeqId, TextseqId};
    use crate::writedb::asn_defline::{
        generate_asn_bioseq_title, no_ref_chain, BioseqShape, TitleBioseq, TitleFlags,
    };
    use crate::writedb::WriteDbError;

    let punct = b", ,";
    let gb_id = ParsedSeqId::Genbank(TextseqId {
        name: None,
        accession: Some(b"AF000050".to_vec()),
        release: None,
        version: Some(1),
    });
    let subject_local = ParsedSeqId::Local(ObjectId::Str(b"Subject_1".to_vec()));
    let make_parsed = |id: ParsedSeqId| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![BlastDefline {
                title: Some(punct.to_vec()),
                ids: vec![id],
                ..BlastDefline::default()
            }],
            utf8: false,
        })
        .unwrap()
    };

    let mut rendered: Vec<(&str, String)> = Vec::new();
    rendered.push((
        "report::defline::database_subject_id",
        database_subject_id(punct, &BioseqFacts::default(), true)
            .unwrap_err()
            .to_string(),
    ));
    rendered.push((
        "blastinput::database::tabular_subject_id",
        tabular_subject_id(
            punct,
            &SourceTaxname::default(),
            Oid::of_unrestricted(4),
            true,
            "BLASTP",
        )
        .unwrap_err()
        .to_string(),
    ));
    rendered.push((
        "report::db_subject::ParsedSubject::tabular_ids",
        make_parsed(subject_local)
            .tabular_ids(true)
            .unwrap_err()
            .to_string(),
    ));
    let tax_reason = match tax_generated_title(punct, true, &BioseqFacts::default()) {
        TaxTitle::Refused { reason, .. } => reason,
        other => panic!("expected TaxTitle::Refused, got {other:?}"),
    };
    rendered.push(("report::tax_report::generated_title", tax_reason));
    let record = FastaRecord::new("Subject_1", punct, b"ACDEFGHIK");
    rendered.push((
        "algorithm::blastp::blast_engine::check_shown_subject_titles",
        check_shown_subject_titles([0], &[record])
            .unwrap_err()
            .to_string(),
    ));
    let parsed_db = make_parsed(gb_id.clone());
    rendered.push((
        "blastinput::database::check_shown_parsed_subject",
        check_shown_parsed_subject(
            &parsed_db,
            true,
            false,
            || Oid::of_unrestricted(4),
            "BLASTP",
        )
        .unwrap_err()
        .to_string(),
    ));
    rendered.push((
        "blastinput::database::check_shown_protein_title",
        check_shown_protein_title(punct, || Oid::of_unrestricted(4), "BLASTP")
            .unwrap_err()
            .to_string(),
    ));
    let believed = BelievedIds::new(vec![gb_id.clone()], SeqLocStrand::Unknown);
    let parsed_record = Arc::new(ParsedSubject::of_record(&believed, punct));
    rendered.push((
        "report::db_subject::check_pairwise_records",
        check_pairwise_records(&[Some(parsed_record)], true, "BLASTP")
            .unwrap_err()
            .to_string(),
    ));
    rendered.push((
        "blast_formatter::pairwise::check_bioseq_record_title",
        check_bioseq_record_title(
            &crate::report::defline::BioseqTitles::new(
                crate::report::defline::generate_defline(punct, true, false),
                crate::report::defline::generate_defline(punct, true, true),
            ),
            true,
        )
        .unwrap_err()
        .to_string(),
    ));
    let descr = [Value::Choice(
        u16::try_from(member::seqdesc::TITLE.index()).unwrap(),
        Box::new(Value::Str(punct.to_vec())),
    )];
    let inst = Value::Sequence(Vec::new());
    let mut noop_warn = |_: &[u8]| {};
    let asn_msg = match generate_asn_bioseq_title(
        0,
        &TitleBioseq {
            ids: &[gb_id],
            bio_descr: &descr,
            ancestors: &[],
            inst: &inst,
            shape: BioseqShape {
                is_aa: true,
                is_na: false,
                repr: 2,
                length: 10,
            },
            refs: &no_ref_chain,
            flags: TitleFlags::default(),
        },
        None,
        &mut noop_warn,
    ) {
        Err(WriteDbError::Unsupported(message)) => message,
        other => panic!("expected WriteDbError::Unsupported, got {other:?}"),
    };
    rendered.push(("writedb::asn_defline::generate_asn_bioseq_title", asn_msg));

    let offenders: Vec<String> = rendered
        .iter()
        .filter(|(_, message)| names_internals(message.as_bytes()))
        .map(|(site, message)| format!("{site}: {message}"))
        .collect();
    assert!(
        offenders.is_empty(),
        "LOSAT refusal names NCBI's C++ Toolkit (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES \
         exception 12):\n{}",
        offenders.join("\n")
    );
}

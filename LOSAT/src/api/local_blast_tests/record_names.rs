//! The library's HSP records (`HspRecord`) where the reports write another record than the
//! subject's own: a query that NCBI's scope finds for the subject, or a holder of the query's
//! batch. The id and length are those of the table's row; the rest stays the alignment's.

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-842

use super::support::{temp_path, TempFasta};
use crate::api::{run_batches, run_collect, validate, HspRecord, Inputs, Program};

/// The table whose rows the records are compared with: LOSAT writes it also where it refuses the
/// fields that read a found query's letters (`pident`, `sstart`).
const TABLE: &str = "6 qseqid saccver slen evalue";

/// The records of `run_collect` of the search `options` of `query` (FASTA) in `subject` (a
/// database's name, else FASTA), each checked against its row of `TABLE`: beside a second table,
/// and as `run_batches` gives them (`batches`: not where a later call would not see the queries
/// before).
fn records_of_the_rows(
    program: Program,
    options: &[&str],
    query: &[u8],
    subject: Result<&str, &[u8]>,
    batches: bool,
) -> Vec<HspRecord> {
    let search = validate(program, options).unwrap();
    let letters = subject.err().unwrap_or_default();
    let (queries, subjects) = crate::api::read_inputs(&search, query, letters).unwrap();
    let inputs = match subject {
        Ok(database) => Inputs::database(&queries, database),
        Err(_) => Inputs::new(&queries, &subjects),
    };
    let outcome = run_collect(&search, inputs, &[TABLE]).unwrap();
    let table = String::from_utf8(outcome.reports[0].bytes.clone()).unwrap();
    let shown = |records: &[HspRecord]| -> Vec<String> {
        let name = |id: &crate::api::Id| id.to_string_lossy().into_owned();
        records
            .iter()
            .map(|record| {
                let (query, subject) = (name(&record.query_id), name(&record.subject_id));
                format!("{query}\t{subject}\t{}", record.subject_length)
            })
            .collect()
    };
    let rows: Vec<String> = table
        .lines()
        .map(|row| row.rsplit_once('\t').unwrap().0.to_owned())
        .collect();
    assert!(!rows.is_empty(), "{program:?} {options:?}: no row");
    assert_eq!(shown(&outcome.hsps), rows, "{program:?} {options:?}");
    let two = run_collect(&search, inputs, &[TABLE, "6 qseqid evalue"]).unwrap();
    assert_eq!(
        two.hsps, outcome.hsps,
        "{program:?} {options:?}: two formats"
    );
    if batches {
        let batched: Vec<HspRecord> = run_batches(&search, inputs)
            .unwrap()
            .flat_map(|batch| batch.unwrap().hsps)
            .collect();
        assert_eq!(
            shown(&batched),
            rows,
            "{program:?} {options:?}: run_batches"
        );
    }
    outcome.hsps
}

/// `record` without the subject's id and length.
fn unnamed(mut record: HspRecord) -> HspRecord {
    record.subject_id = record.query_id.clone();
    record.subject_length = 0;
    record
}

/// Two proteins of 200 and 210 letters that differ in every fourth of the first 200, and their
/// genes, one codon per amino acid.
fn two_genes() -> [(&'static str, Vec<u8>, Vec<u8>); 2] {
    const LETTERS: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = 20_261_230_u64;
    let mut letter = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        LETTERS[(state >> 33) as usize % LETTERS.len()]
    };
    let first: Vec<u8> = (0..200).map(|_| letter()).collect();
    let mut second = first.clone();
    for at in (3..200).step_by(4) {
        second[at] = letter();
    }
    second.extend((0..10).map(|_| letter()));
    [("geneA", first), ("geneB", second)].map(|(name, protein)| {
        let gene = back_translated(&protein);
        (name, protein, gene)
    })
}

/// A nucleotide sequence that codes for `protein`.
fn back_translated(protein: &[u8]) -> Vec<u8> {
    const CODONS: &[(u8, &[u8; 3])] = &[
        (b'A', b"GCT"),
        (b'C', b"TGC"),
        (b'D', b"GAT"),
        (b'E', b"GAA"),
        (b'F', b"TTC"),
        (b'G', b"GGA"),
        (b'H', b"CAT"),
        (b'I', b"ATC"),
        (b'K', b"AAG"),
        (b'L', b"CTG"),
        (b'M', b"ATG"),
        (b'N', b"AAC"),
        (b'P', b"CCA"),
        (b'Q', b"CAG"),
        (b'R', b"CGT"),
        (b'S', b"TCA"),
        (b'T', b"ACC"),
        (b'V', b"GTT"),
        (b'W', b"TGG"),
        (b'Y', b"TAC"),
    ];
    let codon = |letter: &u8| *CODONS.iter().find(|(one, _)| one == letter).unwrap().1;
    protein.iter().flat_map(codon).collect()
}

/// The database `-parse_seqids` of `records` in a folder of its own, which the caller removes.
fn database_of(name: &str, records: &[(&str, &[u8])], dbtype: &str) -> std::path::PathBuf {
    let directory = temp_path(name);
    std::fs::create_dir_all(&directory).unwrap();
    let fasta = TempFasta::new(&format!("{name}.fa"), records);
    let (input, out) = (fasta.0.display().to_string(), directory.join("db"));
    let out = out.display().to_string();
    let argv = [
        "-in",
        &input,
        "-dbtype",
        dbtype,
        "-parse_seqids",
        "-out",
        &out,
    ];
    let (mut stdout, mut stderr) = (Vec::new(), Vec::new());
    crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut stdout, &mut stderr)
        .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
    directory
}

/// The FASTA text of `records`.
fn fasta_of(records: &[(&str, &[u8])]) -> Vec<u8> {
    let mut text = Vec::new();
    for (name, letters) in records {
        text.extend_from_slice(format!(">{name}\n").as_bytes());
        text.extend_from_slice(letters);
        text.push(b'\n');
    }
    text
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
// TBLASTN, a protein query named as its gene: the tables name the query in the gene's place, and
// the record's identities, positives and rows stay those of the alignment (outfmt 0 alone reads the
// query's letters as the gene's).
#[test]
fn tblastn_records_of_a_found_query_keep_the_rows_of_the_alignment() {
    let genes = two_genes();
    let proteins = genes
        .each_ref()
        .map(|(name, protein, _)| (*name, &protein[..]));
    let nucleotides = genes.each_ref().map(|(name, _, gene)| (*name, &gene[..]));
    let directory = database_of("tbn_genes", &nucleotides, "nucl");
    let database = directory.join("db").display().to_string();
    let m160 = std::fs::read("tests/db_search/kbx73/tbn_m160.faa").unwrap();
    for (query, database, hits) in [
        (&fasta_of(&proteins), database.as_str(), 4),
        (&m160, "tests/db_search/kbx73/kcm_n", 1),
    ] {
        let options = ["-evalue", "1e-10"];
        let named = [&options[..], &["-parse_deflines"]].concat();
        let search = |options: &[&str]| {
            records_of_the_rows(Program::Tblastn, options, query, Ok(database), true)
        };
        let (plain, found) = (search(&options), search(&named));
        assert_eq!(found.len(), hits);
        assert!(found
            .iter()
            .zip(&plain)
            .any(|(one, other)| one.subject_length != other.subject_length));
        for (one, other) in found.into_iter().zip(plain) {
            assert_eq!(one.mismatch, (one.length - one.num_ident - one.gaps) as i64);
            let (query_id, mut one) = (other.query_id.clone(), unnamed(one));
            (one.query_id, one.subject_id) = (query_id.clone(), query_id);
            assert_eq!(one, unnamed(other), "{database}");
        }
        // Beside outfmt 0, whose rows read the query's letters: the counts are of those rows.
        let search = validate(Program::Tblastn, &named).unwrap();
        let (queries, _) = crate::api::read_inputs(&search, query, b"").unwrap();
        let inputs = Inputs::database(&queries, database);
        let shown = run_collect(&search, inputs, &["0"]).unwrap().hsps;
        assert_eq!(shown.len(), hits);
        for one in shown {
            assert_eq!(one.mismatch, (one.length - one.num_ident - one.gaps) as i64);
        }
    }
    std::fs::remove_dir_all(directory).unwrap();
}

// BLASTX, two genes against their proteins of the same names: the second query's records too.
#[test]
fn blastx_records_of_every_found_query_name_it() {
    let genes = two_genes();
    let proteins = genes
        .each_ref()
        .map(|(name, protein, _)| (*name, &protein[..]));
    let nucleotides = genes.each_ref().map(|(name, _, gene)| (*name, &gene[..]));
    let directory = database_of("bx_genes", &proteins, "prot");
    let database = directory.join("db").display().to_string();
    let options = ["-evalue", "1e-10", "-parse_deflines"];
    let query = fasta_of(&nucleotides);
    let records = records_of_the_rows(Program::Blastx, &options, &query, Ok(&database), true);
    let lengths: Vec<usize> = records.iter().map(|record| record.subject_length).collect();
    assert_eq!(lengths, [600, 630, 630, 600]);
    std::fs::remove_dir_all(directory).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// Each query a batch of its own: the batches write other holders' records for one subject
// (rows `db.hlb.*.o2.b1*`), and each batch's records name its own.
#[test]
fn records_of_each_query_batch_name_its_own_holder() {
    let test = "records_of_each_query_batch_name_its_own_holder";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let database = "tests/db_search/multidb/xpP tests/db_search/multidb/vpP";
    let mut failed = Vec::new();
    for file in ["pq_12", "pq_21"] {
        let protein = std::fs::read(format!("tests/db_search/multidb/{file}.faa")).unwrap();
        let search = validate(Program::Blastp, &[]).unwrap();
        let (queries, _) = crate::api::read_inputs(&search, &protein, b"").unwrap();
        let genes: Vec<Vec<u8>> = queries
            .iter()
            .map(|query| back_translated(query.seq()))
            .collect();
        let names = queries
            .iter()
            .map(|query| std::str::from_utf8(&query.title).unwrap());
        let genes: Vec<(&str, &[u8])> = names.zip(genes.iter().map(Vec::as_slice)).collect();
        for (program, query) in [
            (Program::Blastp, &protein),
            (Program::Psiblast, &protein),
            (Program::Blastx, &fasta_of(&genes)),
        ] {
            let ran = std::panic::catch_unwind(|| {
                records_of_the_rows(program, &[], query, Ok(database), true)
            });
            if ran.is_err() {
                failed.push((file, program));
            }
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
// `-subject` records that the scope finds as queries (tests/db_search/x76), and database sequences.
#[test]
fn records_of_a_subject_found_as_a_query_name_the_query() {
    let mut failed = Vec::new();
    for (program, query, subject, options) in [
        (
            Program::Tblastn,
            "x76/qnp_weak_pir_1.faa",
            Err("x76/kcn.fa"),
            &["-parse_deflines"][..],
        ),
        (
            Program::Blastx,
            "x76/qpn_weak_pir_1.fna",
            Err("x76/kcp.fa"),
            &["-parse_deflines"],
        ),
        (Program::Blastn, "x7r/r3nq.fa", Ok("x7r/r3ncase"), &[]),
        (Program::Blastp, "x7r/r3qx.fa", Ok("x7r/r3px"), &[]),
        (Program::Psiblast, "of1/qid_q2.fa", Ok("of1/qid"), &[]),
        (Program::Tblastx, "of1/txq.fa", Ok("of1/txqid"), &[]),
        (
            Program::Tblastn,
            "t5/thr_qy.faa",
            Ok("t5/npig1"),
            &["-parse_deflines"],
        ),
    ] {
        let path = |name: &str| format!("tests/db_search/{name}");
        let read = |name: &str| std::fs::read(path(name)).unwrap();
        let options = [options, &["-evalue", "1e-5"]].concat();
        let ran = std::panic::catch_unwind(|| match subject {
            Ok(name) => records_of_the_rows(program, &options, &read(query), Ok(&path(name)), true),
            Err(name) => {
                records_of_the_rows(program, &options, &read(query), Err(&read(name)), false)
            }
        });
        if ran.is_err() {
            failed.push((program, query));
        }
    }
    assert!(failed.is_empty(), "{failed:?}");
}

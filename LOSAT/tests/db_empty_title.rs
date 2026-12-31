//! The outfmt 0 of a database without parsed Seq-ids whose sequence has an empty title and taxid
//! 9606 (`tests/db_search/ids/nbare_t`, `pbare_t`; line DBID H3), for the programs that write the
//! head of their report before they read a reported sequence's title (BLASTN, TBLASTX, BLASTX; the
//! `db.id.bare.*` rows of `db_search_manifest/` have NCBI BLAST+ 2.17.0's bytes for all six): NCBI
//! makes the title from the taxonomy database's name of the taxid (`Homo sapiens`, `unnamed protein
//! product [Homo sapiens]`), as LOSAT does since line RG item T5; with a taxonomy database that
//! names no taxid (`no_btd`) the title stays empty; and where the lookup of the taxid reads past
//! the mapped end of `taxdb.btd` (`btd_empty`: NCBI reads unmapped memory and crashes) LOSAT
//! refuses. The same title through an alias whose range starts at OID 1 (`taxfilter/tfe_nr`,
//! `tfe_pr`, line DBID ordnum) is made as well; LOSAT's refusal of its `btd_empty` lookup names
//! the OID (row `db.id.on.tn.btd.0.reject`; BLASTN, TBLASTX and BLASTX refuse that taxonomy
//! database when they load these databases, before any sequence).

use std::path::Path;

use crate::support::temp::empty_home;
use crate::support::{crate_dir, losat, scratch, LosatCommand, Run};

/// The programs with their database, query (paths under `tests/db_search/`), the heading NCBI
/// makes with the good taxonomy database, and the name in LOSAT's refusals.
const PROGRAMS: [(&str, &str, &str, &str, &str); 3] = [
    (
        "blastn",
        "ids/nbare_t",
        "ids/ndup_q.fna",
        ">Homo sapiens\n",
        "BLASTN",
    ),
    (
        "tblastx",
        "ids/nbare_t",
        "ids/ndup_q.fna",
        ">Homo sapiens\n",
        "TBLASTX",
    ),
    (
        "blastx",
        "ids/pbare_t",
        "ids/ndup_q.fna",
        ">unnamed protein product [Homo sapiens]\n",
        "BLASTX",
    ),
];

/// The same through the aliases of `taxfilter` whose range keeps OIDs 1 to 3 (line DBID ordnum):
/// OID 3, the third searched sequence (rank 2), has the empty title and taxid 9606 (NCBI BLAST+
/// 2.17.0 writes these headings with the good taxonomy database).
const RESTRICTED: [(&str, &str, &str, &str, &str); 3] = [
    (
        "blastn",
        "taxfilter/tfe_nr",
        "taxfilter/q.fna",
        ">Homo sapiens\n",
        "BLASTN",
    ),
    (
        "tblastx",
        "taxfilter/tfe_nr",
        "taxfilter/q.fna",
        ">Homo sapiens\n",
        "TBLASTX",
    ),
    (
        "blastx",
        "taxfilter/tfe_pr",
        "taxfilter/q.fna",
        ">unnamed protein product [Homo sapiens]\n",
        "BLASTX",
    ),
];

/// One run of `losat <program> -db <db> -query <query> -outfmt 0` (paths under
/// `tests/db_search/`) from `LOSAT/` with
/// `BLASTDB=tests/seqdb/taxdb/<taxdb>` and without the other variables that change a search;
/// `home` is an empty directory for HOME (no `~/.ncbirc`).
fn run(program: &str, db: &str, query: &str, taxdb: &str, home: &Path) -> Run {
    let mut command = losat();
    command
        .current_dir(crate_dir())
        .arg(program)
        .args(["-db", &format!("tests/db_search/{db}")])
        .args(["-query", &format!("tests/db_search/{query}")])
        .args(["-outfmt", "0"])
        .threads(1)
        .env("BLASTDB", format!("tests/seqdb/taxdb/{taxdb}"));
    empty_home(&mut command, home).run()
}

#[test]
fn an_empty_title_is_made_from_the_name_of_its_taxid_in_outfmt_0() {
    let home = scratch("losat_db_empty_title");
    for (program, db, query, heading, name) in PROGRAMS {
        let named = run(program, db, query, "good", &home);
        let stdout = named.text();
        assert_eq!(named.code, Some(0), "{program}: {}", named.stderr);
        assert!(stdout.contains(heading), "{program}: {stdout}");
        let unnamed = run(program, db, query, "no_btd", &home);
        assert_eq!(unnamed.code, Some(0), "{program}: {}", unnamed.stderr);
        assert!(!unnamed.text().contains("Homo sapiens"), "{program}");
        let crashes = run(program, db, query, "btd_empty", &home);
        let stderr = &crashes.stderr;
        assert_ne!(crashes.code, Some(0), "{program}: {stderr}");
        assert!(
            stderr.contains("reads unmapped memory")
                && stderr.contains(&format!("not supported by LOSAT's {name}")),
            "{program}: {stderr}"
        );
    }
}

#[test]
fn an_empty_title_of_a_restricted_database_is_made_from_the_name_of_its_taxid() {
    let home = scratch("losat_db_empty_title_restricted");
    for (program, db, query, heading, _) in RESTRICTED {
        let named = run(program, db, query, "good", &home);
        let stdout = named.text();
        assert_eq!(named.code, Some(0), "{program}: {}", named.stderr);
        assert!(stdout.contains(heading), "{program}: {stdout}");
    }
}

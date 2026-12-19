- Decision records: a pull request writes what it adds to a Product Decision (`docs/product_decisions/`) or to
  `OWNER_DECISIONS.md`, `LINE_IDS.md` or `SWITCH_APPROVALS.md` (`docs/decisions/`) into one file of its own next to
  the record, `<record>.d/<pull request number>.md`, as it writes its changelog file, so that two pull requests no
  longer conflict in a record or renumber an entry. A new entry and a new exception take the pull request's number
  (`PD-LOSAT-NCBI-DEFECTS exception #<n>`); versions and exception numbers given before stay as they are. CI's
  `check_decision_fragments.py` checks the names and first lines of the fragments, and on a pull request into dev
  fails when a record's file takes a new version entry, exception, section, top-level list item or table row.
  `scripts/line_ids.py` and the fast-regression tooling tests read the fragments. No change in behavior.

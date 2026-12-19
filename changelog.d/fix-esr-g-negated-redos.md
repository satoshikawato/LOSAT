- CI: the owner-site ratchet's test for a negated debug condition (`!args.verbose`) no longer backtracks
  exponentially on a long spaced chain such as `!a .a .a … || verbose`; its pattern is rewritten in a form that
  matches the same text (CodeQL alert #53, `py/redos`, which turned dev's Nightly red). Its list
  (`LOSAT/tests/owner_sites.tsv`) is frozen again at dev 90bc3762c4: four rows rise to the sites that #1806, #1826
  and #1827 added before the ratchet merged (seqdb `as i32`, one more output file opened in
  `algorithm/psiblast/pssm.rs`), and two rows fall to the sites left. No change of any program output.

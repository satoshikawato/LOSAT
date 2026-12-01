- CI: the owner-site ratchet's test for a negated debug condition (`!args.verbose`) no longer backtracks
  exponentially on a long spaced chain such as `!a .a .a … || verbose`; its pattern is rewritten in a form that
  matches the same text (CodeQL alert #53, `py/redos`, which turned dev's Nightly red). No change of any count or
  output.

- CI: `check_owner_sites.py --base <commit>` also compares each family under policy `shrink-only`
  with the tree at the pull request's base: the sites found per family and key, summed over the
  files, and the matches each of its `#exempt` lines takes, may not rise above those found there.
  A row or an exemption whose count stays above what is found after a fix (printed as STALE, a
  warning) therefore leaves no room for a new site; a site that moves to
  another file still passes, and the pull request that sets a family to `shrink-only` may not add
  one. The base's files are read with `git archive` into a temporary directory (the check never
  fetches), and not at all while no family is `shrink-only`, as today. No program output changes.

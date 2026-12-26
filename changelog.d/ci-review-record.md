- ci: a pull request that changes `.github/` passes the required check only when its description names the
  reviewed commit and says that no finding is open (not needed for Dependabot's own commits, nor for files that
  a promotion takes from dev). A CI run started by hand on a work branch no longer counts as that check. LOSAT
  itself does not change.

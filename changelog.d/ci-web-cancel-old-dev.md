- ci: a new push to a pull request now cancels the `Web` run of its older head, as `CI` already does. The
  runs of dev, main and those started by hand are not cancelled. LOSAT itself does not change.

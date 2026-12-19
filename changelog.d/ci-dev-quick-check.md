- CI: a new workflow, Dev quick check (`dev-quick.yml`), runs a light check on the head of `dev`
  (the source checks, `cargo fmt --check`, clippy, a build without the default features and the
  function-size limit). Dev head (`dev-head.yml`) starts it after each run of `ci.yml` that ends and
  every ten minutes, when that commit has no run of it yet, and turns red for each run that failed,
  so a red `dev` is reported sooner than by the four-hourly run of `ci.yml`. The start after
  `ci.yml` and the schedule work once `main` has `dev-head.yml`; a run of Dev head started by hand
  on `dev` runs the light check before that.

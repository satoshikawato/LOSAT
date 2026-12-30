- ci: the four `cargo test (rest)` shards no longer compile LOSAT and its crates again for the library
  examples that their test archive already holds. That build took about 7 to 10 minutes of each shard and
  needed crates.io, so a failed download turned an unrelated pull request red. LOSAT itself does not
  change.

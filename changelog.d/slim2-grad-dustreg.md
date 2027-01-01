- `blastn`, `dustmasker`, `windowmasker`: the variable `LOSAT_X_DUSTREG` no longer has an effect; its faster DUST
  masking, on by default since v0.2.0, is the only path, and takes about 1 to 8 % fewer instructions in runs that are
  mostly masking. Reports do not change.

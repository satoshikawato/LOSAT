- `blastn`, `dustmasker`, `windowmasker`: the variable `LOSAT_X_DUSTREG` no longer has an effect; its faster DUST
  masking, on by default since v0.2.0, is the only path. On x86-64 Linux `dustmasker` runs about 8 % fewer instructions
  than before, and `blastn` and `windowmasker` up to 2 % fewer. Reports do not change.

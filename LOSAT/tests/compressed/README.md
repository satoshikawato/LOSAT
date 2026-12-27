# Compressed input fixtures

- `mask_nucl.fna.zst`: `../seqdb/mask_nucl.fna` compressed by the Zstandard CLI v1.5.7
  (`zstd -19 -q -c ../seqdb/mask_nucl.fna > mask_nucl.fna.zst`): one frame of one compressed
  block (Huffman-coded literals and FSE-coded sequences) with its content size and an XXH64
  checksum. LOSAT only decodes zstd, and the tests' own frames
  (`blastinput::compressed::test_data::zstd_frames`) hold raw blocks without a checksum, so this
  is the only input whose intact form reaches the decoder's entropy stages and the checksum
  check of `ZstdFrames`.
- `prot.faa.zst`: `../seqdb/prot.faa` compressed by the same CLI from standard input
  (`zstd -19 -q -c < ../seqdb/prot.faa > prot.faa.zst`), the form that `cat f | zstd` writes: a
  frame without a content size (a Window_Descriptor instead, 8 MiB) and with an XXH64 checksum.

- `blocks.fna.zst`: three records (`>c0` to `>c2`, each 1,500 lines of 80 letters of `ACGT` drawn
  by Python's `random.Random(11)`, 364,512 bytes) compressed by the same CLI from standard input
  (`zstd -3 -c -q`): a frame without a content size (a Window_Descriptor of 2 MiB) and with an
  XXH64 checksum, of three compressed blocks (44,175, 42,479 and 33,094 bytes, whose headers
  start at bytes 6, 44,184 and 86,666). It is cut at and inside those blocks by the tests of a
  zstd file cut short in `LOSAT/src/blastinput/compressed_push_tests.rs`.

`mask_nucl.fna.zst` and `prot.faa.zst` are read by the tests in
`LOSAT/src/blastinput/damaged_input_tests.rs`.

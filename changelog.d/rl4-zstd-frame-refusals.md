- A `.zst` input whose frame header has the Reserved bit set is now refused, by `makeblastdb -in`,
  by the searches' `-query` and `-subject`, and by LOSAT Web, as the zstd command refuses it:
  `-in: 'x.fa.zst' is named .zst but is not zstd data (a zstd frame's header has the Reserved bit
  set); ...`. NCBI BLAST+'s `makeblastdb` refuses such a frame as a file's first frame, and drops
  it with the rest of the file as a later frame. LOSAT read such a frame where its window was
  128 MiB or less, and refused it with the window's words otherwise.
- A `.zst` input with a frame whose content size field gives 0 but that holds data is now refused
  (`a zstd frame holds 105 bytes where its header gives 0`), as the zstd command refuses it, and
  `makeblastdb` as a file's first frame. LOSAT read such a frame where it had no checksum.
- A damaged `.zst` input now says what is wrong in LOSAT's words in place of a decoder's code: a
  file of zstd's formats from before zstd 1.0 (`a zstd frame of a format from before zstd 1.0
  (v0.7), which LOSAT does not read`) or any other file by its first 4 bytes (`the bytes 3e 72 31
  0a stand where a zstd frame begins with its magic number 28 b5 2f fd`) in place of
  `BadMagicNumber(4247762215)`; a file that ends inside a frame's magic number, its header or its
  blocks (`the file ends inside a frame's header`) in place of
  `FrameDescriptorReadError(Error { kind: UnexpectedEof, ... })`; a frame that needs a dictionary
  (`a zstd frame needs a dictionary (Dictionary_ID 7), and LOSAT takes no zstd dictionary`); a
  block of the reserved type, over 128 KiB or with damaged data. The exit status is unchanged.

- `blastn` and `tblastn` with a `-window_size` near `2^30` report the hits that they lost without a message: those far
  into a subject (in `tblastn` into a reading frame), past twice the distance of the window to `2^30`. NCBI BLAST+
  2.17.0 loses such hits too, from half that position on
  ([record](docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/2766.md)).

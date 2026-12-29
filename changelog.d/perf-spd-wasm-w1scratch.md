- BLASTX with several threads is faster in LOSAT Web: each thread now keeps the working memory of the gapped alignment
  stage from one subject to the next instead of asking for it again for every subject. Reports do not change.

- BLASTX with a query split into chunks, at two or more threads, now holds one chunk's lookup table
  at a time: each chunk's table is built when the search reaches that chunk, in parts on all of the
  search's threads, instead of being built ahead on one thread while the chunk before still held
  its own table (only the first chunk's table was built in parts). The peak memory of such a search
  falls by up to one chunk's table; the reports do not change. NUMBERS-FOR-THE-LEAD: max RSS and
  wall time against dev from the ws A/B (rgx103-m8ab), for example "a 16-thread search of a
  chromosome-sized query against human proteins: X to Y MiB (Z %), wall time ...".

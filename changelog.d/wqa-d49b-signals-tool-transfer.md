- LOSAT Web: large tool outputs are no longer
  copied between workers; their buffers are moved. A fault message of a search worker can no longer
  leave the page waiting for the search to end. A browser version that cannot run a search on
  several threads (Firefox 79 to 144, Safari 15.2 to 16.3) now says so ("this browser version cannot
  run a search on several threads; a newer version can"). Before, Firefox blamed the page's memory
  sharing; Safari 15.2 to 15.4 said that it cannot start workers from a worker, and Safari 15.5 to
  16.3 most likely blamed the memory sharing like Firefox (not checked on a device). None said that
  a newer version can. A failed step of a tool's output no longer stops the run's later steps: the run ends
  with its failure and its temporary blocks are removed. A failure whose reason cannot be read is still
  reported, as "an error without a message", instead of leaving a search, a tool run or a call to
  the Data worker unanswered.

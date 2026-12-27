- LOSAT Web: a FASTA input of many records is read faster and with less memory. A file of 1.9 million short reads (300 MB) is ready
  to search after about 8.5 s instead of 21 s in Chromium, 13 s instead of 27 s in Firefox and 11 s instead of 27 s in WebKit, and
  takes at most 1.8 GB instead of 4.1 GB of memory in Chromium. More records fit: 6 million short reads are accepted in all three,
  where Chromium stopped at about 3 million.
- npm package `losat`: `ScanResponse.records` is now `RecordColumns` (the IDs as bytes, the numbers as typed arrays) in place of an
  array of objects, and `InputCheck.records` is `RecordKeys`; `recordAt`, `recordKeyAt` and `recordId` read one record of them. An
  engine answer that cannot be read is an `EngineAnswerError`. The engine's interface version is 23.

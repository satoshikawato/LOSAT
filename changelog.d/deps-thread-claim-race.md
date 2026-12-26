- LOSAT Web and the Node host of the threaded WebAssembly build: a thread start that waits for a thread worker to
  become ready again now takes it also when it becomes ready between the host's two looks at its state. In that short
  moment the Web host failed the start, and with it the search, and the Node host started one more worker than it
  needed. Results do not change.

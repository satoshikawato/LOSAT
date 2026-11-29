- LOSAT Web answers its first check and its first search sooner, and the page keeps responding while
  the engine loads: the engine starts on its one-thread part, and the multi-thread part loads in the
  background, both away from the page. On a test page served from the same machine, from the page's
  first engine use, a tool tab's first check came at 0.20 s instead of 0.37 s in Chromium, 0.41 s
  instead of 0.54 s in Firefox and 1.34 s instead of 2.40 s in WebKit, and a first search at 4 threads
  ended at 1.76 s instead of 4.88 s in WebKit; the page's longest stall while the engine loaded fell
  from 0.16-0.18 s to none in Chromium and from about 1.0 s to 0.34-0.71 s in WebKit.

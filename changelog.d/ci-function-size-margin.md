- ci: a pull request into dev may no longer lengthen a function to less than 20 lines below its size bound, nor
  add one there, so that two pull requests that each add up to 20 lines to one function no longer pass the
  bound together on dev. LOSAT itself does not change.

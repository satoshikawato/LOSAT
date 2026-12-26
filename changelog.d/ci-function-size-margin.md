- ci: a pull request into dev may no longer lengthen a function to less than 20 lines below its size bound, so
  that two pull requests that each keep the bound no longer pass it together on dev. LOSAT itself does not
  change.

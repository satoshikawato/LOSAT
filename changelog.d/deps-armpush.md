- CI: a new workflow, Auto-merge recheck (`auto-merge-recheck.yml`), turns auto-merge off on a pull
  request whose files under `.github/` change after auto-merge was turned on, so that a maintainer
  reviews that change too. Until now those files were looked at only when auto-merge was turned on.
  Auto-merge is turned on only for the head whose files were looked at.

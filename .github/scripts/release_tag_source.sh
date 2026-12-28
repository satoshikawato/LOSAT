#!/usr/bin/env bash
# Is the commit of this run the source of the release's tag?
#
# usage: release_tag_source.sh <version> <true|false: does this run upload>
#
# A publishing run builds the commit it was started on; this script fetches the release's tag to
# compare and checks out nothing (LOSAT/tests/test_prepare_release_candidate_v020.py: no workflow
# checks out an input ref). The check passes when this commit is the tag v<version>, or differs from
# it only under .github/. The uploads are started on the tag (the environments pypi and crates-io
# accept main and tags v*), and publish-crate.yml also compares its package with the release's
# .crate, which names the tagged commit, so a crate upload runs on the tag's commit only
# (RELEASE.md, "Publish"). The tag itself must be on a release source: its parent without the
# development comments and nothing else changed (scripts/release_source.py). Anything else is an
# error in a run that uploads, and a notice in a rehearsal.
set -euo pipefail

version=$1
uploads=$2
tag="v$version"

not_the_tag() {
  if [ "$uploads" = true ]; then
    echo "::error::$1"
    exit 1
  fi
  echo "::notice::rehearsal: $1"
  exit 0
}

# Two commits deep: the tag's commit and its parent, the commented source it was made from.
if ! git fetch --quiet --no-tags --depth=2 origin "+refs/tags/$tag:refs/tags/$tag"; then
  not_the_tag "there is no tag $tag, and this commit's version is $version"
fi
if ! made=$(python3 "$(git rev-parse --show-toplevel)/scripts/release_source.py" verify "refs/tags/$tag" 2>&1); then
  not_the_tag "the tag $tag is not on a release source (RELEASE.md, \"Release source\"): $made"
fi
# `:(top)`: the whole tree, also when the run's working directory is a subdirectory (publish-crate.yml
# runs this from LOSAT/).
if ! git diff --quiet "refs/tags/$tag" HEAD -- ':(top)' ':(top,exclude).github'; then
  not_the_tag "this commit ($(git rev-parse HEAD)) is not the source of the tag $tag: start the run on the tag $tag"
fi
echo "The source of this run is the tag $tag ($(git rev-parse "refs/tags/$tag^{commit}"))."

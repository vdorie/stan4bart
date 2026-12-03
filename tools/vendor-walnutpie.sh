#!/bin/sh
# Re-vendor the Walnutpie headers (the WALNUTS sampler) from upstream.
#
# Usage:
#   tools/vendor-walnutpie.sh <upstream-sha> [destdir]
#
# Fetches include/walnutpie/ from upstream at <upstream-sha>, trims it to the
# file list in inst/include/WALNUTPIE_VERSION, filters the umbrella walnutpie.hpp
# to match, refreshes WALNUTPIE_LICENSE, reapplies every patch in
# tools/walnutpie-patches/, and writes an updated WALNUTPIE_VERSION with the new sha and dates.
#
# With no destdir it writes inst/include in place. With one it writes a
# self-contained copy (walnutpie/, walnutpie.hpp, WALNUTPIE_LICENSE, WALNUTPIE_VERSION)
# there instead, which is how the result is diffed against what is checked in:
#
#   tools/vendor-walnutpie.sh f3c1833 /tmp/v && diff -ru inst/include /tmp/v
#
# The patches are the only hand edits carried across updates. Everything else
# under inst/include/walnutpie/ is upstream verbatim, and a diff that shows anything else means this script is stale.
#
# Needs curl and tar. Uses the GitHub API for the commit date; set
# WALNUTPIE_COMMIT_DATE=YYYY-MM-DD to supply it when the API is unreachable.

set -eu

REPO=flatironinstitute/walnutpie

usage() {
  echo "usage: tools/vendor-walnutpie.sh <upstream-sha> [destdir]" >&2
  exit 2
}

[ $# -ge 1 ] && [ $# -le 2 ] || usage
sha=$1

root=$(cd "$(dirname "$0")/.." && pwd)
version_file="$root/inst/include/WALNUTPIE_VERSION"
patch_dir="$root/tools/walnutpie-patches"
dest=${2:-"$root/inst/include"}

[ -f "$version_file" ] || { echo "missing $version_file" >&2; exit 1; }

# The vendored set, one file per line between the markers in WALNUTPIE_VERSION.
files=$(awk '/BEGIN VENDORED FILES/ { on = 1; next }
             /END VENDORED FILES/   { on = 0 }
             on                     { gsub(/[ \t]/, ""); if ($0 != "") print }' \
        "$version_file")
[ -n "$files" ] || { echo "no vendored file list in $version_file" >&2; exit 1; }

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT INT TERM

echo "fetching $REPO at $sha"
curl -sfL "https://codeload.github.com/$REPO/tar.gz/$sha" | tar -xzf - -C "$tmp"
up=$(echo "$tmp"/*/include/walnutpie)
[ -d "$up" ] || { echo "no include/walnutpie in the fetched tree" >&2; exit 1; }

# Provenance. The API reports both dates in UTC; the second is the committer's.
if [ -n "${WALNUTPIE_COMMIT_DATE:-}" ]; then
  full_sha=$sha
  commit_date=$WALNUTPIE_COMMIT_DATE
else
  meta=$(curl -sfL "https://api.github.com/repos/$REPO/commits/$sha")
  full_sha=$(printf '%s\n' "$meta" |
             sed -n 's/.*"sha": "\([0-9a-f]\{40\}\)".*/\1/p' | sed -n 1p)
  commit_date=$(printf '%s\n' "$meta" |
                sed -n 's/.*"date": "\([0-9][0-9-]*\)T.*/\1/p' | sed -n 2p)
  if [ -z "$full_sha" ] || [ -z "$commit_date" ]; then
    echo "could not read the sha and date from the GitHub API;" >&2
    echo "rerun with WALNUTPIE_COMMIT_DATE=YYYY-MM-DD and a full sha" >&2
    exit 1
  fi
fi

mkdir -p "$dest/walnutpie"

# Trim. Upstream's own includes ("walnutpie/x.hpp") resolve from inst/include.
for f in $files; do
  [ -f "$up/$f" ] || { echo "upstream has no $f at $sha" >&2; exit 1; }
  cp "$up/$f" "$dest/walnutpie/$f"
done

# The umbrella, upstream's own with the dropped headers filtered out.
awk -v keep="$(echo $files)" '
  BEGIN { n = split(keep, a, " "); for (i = 1; i <= n; i++) want[a[i]] = 1 }
  /^#include "walnutpie\// {
    h = $0; sub(/^#include "walnutpie\//, "", h); sub(/".*$/, "", h)
    if (!(h in want)) next
  }
  { print }' "$up.hpp" > "$dest/walnutpie.hpp"

cp "$(dirname "$up")/../LICENSE" "$dest/WALNUTPIE_LICENSE"

# Reapply the local patches, in name order. Neither path fuzzes: a patch whose
# context moved upstream fails here and is re-derived against the new sha.
# Inside a git repository, as inst/include is, git apply reads the patch's
# paths from the repository's top and skips, with exit status 0, every path
# outside the current directory; the ceiling stops it from finding the
# repository, so it applies against $dest as patch does.
for p in "$patch_dir"/*.patch; do
  [ -f "$p" ] || continue
  echo "applying $(basename "$p")"
  if command -v git > /dev/null 2>&1; then
    (cd "$dest" && GIT_CEILING_DIRECTORIES="$(dirname "$PWD")" git apply -p1 "$p")
  else
    (cd "$dest" && patch -p1 -F0 --quiet < "$p")
  fi
done

# Provenance lines. Written to the destination, so a scratch run produces a
# WALNUTPIE_VERSION to diff rather than editing the tree's.
sed -e "s|^Commit:    .*|Commit:    $full_sha|" \
    -e "s|^Date:      .*|Date:      $commit_date (upstream commit date, UTC)|" \
    -e "s|^Vendored:  .*|Vendored:  $(date -u +%Y-%m-%d)|" \
    "$version_file" > "$dest/WALNUTPIE_VERSION.new"
mv "$dest/WALNUTPIE_VERSION.new" "$dest/WALNUTPIE_VERSION"

echo "vendored $REPO@$full_sha ($commit_date) into $dest"
echo "the notes in WALNUTPIE_VERSION describe the PREVIOUS upstream; reread them"

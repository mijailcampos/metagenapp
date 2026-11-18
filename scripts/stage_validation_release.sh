#!/usr/bin/env bash
# Stage the evidence archive of the independent validation for Zenodo
# (upload_zenodo.py --set validation). The archive is built with `git archive`
# from a COMMITTED revision, so it is identical to the repository at that commit.
#
# Usage: scripts/stage_validation_release.sh OUT_DIR [REV]   (REV defaults to HEAD)
set -euo pipefail
out=${1:?usage: $0 OUT_DIR [REV]}
rev=${2:-HEAD}
cd "$(git rev-parse --show-toplevel)"
commit=$(git rev-parse "$rev^{commit}")
if [ "$rev" = HEAD ] && [ -n "$(git status --porcelain -- validation_independent_mocks)" ]; then
    echo "ERROR: validation_independent_mocks/ has uncommitted changes" >&2
    exit 1
fi
mkdir -p "$out"
git archive --format=tar --prefix=validation_independent_mocks/ \
    "$commit:validation_independent_mocks" | gzip -n -9 > "$out/validation_independent_mocks.tar.gz"
git show "$commit:validation_independent_mocks/README.md" > "$out/README.md"
echo "$commit" > "$out/COMMIT.txt"
echo "Staged from $commit in $out:"
ls -l "$out"
tar -tzf "$out/validation_independent_mocks.tar.gz" | wc -l | xargs echo "files in archive:"

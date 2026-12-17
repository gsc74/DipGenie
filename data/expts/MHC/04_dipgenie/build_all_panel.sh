#!/usr/bin/env bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
source "$here/../common.sh"
dest="$WORK/software/DipGenie-v2-allpanel"
revision=a1c19ee6b42dcbbfe24dc924f83ce6ba083313e6
if [[ ! -d "$dest/.git" ]]; then
  git clone https://github.com/gsc74/DipGenie.git "$dest"
  git -C "$dest" checkout --detach "$revision"
  git -C "$dest" submodule update --init --recursive
fi
[[ $(git -C "$dest" rev-parse HEAD) == "$revision" ]]
if git -C "$dest" apply --check "$here/all-panel.patch"; then
  git -C "$dest" apply "$here/all-panel.patch"
else
  git -C "$dest" apply --reverse --check "$here/all-panel.patch"
fi
make -C "$dest" -j16 CXX='g++ -include linux/types.h' CC='gcc -include linux/types.h' \
  DipGenie build/wide_test build/test_window_selection build/test_free_swaps
"$dest/build/wide_test"
"$dest/build/test_window_selection"
"$dest/build/test_free_swaps"
"$dest/DipGenie" --help

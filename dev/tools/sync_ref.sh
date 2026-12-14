#!/bin/bash
# Copy the results of build_and_launch.sh from one host to this machine and then to another host:
#   SOURCE:~/nightly/feasst -> ~/feasst_ref/VER-HOST -> DEST:~/feasst_ref/VER-HOST
# where VER is the output of `git describe` in SOURCE:~/nightly/feasst and HOST is the short hostname of SOURCE.
# Rerunning updates the copies; files removed from SOURCE are not deleted.
#
# Only copies what is needed to diagnose failures: the logs of the build, launch and queue, and the scripts,
# inputs, outputs and results of the tutorials (also enough for lnch_tutorials.py --collect --root).
# Checkpoints, trajectories, the build and the rest of the source (see git checkout VER) are not copied.
#
# Usage: dev/tools/sync_ref.sh SOURCE DEST
set -euo pipefail

if [ $# -ne 2 ]; then
  echo "Usage: $0 SOURCE DEST" >&2
  exit 1
fi
src=$1
dest=$2

# The first rule that matches a file or directory applies.
filter=(
  --include='/launch.log'
  --include='/build/'
  --include='/build/summary*.log'
  --include='/build/launch_failures.txt'
  --exclude='/build/*'
  --include='/tutorial/'
  --include='/plugin/'
  --exclude='/*'
  --include='/plugin/*/'
  --include='/plugin/*/tutorial/'
  --exclude='/plugin/*/*'
  --exclude='.ipynb_checkpoints/'
  --exclude='__pycache__/'
  --include='*/'
  --include='*.txt'
  --include='*.csv'
  --include='*.json'
  --include='*.log'
  --include='*.py'
  --exclude='*'
  --prune-empty-dirs
)

describe() { ssh "$src" 'cd ~/nightly/feasst && git describe'; }

ver=$(describe)
if [[ ! $ver =~ ^[A-Za-z0-9_][A-Za-z0-9._+-]*$ ]]; then
  echo "Unexpected git describe from $src: '$ver'" >&2
  exit 1
fi
host=$(ssh "$src" 'hostname -s')
if [[ ! $host =~ ^[A-Za-z0-9_][A-Za-z0-9._+-]*$ ]]; then
  echo "Unexpected hostname from $src: '$host'" >&2
  exit 1
fi
ref=feasst_ref/$ver-$host

echo "$src:~/nightly/feasst -> ~/$ref"
mkdir -p ~/"$ref"
rsync -az --partial --info=progress2 "${filter[@]}" "$src:nightly/feasst/" ~/"$ref/"

# Do not send a mix of two versions if the nightly updated during the copy.
now=$(describe)
if [ "$now" != "$ver" ]; then
  echo "$src changed from $ver to $now during the copy; ~/$ref is mixed, not sent" >&2
  exit 1
fi

echo "~/$ref -> $dest:~/$ref"
ssh "$dest" "mkdir -p ~/'$ref'"
rsync -az --partial --info=progress2 "${filter[@]}" ~/"$ref/" "$dest:$ref/"

#!/bin/bash
# Build and test FEASST on several Linux distributions with containers.
#
# Usage: dev/tools/test_containers.sh [--mode pip|dev] [--sdist FILE] [--jobs N] [--parallel] [DISTRO...]
#   pip (default): pip install in a venv (as users do), then dev/tools/test_install.sh.
#     Installs FILE with --sdist (release.sh), else the source.
#   dev: cmake (no -DEV: generated files are committed; -Wall), make unittest feasst, unittest_parallel.py
# DISTRO is an image name (e.g., ubuntu:24.04); default is all of DISTROS below.
# Uses podman (rootless) or docker; override with ENGINE=docker.
# Tests the tracked files of the working directory, including uncommitted
# changes (git stash create). The repo is never mounted in a container.
# Output (CONTAINERS_DIR, default .containers): <distro>/{versions.txt,image.log,configure.log,build.log,test.log}
set -euo pipefail

DISTROS=(ubuntu:22.04 ubuntu:24.04 ubuntu:26.04 debian:stable fedora:latest rockylinux/rockylinux:9)
ROOT=$(git rev-parse --show-toplevel)
OUT=${CONTAINERS_DIR:-$ROOT/.containers}  # release.sh keeps it outside its worktree
mode=pip; sdist=; jobs=$(nproc); parallel=0; distros=()
while [[ $# -gt 0 ]]; do
  case $1 in
    --mode) mode=$2; shift 2 ;;
    --sdist) sdist=$(realpath "$2"); shift 2 ;;
    --jobs) jobs=$2; shift 2 ;;
    --parallel) parallel=1; shift ;;
    -h|--help) sed -n '2,12p' "$0"; exit 0 ;;
    -*) echo "unknown option $1" >&2; exit 2 ;;
    *) distros+=("$1"); shift ;;
  esac
done
[[ $mode == dev || $mode == pip ]] || { echo "--mode must be dev or pip" >&2; exit 2; }
[[ -z $sdist || ($mode == pip && -f $sdist) ]] || { echo "--sdist needs --mode pip and a file" >&2; exit 2; }
sdist_version=; [[ -z $sdist ]] || { sdist_version=$(basename "$sdist" .tar.gz); sdist_version=${sdist_version#feasst-}; }
[[ ${#distros[@]} -gt 0 ]] || distros=("${DISTROS[@]}")
if [[ -z ${ENGINE:-} ]]; then
  if command -v podman >/dev/null; then ENGINE=podman
  elif command -v docker >/dev/null; then ENGINE=docker
  else echo "Install podman (sudo apt install podman) or docker" >&2; exit 1; fi
fi
# docker runs as root; keep the files it writes owned by the user
user_args=(); [[ $ENGINE == docker ]] && user_args=(-u "$(id -u):$(id -g)" -e HOME=/tmp)

rev=$(git -C "$ROOT" stash create); rev=${rev:-HEAD}

packages() {  # install command for the image's package manager
  case $1 in
    ubuntu*|debian*) echo "apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends g++ make cmake git ca-certificates python3 python3-venv python3-pip python3-dev ccache && rm -rf /var/lib/apt/lists/*" ;;
    rockylinux*) echo "dnf install -y epel-release && dnf install -y gcc-c++ make cmake git python3 python3-pip python3-devel ccache && dnf clean all" ;;
    fedora*) echo "dnf install -y gcc-c++ make cmake git python3 python3-pip python3-devel ccache && dnf clean all" ;;
    *) echo "no package list for $1" >&2; return 1 ;;
  esac
}

# Runs inside the container, in /feasst (the source copy), logs in /logs.
read -r -d '' INNER <<'EOF' || true
set -uo pipefail
fail() { echo "$1" > /logs/status; exit 1; }
{ g++ --version | head -1; cmake --version | head -1; python3 --version; } > /logs/versions.txt 2>&1
if [[ $MODE == dev ]]; then
  mkdir -p build && cd build
  cmake -DCMAKE_CXX_FLAGS="-Wall -pedantic" -DUSE_GTEST=ON -DUSE_PIP=OFF -DUSE_PYBIND11=OFF -DUSE_LTO=OFF \
    -DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed .. > /logs/configure.log 2>&1 || fail configure
  make -j"$J" unittest feasst > /logs/build.log 2>&1 || fail build
  python3 ../dev/tools/unittest_parallel.py --build . --jobs "$J" > /logs/test.log 2>&1 || fail test
else
  python3 -m venv /tmp/venv && . /tmp/venv/bin/activate
  pip install -q --upgrade pip > /logs/configure.log 2>&1 || fail venv
  src=.; [[ -z $SDIST ]] || src=/sdist/$SDIST
  CMAKE_BUILD_PARALLEL_LEVEL=$J pip install -v "$src" > /logs/build.log 2>&1 || fail build
  bash /test_install.sh "$VERSION" > /logs/test.log 2>&1 || fail test
fi
echo ok > /logs/status
EOF

run_one() {
  local image=$1 name d start
  name=$(echo "$image" | tr ':/' '--')
  d=$OUT/$name
  start=$(date +%s)
  rm -rf "$d/src" "$d/logs" "$d/sdist"; mkdir -p "$d/src" "$d/logs" "$d/ccache" "$d/sdist"
  echo "image" > "$d/logs/status"
  if [[ -n $sdist ]]; then cp "$sdist" "$d/sdist/"; else git -C "$ROOT" archive "$rev" | tar -x -C "$d/src"; fi
  # build the image with the packages once; podman needs qualified names
  local full=$image; [[ $full == */* ]] || full=library/$full
  printf 'FROM docker.io/%s\nRUN %s\n' "$full" "$(packages "$image")" > "$d/Containerfile"
  if "$ENGINE" build -t "feasst-test-$name" -f "$d/Containerfile" "$d/logs" > "$d/logs/image.log" 2>&1; then
    "$ENGINE" run --rm "${user_args[@]}" -v "$d/src:/feasst:Z" -v "$d/logs:/logs:Z" \
      -v "$d/sdist:/sdist:Z" -v "$ROOT/dev/tools/test_install.sh:/test_install.sh:ro,Z" -e SDIST="${sdist:+$(basename "$sdist")}" -e VERSION="$sdist_version" \
      -v "$d/ccache:/ccache:Z" -e CCACHE_DIR=/ccache -e MODE="$mode" -e J="$jobs" \
      -w /feasst "feasst-test-$name" bash -c "$INNER" > "$d/logs/run.log" 2>&1 || true
  fi
  echo $(( $(date +%s) - start )) > "$d/logs/seconds"
}

summary() {
  local image name d status cfg log
  printf '%-26s %-8s %-10s %-7s %-6s %s\n' DISTRO STATUS CMAKE_WARN CC_WARN SEC VERSIONS
  for image in "${distros[@]}"; do
    name=$(echo "$image" | tr ':/' '--'); d=$OUT/$name/logs
    status=$(cat "$d/status" 2>/dev/null || echo none)
    [[ $status == ok ]] || failed=1
    [[ $mode == dev ]] && cfg=$d/configure.log || cfg=$d/build.log
    printf '%-26s %-8s %-10s %-7s %-6s %s\n' "$image" "$status" \
      "$(grep -c 'CMake Warning' "$cfg" 2>/dev/null || true)" \
      "$(grep -c 'warning:.*\[-W' "$d/build.log" 2>/dev/null || true)" \
      "$(cat "$d/seconds" 2>/dev/null)" \
      "$(paste -sd' ' "$d/versions.txt" 2>/dev/null | sed 's/ ([^)]*)//g')"
  done
  echo "logs: $OUT/<distro>/logs"
}

echo "Testing ${sdist:-$rev} ($mode) with $ENGINE on: ${distros[*]}"
for image in "${distros[@]}"; do
  if [[ $parallel == 1 ]]; then run_one "$image" & else echo "== $image"; run_one "$image"; fi
done
wait
failed=0
summary
exit $failed

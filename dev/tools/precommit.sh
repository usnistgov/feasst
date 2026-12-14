#!/bin/bash
# Check the working directory before committing changes to C++, plugins or src/feasst/menu.py.
#
#   dev/tools/precommit.sh             # all checks
#   dev/tools/precommit.sh --clean     # the same, from an empty .precommit/
#
# 1. generated: feasst.h and menu.json are up to date (else they are regenerated: review and git add them)
# 2. headers:   each header compiles alone, and no constructor call is ambiguous in g++ 11
# 3. build:     without precompiled headers, which hide missing includes; any warning is an error
# 4. tests:     the fast unittests
# 5. python:    the bindings in src/feasst/feasst.cpp compile, link, import and run a short simulation
#
# All checks are run even if one fails, except that 4 and 5 need the build. Exits 1 if any failed.
# The build is in .precommit/, so build/ and its options do not change. The first is slow, the rest incremental.
# pybind11 is installed by pip in .precommit/venv once, which needs a network.
set -uo pipefail
cd "$(dirname "$0")/../.." || exit 1
root=$PWD
dir=$root/.precommit
case "${1:-}" in
  '') ;;
  --clean) rm -rf "$dir" ;;
  *) sed -n '2,/^set /{/^#/p}' "$0"; exit 2 ;;
esac
mkdir -p "$dir"
failed=()

# check NAME COMMAND...: show the output only if the command fails
check() {
  local name=$1 log=$dir/$1.log start=$SECONDS; shift
  if "$@" > "$log" 2>&1; then
    echo "ok    $name ($((SECONDS - start)) s)"
  else
    echo "FAIL  $name ($((SECONDS - start)) s), see $log"
    # the first errors of a build are followed by unrelated output of other jobs
    if ! grep -E -A 4 -m 10 'error:|Error ' "$log"; then tail -n 30 "$log"; fi
    failed+=("$name")
    return 1
  fi
}

configure() {
  cmake -S "$root" -B "$dir" -DEV=ON -DUSE_GTEST=ON -DUSE_PIP=OFF -DUSE_PYBIND11=OFF -DUSE_LTO=OFF \
    -DUSE_PCH=OFF -DCMAKE_CXX_FLAGS=-Werror -DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed
}

build() { cmake --build "$dir" --target unittest -- -k -j"$(nproc)"; }

# cmake only builds the bindings with pip, so compile them here against the plugin libraries
python_bindings() {
  local venv=$dir/venv out=$dir/python ccache=
  if ! "$venv/bin/python" -c "import pybind11" 2> /dev/null; then
    python3 -m venv "$venv" && "$venv/bin/pip" install -q "pybind11>=2.10" || return 1
  fi
  command -v ccache > /dev/null && ccache=ccache
  mkdir -p "$out"
  # shellcheck disable=SC2046
  $ccache "${CXX:-c++}" -std=c++14 -O0 -Wall -Werror -fPIC -fopenmp -fvisibility=hidden -I plugin \
    $("$venv/bin/python" -m pybind11 --includes) -c src/feasst/feasst.cpp -o "$out/_core.o" || return 1
  "${CXX:-c++}" -shared -fopenmp "$out/_core.o" -Wl,--no-as-needed "$dir"/libfeasst*.so \
    -Wl,-rpath,"$dir" -o "$out/_core.so" || return 1
  PYTHONPATH=$out "$venv/bin/python" - << 'EOF'
import _core
mc = _core.MonteCarlo()
_core.parse(mc, """RandomMT19937 seed=123
Configuration cubic_side_length=8 particle_type=lj:/feasst/particle/lj.txt
Potential Model=LennardJones
ThermoParams beta=1 chemical_potential=-1
Metropolis
TrialTranslate
CheckEnergy trials_per_update=100 decimal_places=8
Run until_num_particles=5 particle_type=lj Trial=TrialAdd
Run num_trials=1000""", silent=True)
assert mc.configuration(0).particle(4).num_sites() == 1
EOF
}

if check configure configure; then
  check generated python3 dev/tools/check_generated.py --build_dir .precommit
  check headers python3 dev/tools/check_headers.py
  check ambiguous python3 dev/tools/check_ambiguous.py
  if check build build; then
    check tests python3 dev/tools/unittest_parallel.py --build "$dir"
    check python python_bindings
  fi
fi

if (( ${#failed[@]} )); then
  echo "FAILED: ${failed[*]}"
  exit 1
fi
echo "All checks passed."

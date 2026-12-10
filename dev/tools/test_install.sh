#!/bin/bash
# Check an installed feasst (pip install of a wheel or sdist), from any directory.
# Usage: dev/tools/test_install.sh [VERSION]   # with the python and feasst of the install on PATH
# Used by cibuildwheel (pyproject.toml) and dev/tools/test_containers.sh.
set -euo pipefail
version=${1:-}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT; cd "$tmp"
python -c "import feasst._core; from importlib.metadata import version as v; print('feasst', v('feasst'))"
[[ -z $version ]] || python -c "from importlib.metadata import version as v; assert v('feasst') == '$version', v('feasst')"
command -v feasst-menu > /dev/null
# -m so unittest finds the tests in __main__ (the feasst-menu entry point would run none)
python -m feasst.menu --test 1 > menu_test.log 2>&1 && grep -q '^Ran [1-9]' menu_test.log && grep -q '^OK' menu_test.log \
  || { tail -30 menu_test.log; echo "feasst-menu test failed" >&2; exit 1; }
test -s feasst-menusave_and_run.log || { tail -30 menu_test.log; echo "feasst-menu [Save and run] did not run feasst" >&2; exit 1; }
# /feasst is replaced by the data directory of the install, which a wheel finds at run time
feasst <<'EOF'
MonteCarlo
RandomMT19937 seed=123
Configuration cubic_side_length=8 particle_type=lj:/feasst/particle/lj.txt
Potential Model=LennardJones
ThermoParams beta=1 chemical_potential=-1
Metropolis
TrialTranslate
CheckEnergy trials_per_update=1e3 decimal_places=8
Run until_num_particles=20 particle_type=lj Trial=TrialAdd
Run num_trials=1e4
EOF
echo "install OK"

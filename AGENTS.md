# Instructions for coding agents
- To run simulations instead of developing FEASST, read `src/feasst/.agents/skills/feasst/SKILL.md`.

## Output
- Be concise, even ungrammatical: results first; no preambles, summaries or next steps.
- After editing files, list touched paths only without explaining edits.
- Durable project rules/conventions: add concise AGENTS.md edits; keep this file short.
- Agent memory: only for long-term projects (e.g. state/plan of a major refactor), not rules.

## Design
- C++ API is internal: break it freely. Propose the most elegant design, even a large refactor (ask before implementing if much larger than the request). Update all callers; leave no C++ shims or deprecated wrappers.
- Protected (has users): text interface (names, arguments, defaults, particle files, output formats), Python (names bound in `src/feasst/feasst.cpp`, public functions in `src/feasst/*.py` except `menu.py`), `feasst-menu` command.
- Not protected: tutorials (`tutorial/`, `plugin/*/tutorial/`, `.py` and `.ipynb`), including their arguments and defaults; change them freely, without deprecation warnings.
- Changing a protected interface: ask first, keep the old form working with a deprecation warning, list it in `plugin/change_log.rst`.
- `plugin/change_log.rst` (the GitHub release notes): backwards incompatible or deprecated text/Python interface, no checkpoint restarts; then a one-line-per-item "New features" subsection.
- Changing serialized data: bump `feasst_serialize_version` and accept only the new version; the `ASSERT` must say the class changed and old checkpoints cannot be restarted.
- Header `/** */` comments generate the text interface docs and menu.json: keep them when moving classes.
- The FEASST website is https://feasst.nist.gov. The docs load only the NIST header/footer CSS and logo from another NIST site, to get their updates, with copies in `dev/sphinx/_build/_static` for offline use.

## Building
- Dev build (no LTO, ~2 min cold with ccache):
  `mkdir -p build && cd build && cmake -DEV=ON -DUSE_GTEST=ON -DUSE_PIP=OFF -DUSE_PYBIND11=OFF -DUSE_LTO=OFF -DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed .. && make -j$(nproc) unittest`
- Before committing C++, plugin or `src/feasst/menu.py` changes: `dev/tools/precommit.sh` (generated files, headers, warnings, fast tests, Python bindings; own build in `.precommit/`). Commit the regenerated feasst.h/menu.json.
- g++ 11 (nightly, Ubuntu 22.04): construct classes with `X(argtype({{"k", "v"}}))`, not `X({{"k", "v"}})` (ambiguous with the copy constructor; `dev/tools/check_ambiguous.py`). Verify with `dev/tools/test_containers.sh --mode dev ubuntu:22.04`.
- Compile time: keep destructors/copies/synchronize_ of big classes out of line; check with `python3 dev/tools/weak_symbols.py build --feasst`.
- Generated, never edit: `plugin/*/doc/*.rst` (from `dev/tools/depend.py`; run in build/: `python3 ../dev/tools/depend.py -s ../`); `pyproject.toml` (by cmake from `dev/sphinx/*.in`); `README.rst` (GitHub), `README_html.rst` (docs, untracked), `README_pypi.md` (all from `dev/sphinx/README.rst.in` by `dev/tools/readme.py`; `.. if github html pypi`/`.. endif` blocks, relative links made absolute).
- `pip install .`: prefix `CMAKE_BUILD_PARALLEL_LEVEL=$(nproc)`.

## Releasing
- `dev/tools/release.sh VER` dry-runs to origin `release-test/*`, `test-*` tags and testpypi; only `--publish` touches usnistgov/feasst and pypi.
- never change LICENSE.rst and DISCLAIMER.rst

## Testing (run from build/ or repo root as shown)
- All fast tests (~2 s): `python3 dev/tools/unittest_parallel.py [--gtest_filter=...]`
- Refactor check: `--gtest_filter=Trajectory.*:VisitModel*`; energies must agree to round-off, a changed hash alone is not a failure.
- Tutorials write files shared between jobs only if `queue_id == -1`, because queued jobs run `parse()` again.
- New tests must run in under 0.1 s; otherwise put LONG in the name and explain why.

## Benchmarking
- Never time the dev build. Use `dev/tools/benchmark.py` (usage: `--help`; never build in `.benchmark/` by hand), always with `--filter`, well under a minute.
- Uncommitted (tracked files only) vs HEAD: `run`, then `dirty`, both with e.g. `--filter spce_liquid,NVT_BENCHMARK --repeat 3`. Always `run` HEAD again first; stored timings drift.
- Report small differences as they are; those below the spread (max−min of `--repeat`) are noise.
- Hotspots: `dirty --profile --filter ...`.

# Instructions for coding agents

## Output
- Be concise; sacrifice grammar for concision.
- Lead with results; skip preambles, summaries, and next steps.
- Answer questions in 3 sentences or fewer unless asked to elaborate.
- After editing files, list touched paths only without explaining edits.
- Durable project rules/conventions: add concise AGENTS.md edits; keep this file short.
- Agent memory: only for long-term projects (e.g. state/plan of a major refactor), not rules.

## Building
- Dev build (no LTO, ~2 min cold with ccache):
  `mkdir -p build && cd build && cmake -DUSE_GTEST=ON -DUSE_PIP=OFF -DUSE_PYBIND11=OFF -DUSE_LTO=OFF -DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed .. && make -j$(nproc) unittest`
- After changing public headers or plugins: `python3 dev/tools/check_generated.py`; commit the regenerated feasst.h/menu.json.
- Before committing include changes: `python3 dev/tools/check_headers.py` (each header must compile alone, ~15 s), and build with `-DUSE_PCH=OFF` so the precompiled header can't hide a missing include.
- Compile time: keep destructors/copies/synchronize_ of big classes out of line; check with `python3 dev/tools/weak_symbols.py build --feasst`.
- `pip install .`: prefix `CMAKE_BUILD_PARALLEL_LEVEL=$(nproc)`.

## Testing (run from build/ or repo root as shown)
- All fast tests (~2 s): `python3 dev/tools/unittest_parallel.py [--gtest_filter=...]`
- Refactor check: `--gtest_filter=Trajectory.*:VisitModel*`; energies must agree to round-off, a changed hash alone is not a failure.
- New tests must run in under 0.1 s; otherwise put LONG in the name and explain why.

## Benchmarking
- Never time the dev build. Use `dev/tools/benchmark.py` (LTO, `.benchmark/` worktree; never build there by hand), always with `--filter`.
- Uncommitted vs HEAD: `python3 dev/tools/benchmark.py dirty --filter spce_liquid,NVT_BENCHMARK --repeat 3` (tracked files only; needs HEAD timings from `run`).
- Commits: `... run [REV...]`; show: `... show`; hotspots: `... dirty --profile --filter ...`.
- Keep runs well under a minute (few short repeats); report small differences as they are.
- Changes smaller than the spread (max−min of `--repeat`) are noise.

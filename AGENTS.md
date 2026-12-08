# Instructions for coding agents

## Changing C++ code

- Plugins depend on each other. After changing an interface (e.g., a virtual
  function in `monte_carlo` or `system`), search all of `plugin/` for its uses and
  update them.
- Before calling the work done, build and test with all of the default plugins:

  ```
  mkdir -p build && cd build
  cmake -DUSE_GTEST=ON ..
  make unittest -j$(nproc)
  ./bin/unittest --gtest_filter=-*LONG
  ```

- Never remove plugins from `FEASST_PLUGINS` in the main `CMakeLists.txt` to
  compile faster.

## Benchmarks

- `python3 dev/tools/benchmark.py run` times the BENCHMARK unittests of HEAD, not
  of uncommitted changes.
- It compiles only the plugins required by the benchmarks, in a separate worktree.
  It measures speed and does not verify correctness. It does not replace the
  build and test above.

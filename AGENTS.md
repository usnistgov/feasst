# Instructions for coding agents

## Output
- Be concise; sacrifice grammar for concision.
- Lead with results; skip preambles, summaries, and next steps.
- Answer questions in 3 sentences or fewer unless asked to elaborate.
- After editing files, list touched paths only without explaining edits.

## Testing & Benchmarking
- Run all fast unit tests: `bash build/bin/unittest --gtest_filter=-*LONG`
- Run a single test target: `bash build/bin/unittest --gtest_filter=<pattern>`
- Run benchmarks: `bash build/bin/unittest --gtest_filter=*BENCHMARK*`

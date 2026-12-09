"""
Run the unittests in parallel gtest shards, each in its own directory so that
tests that write the same tmp/ files do not collide.

  python3 dev/tools/unittest_parallel.py                    # fast tests (-*LONG)
  python3 dev/tools/unittest_parallel.py --gtest_filter=Trajectory.*
  python3 dev/tools/unittest_parallel.py --jobs 8 --build build
  python3 dev/tools/unittest_parallel.py --prefix "valgrind --error-exitcode=1"

Tests read data with paths relative to build/ (e.g., ../plugin), so each shard
runs in <build>/shards/<i>/build, next to links to plugin and particle.
Prints the failed tests and the output of each failed shard. Exits 1 on failure.

OMP_NUM_THREADS defaults to 2: with one OpenMP team per core per shard, the run
is 2-3x slower, and Clones.lj_fh needs 2 threads.
"""

import argparse
import os
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LINKS = ('plugin', 'particle')

def shard_dir(build, index):
    """Return the working directory of a shard, after creating it."""
    parent = build / 'shards' / str(index)
    (parent / 'build' / 'tmp').mkdir(parents=True, exist_ok=True)
    for name in LINKS:
        link = parent / name
        if not link.is_symlink():
            link.symlink_to(ROOT / name)
    return parent / 'build'

def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--jobs', type=int, default=os.cpu_count(), help='number of shards')
    parser.add_argument('--build', default=str(ROOT / 'build'), help='build directory with bin/unittest')
    parser.add_argument('--gtest_filter', default='-*LONG')
    parser.add_argument('--prefix', default='',
                        help='command to run each shard with, e.g., "valgrind --error-exitcode=1"')
    args, extra = parser.parse_known_args()
    build = Path(args.build).resolve()
    binary = build / 'bin' / 'unittest'
    if not binary.exists():
        sys.exit(f'{binary} not found. See AGENTS.md to build it.')
    start = time.time()
    procs = []
    for index in range(args.jobs):
        env = dict({'OMP_NUM_THREADS': '2'}, **os.environ)
        env.update(GTEST_TOTAL_SHARDS=str(args.jobs), GTEST_SHARD_INDEX=str(index))
        procs.append(subprocess.Popen(
            [*shlex.split(args.prefix), str(binary), f'--gtest_filter={args.gtest_filter}', '--gtest_color=no', *extra],
            cwd=shard_dir(build, index), env=env, text=True, errors='replace',
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT))
    passed, failed, bad = 0, [], []
    for index, proc in enumerate(procs):
        out = proc.communicate()[0]
        passed += sum(int(n) for n in re.findall(r'^\[  PASSED  \] (\d+) test', out, re.MULTILINE))
        failed += re.findall(r'^\[  FAILED  \] (\S+\.\S+)', out, re.MULTILINE)
        if proc.returncode != 0:
            bad.append((index, proc.returncode, out))
            if proc.returncode < 0:  # crashed in the last test that started
                failed += re.findall(r'^\[ RUN      \] (\S+)', out, re.MULTILINE)[-1:]
    failed = sorted(set(failed))
    for index, code, out in bad:
        print(f'===== shard {index} exited with {code} =====')
        print(out[-4000:])
    print(f'{passed} passed, {len(failed)} failed, {len(bad)} of {args.jobs} shards failed, '
          f'{time.time() - start:.1f} s')
    for name in failed:
        print('FAILED', name)
    sys.exit(1 if bad else 0)

if __name__ == '__main__':
    main()

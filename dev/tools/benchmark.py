"""
Time the BENCHMARK unittests of HEAD and compare with the last tag, or show how
the timings change with each commit since the last tag.

  python3 dev/tools/benchmark.py              # compare HEAD with the last tag
  python3 dev/tools/benchmark.py show         # show all stored timings
  python3 dev/tools/benchmark.py run          # time HEAD, then show all
  python3 dev/tools/benchmark.py run REV ...  # time these commits, then show all
  python3 dev/tools/benchmark.py run --all    # time all commits not yet stored

The comparison only times HEAD or the tag if their timings are not yet stored.
Use "run" to time a commit again.

Each commit is built in a separate git worktree (build/benchmark), so that the
working directory is not changed. Every commit is timed with the benchmarks in
the current working directory, and not with those of the commit, so that the
timings are comparable. If a benchmark is edited, its old timings are ignored.

Only the plugins required by the benchmarks are compiled. These are found from
the #include lines, so a benchmark that names a class only in a string (e.g.,
{"Model", "SquareWell"}) must also include a header from the plugin of that class.

Timings are stored by host name in dev/benchmarks.json (not tracked by git).
"""

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORKTREE = ROOT / 'build' / 'benchmark'
STORE = ROOT / 'dev' / 'benchmarks.json'
TEST = re.compile(r'^TEST\(\w+, *(\w+)\) *\{.*?^\}\n', re.MULTILINE | re.DOTALL)
PLUGINS = re.compile(r'^( *set\(FEASST_PLUGINS ")(threads;[\w;]+)("\))', re.MULTILINE)
LABEL_WIDTH = 36
CELL_WIDTH = 24

def git(*args, cwd=ROOT):
    """Return the output of a git command."""
    return subprocess.run(['git', *args], cwd=cwd, check=True, text=True,
                          stdout=subprocess.PIPE).stdout.strip()

def find_benchmarks():
    """
    Return the test files with only their benchmarks, and a hash of each benchmark.
    Files without any tests are also returned, because they define helper functions.
    """
    files, hashes = {}, {}
    for path in sorted(ROOT.glob('plugin/*/test/*.cpp')):
        text = path.read_text()
        tests = {m[1]: m[0] for m in TEST.finditer(text) if 'BENCHMARK' in m[1]}
        if tests or not re.search(r'^TEST', text, re.MULTILINE):
            files[path.relative_to(ROOT)] = TEST.sub(
                lambda m: m[0] if 'BENCHMARK' in m[1] else '', text)
        for name, body in tests.items():
            hashes[name] = hashlib.sha1(body.encode()).hexdigest()[:10]
    return files, hashes

def load():
    """Return the stored timings of all hosts."""
    return json.loads(STORE.read_text()) if STORE.exists() else {}

def save(sha, timings):
    """Store the timings of one commit."""
    store = load()
    store.setdefault(platform.node(), {}).setdefault(sha, {}).update(timings)
    tmp = STORE.with_suffix('.tmp.json')
    tmp.write_text(json.dumps(store, indent=1, sort_keys=True))
    tmp.replace(STORE)

def remove_unused_plugins(files):
    """
    Remove plugins not required by the benchmarks from CMakeLists.txt in the worktree.
    Do not use cmake -DFEASST_PLUGINS, because that also enables EV and its compiler flags.
    """
    cmake = WORKTREE / 'CMakeLists.txt'
    text = cmake.read_text()
    match = PLUGINS.search(text)
    if not match:
        print('  FEASST_PLUGINS not found in CMakeLists.txt, so all plugins are compiled')
        return
    available = match[2].split(';')
    todo = {path.parts[1] for path, test in files.items() if TEST.search(test)}
    required = set()
    while todo:
        plugin = todo.pop()
        required.add(plugin)
        found = set()
        for folder in ('src', 'include', 'test'):
            for path in (WORKTREE / 'plugin' / plugin / folder).glob('*.[ch]*'):
                found.update(re.findall(r'^ *#include "(\w+)/', path.read_text(), re.MULTILINE))
        # CMakeLists.txt may also link plugins that are not included
        for libs in re.findall(rf'target_link_libraries\(feasst{plugin} ([^)]*)\)', text):
            found.update(re.findall(r'\bfeasst(\w+)', libs))
        todo |= (found & set(available)) - required
    plugins = [plugin for plugin in available if plugin in required]
    print(f'  compiling {len(plugins)} of {len(available)} plugins: {" ".join(plugins)}', flush=True)
    cmake.write_text(PLUGINS.sub(lambda m: m[1] + ';'.join(plugins) + m[3], text, count=1))

def build(sha, files, jobs):
    """Build a commit with only the current benchmarks as its unittests."""
    if not (WORKTREE / '.git').exists():
        git('worktree', 'prune')
        git('worktree', 'add', '--force', '--detach', str(WORKTREE), sha)
    # Never force a checkout anywhere but in the benchmark worktree.
    assert Path(git('rev-parse', '--show-toplevel', cwd=WORKTREE)) == WORKTREE
    git('checkout', '--quiet', '--force', '--detach', sha, cwd=WORKTREE)
    for path in WORKTREE.glob('plugin/*/test/*.cpp'):
        path.unlink()
    for path, text in files.items():
        (WORKTREE / path).parent.mkdir(parents=True, exist_ok=True)
        (WORKTREE / path).write_text(text)
        for header in (ROOT / path).parent.glob('*.h'):
            shutil.copy(header, (WORKTREE / path).parent)
    remove_unused_plugins(files)
    build_dir = WORKTREE / 'build'
    build_dir.mkdir(exist_ok=True)
    with open(build_dir / 'benchmark.log', 'w') as log:
        for cmd in (['cmake', '-DUSE_GTEST=ON', '-DUSE_PIP=OFF', '-DUSE_PYBIND11=OFF', '..'],
                    ['make', 'unittest', f'-j{jobs}']):
            if subprocess.run(cmd, cwd=build_dir, stdout=log, stderr=log).returncode != 0:
                return False
    return True

def time_benchmarks(hashes, repeat):
    """Return the fastest time of each benchmark, or None if it did not pass."""
    seconds = {name: [] for name in hashes}
    for _ in range(repeat):
        out = subprocess.run(['./bin/unittest', '--gtest_filter=*BENCHMARK*', '--gtest_color=no'],
                             cwd=WORKTREE / 'build', text=True, errors='replace',
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
        for name, msec in re.findall(r'\[ +OK \] \w+\.(\w+) \((\d+) ms\)', out):
            seconds[name].append(int(msec) / 1000)
    return {name: {'seconds': min(secs, default=None), 'hash': hashes[name]}
            for name, secs in seconds.items()}

def run(shas, files, hashes, args):
    """Build, time and store each commit."""
    for index, sha in enumerate(shas):
        title = git('log', '-1', '--format=%h %s', sha)
        print(f'[{index + 1}/{len(shas)}] {title[:70]}', flush=True)
        if not build(sha, files, args.jobs):
            print(f'  build failed, skipped. See {WORKTREE}/build/benchmark.log')
            continue
        timings = time_benchmarks(hashes, args.repeat)
        save(sha, timings)
        failed = [name for name, timing in timings.items() if timing['seconds'] is None]
        if failed:
            print('  did not pass:', ', '.join(failed))

def cell(new, old, color):
    """Return the time in seconds, and its change in seconds and percent."""
    if new is None:
        return '-'.rjust(CELL_WIDTH)
    if not old:
        return f'{new:8.3f}'.ljust(CELL_WIDTH)
    change = f'{new - old:+8.3f}{100 * (new - old) / old:+7.1f}%'
    if color and new != old:
        change = f'\033[{32 if new < old else 31}m{change}\033[0m'
    return f'{new:8.3f}{change}'

def show(shas, since, timings, hashes, color):
    """Print the timings, from the oldest to the newest commit."""
    def seconds(sha, name):
        timing = timings.get(sha, {}).get(name, {})
        return timing.get('seconds') if timing.get('hash') == hashes[name] else None
    rows = [sha for sha in shas if any(seconds(sha, name) is not None for name in hashes)]
    if rows:
        names = list(hashes)
        width = shutil.get_terminal_size((160, 24)).columns
        per_table = max(1, (width - LABEL_WIDTH) // CELL_WIDTH)
        for start in range(0, len(names), per_table):
            table = names[start:start + per_table]
            print('\n' + 'seconds, change, % change'.ljust(LABEL_WIDTH) + ''.join(
                re.sub('_BENCHMARK|_LONG', '', name)[:CELL_WIDTH - 2].rjust(CELL_WIDTH)
                for name in table))
            first, last = {}, {}
            for sha in rows:
                label = git('log', '-1', '--format=%h %s', sha)[:LABEL_WIDTH - 1]
                line = label.ljust(LABEL_WIDTH)
                for name in table:
                    new = seconds(sha, name)
                    line += cell(new, last.get(name), color)
                    if new is not None:
                        first.setdefault(name, new)
                        last[name] = new
                print(line)
            if len(rows) > 2:
                oldest = since if rows[0] == shas[0] else git('rev-parse', '--short', rows[0])
                print(f'total since {oldest}'[:LABEL_WIDTH - 1].ljust(LABEL_WIDTH) + ''.join(
                    cell(last.get(name), first.get(name), color) for name in table))
        print('\nEach change is relative to the previous commit shown.')
    if len(rows) < len(shas):
        print(f'{len(shas) - len(rows)} of {len(shas)} commits from {since} have no timings. '
              'Use "run" for HEAD or "run --all" for all.')

def main():
    """Parse the arguments, time commits if requested and show the timings."""
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('command', nargs='?', choices=['compare', 'show', 'run'],
                        default='compare')
    parser.add_argument('revs', nargs='*', metavar='REV', help='commits to run (default: HEAD)')
    parser.add_argument('--all', action='store_true', help='run all commits without timings')
    parser.add_argument('--since', help='oldest commit or tag (default: the last tag)')
    parser.add_argument('--repeat', type=int, default=1, help='keep the fastest of this many runs')
    parser.add_argument('--jobs', type=int, default=os.cpu_count(), help='for make -j')
    parser.add_argument('--color', action='store_true', help='color even if piped (e.g., less -R)')
    args = parser.parse_args()
    if args.command != 'run' and (args.revs or args.all):
        parser.error('commits and --all require "run"')
    if args.repeat < 1:
        parser.error('--repeat must be at least 1')

    since = args.since or git('describe', '--tags', '--abbrev=0')
    shas = [git('rev-parse', since + '^{commit}')]
    shas += git('rev-list', '--reverse', '--first-parent', since + '..HEAD').split()
    if args.command == 'compare':
        shas = list(dict.fromkeys([shas[0], shas[-1]]))  # only one if HEAD is the tag
    files, hashes = find_benchmarks()
    if args.command != 'show':
        if args.all or args.command == 'compare':
            stored = load().get(platform.node(), {})
            todo = [sha for sha in reversed(shas) if any(
                stored.get(sha, {}).get(name, {}).get('hash') != hashes[name] for name in hashes)]
        else:
            todo = [git('rev-parse', rev + '^{commit}') for rev in args.revs or ['HEAD']]
        run(todo, files, hashes, args)
    show(shas, since, load().get(platform.node(), {}), hashes, args.color or sys.stdout.isatty())

if __name__ == '__main__':
    main()

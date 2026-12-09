"""
Time the BENCHMARK unittests of HEAD and compare with the last tag, or show how
the timings change with each commit since the last tag.

  python3 dev/tools/benchmark.py              # compare HEAD with the last tag
  python3 dev/tools/benchmark.py show         # show all stored timings
  python3 dev/tools/benchmark.py run          # time HEAD, then show all
  python3 dev/tools/benchmark.py run REV ...  # time these commits, then show all
  python3 dev/tools/benchmark.py run --all    # time all commits not yet stored
  python3 dev/tools/benchmark.py dirty        # time uncommitted changes vs HEAD
  python3 dev/tools/benchmark.py dirty --filter spce_liquid  # only some benchmarks

The comparison only times HEAD or the tag if their timings are not yet stored.
Use "run" to time a commit again.

Each commit is built in a separate git worktree (.benchmark), so that the
working directory is not changed, and removing build/ keeps its builds. Every commit is timed with the benchmarks in
the current working directory, and not with those of the commit, so that the
timings are comparable. If a benchmark is edited, its old timings are ignored.

Only the plugins required by the benchmarks are compiled. These are found from
the #include lines, so a benchmark that names a class only in a string (e.g.,
{"Model", "SquareWell"}) must also include a header from the plugin of that class.

Each commit is built with link-time optimization (cmake -DUSE_LTO=ON), so that
functions of one plugin may be inlined in another, as in an optimized release.
Commits before USE_LTO was added are skipped. If the last tag is one of these,
the default --since is the commit that added USE_LTO. Use --no-lto to build with
shared plugin libraries instead, as for C++ users who link them. Each kind of
build has its own build directory in the worktree, and its own timings.

Timings are stored by host name in dev/benchmarks.json (not tracked by git), with
" lto" appended to the host name for builds with LTO.

Only one benchmark.py may use the worktree at a time. A run that finds the
worktree in use exits instead of waiting.

"dirty" times the tracked changes of the working directory (from git stash create,
so new files must be added with git add first), and does not store the timings.
It compares them with the stored timings of HEAD.

"dirty --profile" builds with -g (in its own build directory), records the
benchmarks with perf and prints the functions that take the most time.

--filter keeps only the benchmarks whose names contain one of these substrings
(comma separated), to keep runs short.
"""

import argparse
import fcntl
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
WORKTREE = ROOT / '.benchmark'
STORE = ROOT / 'dev' / 'benchmarks.json'
TEST = re.compile(r'^TEST\(\w+, *(\w+)\) *\{.*?^\}\n', re.MULTILINE | re.DOTALL)
PLUGINS = re.compile(r'^( *set\(FEASST_PLUGINS ")(threads;[\w;]+)("\))', re.MULTILINE)
LOCK = ROOT / '.benchmark.lock'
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

def host(lto):
    """Return the key of the timings of this host and kind of build."""
    return platform.node() + (' lto' if lto else '')

def build_dir(lto, profile=False):
    """Return the build directory in the worktree for this kind of build."""
    return WORKTREE / (('build' if lto else 'build-nolto') + ('-profile' if profile else ''))

def lock():
    """Return an open lock file, or exit if another benchmark.py uses the worktree."""
    LOCK.parent.mkdir(exist_ok=True)
    file = open(LOCK, 'w')
    try:
        fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        sys.exit(f'Another benchmark.py is using {WORKTREE} (lock: {LOCK}).')
    return file

def save(sha, timings, lto):
    """Store the timings of one commit."""
    store = load()
    store.setdefault(host(lto), {}).setdefault(sha, {}).update(timings)
    tmp = STORE.with_suffix('.tmp.json')
    tmp.write_text(json.dumps(store, indent=1, sort_keys=True))
    tmp.replace(STORE)

def lto_commit():
    """Return the commit that added USE_LTO to CMakeLists.txt."""
    return git('log', '--reverse', '--format=%H', '-S', 'option(USE_LTO', '--',
               'CMakeLists.txt').split()[0]

def has_lto(sha, lto):
    """Return True if the commit can be built with USE_LTO."""
    return subprocess.run(['git', 'merge-base', '--is-ancestor', lto, sha],
                          cwd=ROOT).returncode == 0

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

def build(sha, files, jobs, lto, profile=False):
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
    directory = build_dir(lto, profile)
    directory.mkdir(exist_ok=True)
    cmake = ['cmake', '-DUSE_GTEST=ON', '-DUSE_PIP=OFF', '-DUSE_PYBIND11=OFF',
             '-DCMAKE_CXX_FLAGS=' + ('-g -fno-omit-frame-pointer' if profile else '')]
    if lto:
        cmake += ['-DUSE_LTO=ON']
    else:
        # The benchmarks name some classes only in strings (e.g., "Run"), so keep
        # the plugin libraries that unittest does not otherwise reference.
        cmake += ['-DUSE_LTO=OFF', '-DCMAKE_EXE_LINKER_FLAGS=-Wl,--no-as-needed']
    with open(directory / 'benchmark.log', 'w') as log:
        for cmd in (cmake + ['..'], ['make', 'unittest', f'-j{jobs}']):
            if subprocess.run(cmd, cwd=directory, stdout=log, stderr=log).returncode != 0:
                return False
    return True

def time_benchmarks(hashes, repeat, lto):
    """Return the fastest time of each benchmark, or None if it did not pass."""
    seconds = {name: [] for name in hashes}
    gtest_filter = ':'.join(f'*.{name}' for name in hashes)
    for _ in range(repeat):
        out = subprocess.run(['./bin/unittest', f'--gtest_filter={gtest_filter}', '--gtest_color=no'],
                             cwd=build_dir(lto), text=True, errors='replace',
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
        for name, msec in re.findall(r'\[ +OK \] \w+\.(\w+) \((\d+) ms\)', out):
            if name in seconds:
                seconds[name].append(int(msec) / 1000)
    return {name: {'seconds': min(secs, default=None), 'hash': hashes[name],
                   'spread': max(secs) - min(secs) if secs else None}
            for name, secs in seconds.items()}

def profile(hashes, lto):
    """Record the benchmarks with perf and print the functions that take the most time."""
    directory = build_dir(lto, True)
    gtest_filter = ':'.join(f'*.{name}' for name in hashes)
    data = directory / 'perf.data'
    subprocess.run(['perf', 'record', '-q', '-o', str(data), './bin/unittest',
                    f'--gtest_filter={gtest_filter}'], cwd=directory, check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    report = subprocess.run(['perf', 'report', '-i', str(data), '--stdio', '--no-children',
                             '--percent-limit', '1', '--sort', 'symbol', '-g', 'none'], cwd=directory,
                            text=True, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout
    print('\n'.join(re.sub(r'[\s-]+$', '', line) for line in report.splitlines()
                    if line.strip() and not line.startswith('#')))
    print(f'\nFull data: perf report -i {data}')

def run(shas, files, hashes, args):
    """Build, time and store each commit."""
    lto = lto_commit()
    for index, sha in enumerate(shas):
        title = git('log', '-1', '--format=%h %s', sha)
        print(f'[{index + 1}/{len(shas)}] {title[:70]}', flush=True)
        if args.lto and not has_lto(sha, lto):
            print('  no USE_LTO, skipped (see --no-lto)')
            continue
        if not build(sha, files, args.jobs, args.lto):
            print(f'  build failed, skipped. See {build_dir(args.lto)}/benchmark.log')
            continue
        timings = time_benchmarks(hashes, args.repeat, args.lto)
        save(sha, timings, args.lto)
        failed = [name for name, timing in timings.items() if timing['seconds'] is None]
        if failed:
            print('  did not pass:', ', '.join(failed))

def dirty(files, hashes, args):
    """Build and time the tracked changes of the working directory, without storing."""
    head = git('rev-parse', 'HEAD')
    sha = git('stash', 'create') or head
    print(('profiling ' if args.profile else 'timing ') + ('uncommitted changes' if sha != head else 'HEAD (no changes)'), flush=True)
    if not build(sha, files, args.jobs, args.lto, args.profile):
        sys.exit(f'build failed. See {build_dir(args.lto, args.profile)}/benchmark.log')
    if args.profile:
        profile(hashes, args.lto)
        return
    timings = time_benchmarks(hashes, args.repeat, args.lto)
    stored = load().get(host(args.lto), {}).get(head, {})
    color = args.color or sys.stdout.isatty()
    print('\n' + 'benchmark'.ljust(LABEL_WIDTH) + 'HEAD'.rjust(8)
          + '  dirty, change, % change'.ljust(CELL_WIDTH) + '  spread')
    for name, timing in timings.items():
        old = stored.get(name, {})
        old = old.get('seconds') if old.get('hash') == hashes[name] else None
        print(re.sub('_BENCHMARK|_LONG', '', name)[:LABEL_WIDTH - 1].ljust(LABEL_WIDTH)
              + (f'{old:8.3f}' if old else '-'.rjust(8)) + cell(timing['seconds'], old, color)
              + (f'{timing["spread"]:8.3f}' if timing['spread'] is not None else ''))
    if not stored:
        print('HEAD has no stored timings. Use "run" to time it.')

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
    parser.add_argument('command', nargs='?', choices=['compare', 'show', 'run', 'dirty'],
                        default='compare')
    parser.add_argument('revs', nargs='*', metavar='REV', help='commits to run (default: HEAD)')
    parser.add_argument('--all', action='store_true', help='run all commits without timings')
    parser.add_argument('--since', help='oldest commit or tag (default: the last tag, or the commit that added USE_LTO)')
    parser.add_argument('--repeat', type=int, default=1, help='keep the fastest of this many runs')
    parser.add_argument('--jobs', type=int, default=os.cpu_count(), help='for make -j')
    parser.add_argument('--no-lto', dest='lto', action='store_false',
                        help='build with shared plugin libraries instead of LTO')
    parser.add_argument('--filter', help='only benchmarks whose names contain one of these '
                        'comma-separated substrings')
    parser.add_argument('--profile', action='store_true',
                        help='with dirty: profile with perf instead of timing')
    parser.add_argument('--color', action='store_true', help='color even if piped (e.g., less -R)')
    args = parser.parse_intermixed_args()
    if args.command != 'run' and (args.revs or args.all):
        parser.error('commits and --all require "run"')
    if args.profile and args.command != 'dirty':
        parser.error('--profile requires "dirty"')
    if args.repeat < 1:
        parser.error('--repeat must be at least 1')

    since = args.since or git('describe', '--tags', '--abbrev=0')
    if args.lto and not args.since and not has_lto(since, lto_commit()):
        since = git('rev-parse', '--short', lto_commit())
    shas = [git('rev-parse', since + '^{commit}')]
    shas += git('rev-list', '--reverse', '--first-parent', since + '..HEAD').split()
    if args.command == 'compare':
        shas = list(dict.fromkeys([shas[0], shas[-1]]))  # only one if HEAD is the tag
    files, hashes = find_benchmarks()
    if args.filter:
        hashes = {name: h for name, h in hashes.items()
                  if any(part in name for part in args.filter.split(','))}
        if not hashes:
            parser.error(f'no benchmark matches --filter {args.filter}')
    if args.command == 'dirty':
        lock_file = lock()  # held until exit
        dirty(files, hashes, args)
        return
    if args.command != 'show':
        lock_file = lock()  # held until exit
        if args.all or args.command == 'compare':
            stored = load().get(host(args.lto), {})
            todo = [sha for sha in reversed(shas) if any(
                stored.get(sha, {}).get(name, {}).get('hash') != hashes[name] for name in hashes)]
        else:
            todo = [git('rev-parse', rev + '^{commit}') for rev in args.revs or ['HEAD']]
        run(todo, files, hashes, args)
    show(shas, since, load().get(host(args.lto), {}), hashes, args.color or sys.stdout.isatty())

if __name__ == '__main__':
    main()

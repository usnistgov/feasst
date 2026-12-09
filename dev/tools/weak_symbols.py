#!/usr/bin/env python3
"""Rank code duplicated across object files (weak/COMDAT symbols).

Inline or implicit functions (e.g., destructors and copy constructors of
classes with many container members) are compiled and optimized in every
translation unit that uses them. Moving the largest of these out of line
reduces compile time.

Usage: python3 dev/tools/weak_symbols.py [BUILD_DIR] [--top N] [--feasst]
"""

import argparse
import collections
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor


def symbols(paths):
    out = subprocess.run(['nm', '-C', '-S', '--defined-only'] + paths,
                         capture_output=True, text=True, check=False).stdout
    result = []
    for line in out.splitlines():
        parts = line.split(' ', 3)
        if len(parts) == 4 and parts[2] in ('W', 'w'):
            result.append((int(parts[1], 16), parts[3]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('build_dir', nargs='?', default='build')
    parser.add_argument('--top', type=int, default=40)
    parser.add_argument('--feasst', action='store_true',
                        help='only list symbols in namespace feasst')
    args = parser.parse_args()
    objs = []
    for root, _, files in os.walk(args.build_dir):
        objs += [os.path.join(root, f) for f in files
                 if f.endswith('.o') and 'cmake_pch' not in f]
    chunks = [objs[i:i + 20] for i in range(0, len(objs), 20)]
    size = collections.Counter()
    copies = collections.Counter()
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        for syms in pool.map(symbols, chunks):
            for sz, name in syms:
                size[name] += sz
                copies[name] += 1
    total = sum(size.values())
    feasst = sum(v for k, v in size.items() if k.startswith('feasst::'))
    print(f'{len(objs)} objects, weak bytes {total}, feasst:: {feasst}')
    print('bytes copies symbol')
    shown = 0
    for name, sz in size.most_common():
        if args.feasst and not name.startswith('feasst::'):
            continue
        print(sz, copies[name], name[:150])
        shown += 1
        if shown >= args.top:
            break


if __name__ == '__main__':
    main()

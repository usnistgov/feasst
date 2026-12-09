"""
Check that each plugin header compiles on its own (includes what it uses).

Usage: python3 dev/tools/check_headers.py [--cxx g++] [--jobs N]

Only the default plugins in CMakeLists.txt are checked, because the optional
plugins (e.g., fftw, mpi) need external libraries.
"""

import argparse
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

SOURCE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
PLUGIN_DIR = os.path.join(SOURCE_DIR, 'plugin')

# Stand-ins for the definitions that CMakeLists.txt gives the compiler.
DEFINES = ['-DFEASST_DIR_=""', '-DFEASST_VERSION_=""', '-DFEASST_VERBOSE_LEVEL_=3']

def default_plugins():
    """ Return the default FEASST_PLUGINS in CMakeLists.txt """
    with open(os.path.join(SOURCE_DIR, 'CMakeLists.txt')) as cmake:
        for line in cmake:
            match = re.match(r'\s*set\(FEASST_PLUGINS "([^"]+)"\)', line)
            if match:
                return match.group(1).split(';')
    sys.exit('Cannot find FEASST_PLUGINS in CMakeLists.txt')

def check(cxx, header):
    """ Return the first error of compiling header alone, or None """
    result = subprocess.run(
        [cxx, '-std=c++17', '-fsyntax-only', '-I', PLUGIN_DIR] + DEFINES + ['-x', 'c++', '-'],
        input='#include "' + header + '"\n', capture_output=True, text=True)
    if result.returncode == 0:
        return None
    errors = [l for l in result.stderr.splitlines() if 'error' in l]
    return errors[0] if errors else result.stderr.strip()

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--cxx', default=os.environ.get('CXX', 'g++'))
    parser.add_argument('--jobs', type=int, default=os.cpu_count())
    args = parser.parse_args()
    headers = []
    for plugin in default_plugins():
        include = os.path.join(PLUGIN_DIR, plugin, 'include')
        headers += sorted(plugin + '/include/' + f for f in os.listdir(include) if f.endswith('.h'))
    with ThreadPoolExecutor(args.jobs) as pool:
        errors = list(pool.map(lambda h: check(args.cxx, h), headers))
    failed = [(h, e) for h, e in zip(headers, errors) if e]
    for header, error in failed:
        print('FAIL', header + ':', error)
    print(len(headers) - len(failed), 'of', len(headers), 'headers compile alone')
    sys.exit(1 if failed else 0)

if __name__ == '__main__':
    main()

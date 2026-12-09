"""
Regenerate the files that cmake -DEV=ON generates, and fail if they differ from
those in git. Run this after changing headers, the public interface or the
generators, then commit the regenerated files.

  python3 dev/tools/check_generated.py              # uses build/plugins.txt
  python3 dev/tools/check_generated.py --build_dir build

The build directory must be a direct child of the source directory, and must
contain plugins.txt (written by cmake), as for cmake -DEV=ON.
"""

import argparse
import os
import subprocess
import sys

SOURCE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
GENERATED = ['plugin/feasst/include/feasst.h', 'src/feasst/data/menu.json']

def main():
    parser = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--build_dir', default='build',
        help='build directory, relative to the source directory (default: build)')
    args = parser.parse_args()
    build_dir = os.path.join(SOURCE_DIR, args.build_dir)
    assert os.path.isfile(os.path.join(build_dir, 'plugins.txt')), \
        'run cmake in ' + build_dir + ' first, to write plugins.txt'
    tools = os.path.join(SOURCE_DIR, 'dev', 'tools')
    menu = os.path.join(SOURCE_DIR, 'src', 'feasst', 'menu.py')
    # The same commands as cmake -DEV=ON in CMakeLists.txt.
    commands = [
        [sys.executable, os.path.join(tools, 'depend.py'), '-s', SOURCE_DIR,
         '--update_doc', '0', '--check_headers', 'OFF'],
        [sys.executable, os.path.join(tools, 'analyze_public_interface.py')],
        [sys.executable, os.path.join(tools, 'inheritance.py')],
        [sys.executable, menu, '--particles', 'public_particles.txt',
         '--descripts', 'public_description.json',
         '--factory', 'public_factories.json',
         '--load', os.path.join(SOURCE_DIR, 'src', 'feasst', 'data', 'menu.json')],
    ]
    for command in commands:
        subprocess.run(command, cwd=build_dir, check=True,
                       stdout=subprocess.DEVNULL)
    diff = subprocess.run(['git', 'diff', '--stat', '--exit-code', '--'] + GENERATED,
                          cwd=SOURCE_DIR, stdout=subprocess.PIPE, text=True)
    if diff.returncode != 0:
        print(diff.stdout, end='')
        print('The generated files changed. Review with git diff, then commit them.')
        return 1
    print('The generated files are up to date.')
    return 0

if __name__ == '__main__':
    sys.exit(main())

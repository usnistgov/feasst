"""
Find constructor calls that g++ 11 rejects as ambiguous but newer compilers accept.

Usage: python3 dev/tools/check_ambiguous.py

A class constructed with a brace list of one key/value pair, such as
  Configuration config({{"particle_type", "lj:lj.txt"}});
is ambiguous with the copy and move constructors in g++ 11 (e.g., Ubuntu 22.04).
Write Configuration config(argtype({{"particle_type", "lj:lj.txt"}})) instead.
Make* functions take only argtype, so they are not ambiguous.
Exits 1 if any are found.
"""

import pathlib
import re
import sys

SOURCE_DIR = pathlib.Path(__file__).resolve().parents[2]
STRING = r'"(?:[^"\\]|\\.)*"\s*'
PATTERN = re.compile(r'\b(?!Make)[A-Z]\w*(\s+\w+)?\(\s*\{\{\s*' + STRING + r',\s*(?:' + STRING + r')+\}\}\s*\)')

def main():
    found = 0
    for path in sorted(SOURCE_DIR.glob('plugin/*/*/*')):
        if path.suffix not in ('.h', '.cpp'):
            continue
        text = path.read_text()
        for match in PATTERN.finditer(text):
            line = text.count('\n', 0, match.start()) + 1
            print(str(path.relative_to(SOURCE_DIR)) + ':' + str(line) + ': ambiguous in g++ 11, use argtype({{...}}): '
                  + ' '.join(match.group(0).split()))
            found += 1
    return 1 if found else 0

if __name__ == '__main__':
    sys.exit(main())

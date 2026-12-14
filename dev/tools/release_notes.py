#!/usr/bin/env python3
"""
Print GitHub release notes (markdown) for VERSION from the change log in plugin/change_log.rst.

The section titled "vOLD to vVERSION" lists the changes that may affect older scripts,
then, optionally, its "New features" subsection.
A .devN suffix of VERSION is ignored, so dry runs use the notes of the release.

  python3 dev/tools/release_notes.py 0.26.0.dev1 [--rst plugin/change_log.rst]
"""

import argparse
import re
import sys

def section(lines, version):
    """ Return the lines of the change log section for version, or None. """
    title = re.compile(r'^v\S+ to v' + re.escape(version) + r'\s*$')
    for i, line in enumerate(lines):
        if title.match(line) and i + 1 < len(lines) and re.match(r'^-{3,}\s*$', lines[i + 1]):
            end = i + 2
            while end < len(lines) and not (end + 1 < len(lines) and re.match(r'^-{3,}\s*$', lines[end + 1])
                                            and lines[end].strip()):
                end += 1
            return lines[i + 2:end]
    return None

def to_markdown(lines):
    """ Convert the rst bullets and subsection titles of a section to markdown. """
    out = ['## Changes that may affect older scripts', '']
    i = 0
    while i < len(lines) and not lines[i].strip():
        i += 1
    while i < len(lines):
        if i + 1 < len(lines) and lines[i].strip() and re.match(r'^\^{3,}\s*$', lines[i + 1]):
            out += ['## ' + lines[i].strip()]
            i += 2
            continue
        out.append(lines[i].replace('``', '`'))
        i += 1
    while out and not out[-1].strip():
        out.pop()
    return '\n'.join(out) + '\n'

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('version', help='release version, e.g., 0.26.0 or 0.26.0.dev1')
    parser.add_argument('--rst', default='plugin/change_log.rst', help='file with the change log')
    args = parser.parse_args()
    version = re.sub(r'\.dev\d+$', '', args.version)
    with open(args.rst, 'r', encoding='utf-8') as file1:
        lines = file1.read().splitlines()
    sec = section(lines, version)
    if sec is None or not any(line.startswith('*') for line in sec):
        sys.exit('No change log section "vOLD to v' + version + '" with entries in ' + args.rst)
    sys.stdout.write(to_markdown(sec))

if __name__ == '__main__':
    main()

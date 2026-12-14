"""
Write the READMEs from dev/sphinx/README.rst.in, after cmake configures it:

  README.rst       GitHub (reST, absolute links)
  README_html.rst  home page of the documentation (reST, relative links)
  README_pypi.md   PyPI (Markdown, absolute links), because PyPI showed reST as raw text

Lines between ".. if TARGET [TARGET ...]" and ".. endif" go only to those
targets (github, html, pypi). Relative links become https://feasst.nist.gov/
links, except in html.

  python3 dev/tools/readme.py CONFIGURED_README_RST_IN SOURCE_DIR
"""

import os
import re
import sys

URL = 'https://feasst.nist.gov/'
OUTPUT = {'github': 'README.rst', 'html': 'README_html.rst', 'pypi': 'README_pypi.md'}
LINK = re.compile(r'`([^`<\n]+?) <([^>\n]+)>`(__?)')

def select(lines, target):
    """Return the lines for target, without the .. if/.. endif markers."""
    out, targets = [], None
    for line in lines:
        if line.startswith('.. if '):
            assert targets is None, 'nested .. if: ' + line
            targets = line.split()[2:]
            assert set(targets) <= set(OUTPUT), 'unknown target: ' + line
        elif line.rstrip() == '.. endif':
            assert targets is not None, 'unmatched .. endif'
            targets = None
        elif targets is None or target in targets:
            out.append(line)
    assert targets is None, 'missing .. endif'
    return out

def absolute(text):
    """Prefix relative link targets with URL."""
    def link(m):
        target = m.group(2) if re.match(r'\w+:', m.group(2)) else URL + m.group(2)
        return '`' + m.group(1) + ' <' + target + '>`' + m.group(3)
    return LINK.sub(link, text)

def markdown(lines):
    """Convert the reST used in the README to Markdown."""
    out, i = [], 0
    while i < len(lines):
        line = lines[i]
        nxt = lines[i + 1] if i + 1 < len(lines) else ''
        if re.fullmatch(r'\*{3,}', line) and i + 2 < len(lines):  # overlined title
            out.append('# ' + nxt.strip())
            i += 3
            continue
        if line.strip() and re.fullmatch(r'[=~-]{3,}', nxt):  # section
            out.append(('## ' if nxt[0] == '=' else '### ') + line.strip())
            i += 2
            continue
        code = re.fullmatch(r'\.\. code-block:: *(\w*)', line)
        if code:
            i += 1
            block = []
            while i < len(lines) and (not lines[i].strip() or lines[i].startswith('   ')):
                block.append(lines[i][4:].rstrip())
                i += 1
            while block and not block[0]:
                block.pop(0)
            while block and not block[-1]:
                block.pop()
            out += ['```' + code.group(1)] + block + ['```', '']
            continue
        assert not line.startswith('.. '), 'no Markdown for: ' + line
        line = re.sub(r'^\* ', '- ', line)
        line = LINK.sub(r'[\1](\2)', line)
        line = re.sub(r'``([^`]+)``', r'`\1`', line)
        out.append(line)
        i += 1
    text = re.sub(r'\n{3,}', '\n\n', '\n'.join(out))
    return text.strip() + '\n'

def main():
    source, source_dir = sys.argv[1:]
    with open(source, encoding='utf-8') as file:
        lines = file.read().splitlines()
    for target, name in OUTPUT.items():
        text = '\n'.join(select(lines, target))
        if target != 'html':
            text = absolute(text)
        if target == 'pypi':
            text = markdown(text.splitlines())
        else:
            text = re.sub(r'\n{3,}', '\n\n', text).strip() + '\n'
        with open(os.path.join(source_dir, name), 'w', encoding='utf-8') as file:
            file.write(text)

if __name__ == '__main__':
    main()

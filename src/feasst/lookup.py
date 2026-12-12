"""
Look up the classes and arguments of the FEASST text interface without the interactive menu.
Used by the commands feasst-menu --doc CLASS and feasst-menu --search WORDS.
"""

import difflib
import json
import re
import textwrap
from importlib.resources import files as libfiles

OPTIONAL = '__optional__'
URL = 'https://feasst.nist.gov/'

def load_data():
    """ Return the data of the menu that was installed with this version of FEASST. """
    with open(str(libfiles('feasst').joinpath('data/menu.json')), 'r', encoding='utf-8') as file1:
        return json.load(file1)

def _clean(text):
    """ Remove line breaks and the markup of doxygen and sphinx """
    text = re.sub(r'(\\ )?:foot(full)?cite(:\w+)?:`[^`]*`', '', text)
    text = re.sub(r':\w+(:\w+)?:`([^`<]*?)( <[^`]*>)?`', r'\2', text)
    for markup in ['\\rst', '\\endrst', '\\f$']:
        text = text.replace(markup, '')
    return ' '.join(text.split())

def arguments(data, name):
    """
    Return the required and then the optional arguments of a class, each as a list of
    pairs of name and description.

    >>> from feasst import lookup
    >>> data = lookup.load_data()
    >>> [arg[0] for arg in lookup.arguments(data, 'TrialAdd')[0]]
    ['particle_type']
    """
    key0 = data['classes'][name]['arguments']
    def pairs(key):
        return [(arg[0], _clean(arg[2])) for arg in data.get(key, [])
                if not arg[0].startswith('[Finish') and arg[2].strip() != '']
    if key0 in data['factory']:  # data[key0] lists the derived classes instead of arguments
        return [], pairs(key0+OPTIONAL)
    return pairs(key0), pairs(key0+OPTIONAL)

def _wrap(text, indent):
    return textwrap.fill(text, width=100, initial_indent=indent, subsequent_indent=indent+'  ',
                         break_long_words=False, break_on_hyphens=False)

def doc(data, name):
    """
    Return the description, arguments and web page of a class as text.
    If there is no such class, raise a KeyError that suggests similar names.

    >>> from feasst import lookup
    >>> data = lookup.load_data()
    >>> 'tunable_param' in lookup.doc(data, 'TrialTranslate')
    True
    """
    classes = data['classes']
    if name not in classes:
        lower = {cls.lower(): cls for cls in classes}
        close = [lower[cls] for cls in difflib.get_close_matches(name.lower(), lower, n=5)]
        raise KeyError('There is no class named "' + name + '" in the text interface.' +
                       (' Did you mean: ' + ', '.join(close) + '?' if close else '') +
                       ' Try: feasst-menu --search WORDS')
    lines = [name]
    for paragraph in classes[name]['descript'].split('\n\n'):
        if paragraph.strip():
            # keep the items of a list on separate lines
            for item in re.split(r'\s(?=- [\w\[])', paragraph.strip()):
                lines.append(_wrap(_clean(item), '  '))
    lines.append('  ' + URL + 'plugin/' + classes[name]['plugin'] + '/doc/' + name + '_arguments.html')
    if name in data['factory']:
        derived = [cls for cls in data['factory'][name] if cls in classes]
        lines += ['', 'Classes of this type:', _wrap(', '.join(derived), '  ')]
    for title, args in zip(['Required arguments:', 'Optional arguments:'], arguments(data, name)):
        if args:
            lines += ['', title] + [_wrap(arg + ': ' + descript, '  ') for arg, descript in args]
    return '\n'.join(lines)

def search(data, words):
    """
    Return the classes, arguments and particle files that contain all of the words as text,
    beginning with the classes that have the words in their name or description.

    >>> from feasst import lookup
    >>> data = lookup.load_data()
    >>> 'VisitModelCell' in lookup.search(data, 'cell list')
    True
    """
    words = words.lower().split()
    def match(text):
        return all(word in text.lower() for word in words)
    def line(name, text):
        return '  ' + textwrap.shorten(name + ': ' + text, width=160, placeholder=' ...')
    classes, args, particles = [], [], []
    for name, cls in data['classes'].items():
        descript = _clean(cls['descript'])
        if match(name + ' ' + descript):
            classes.append(line(name, descript))
        required, optional = arguments(data, name)
        # inherited arguments are listed once for each class, so only show those with a new description
        for arg, descript in required + optional:
            if match(arg + ' ' + descript) and not any(descript == old[1] for old in args):
                args.append((name + ' ' + arg, descript))
    for text, path in data['particles'].values():
        if match(path + ' ' + text):
            particles.append('  /feasst/' + path)
    lines = []
    for title, found in [['Classes:', classes],
                         ['Arguments (class argument):', [line(*arg) for arg in args]],
                         ['Particle files:', particles]]:
        if found:
            lines += [title] + found
    if not lines:
        return 'Nothing found. Try fewer words, or see ' + URL + 'plugin/text_interface.html'
    return '\n'.join(lines + ['For all arguments of a class: feasst-menu --doc CLASS'])

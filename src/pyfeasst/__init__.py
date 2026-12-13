"""Deprecated. pyfeasst was renamed feasst."""

import sys
import warnings
import feasst

warnings.warn('pyfeasst is deprecated. Use feasst instead.', DeprecationWarning, stacklevel=2)
sys.modules[__name__] = feasst

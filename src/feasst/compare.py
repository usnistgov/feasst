"""
This module compares simulation results with reference values in the post_process of tutorials and tests.
"""

from pathlib import Path
import numpy as np
import pandas as pd

def assert_close(label, values, refs, stdevs=0., ref_stdevs=0., z_factor=5, tolerance=None):
    """
    Raise an AssertionError unless all values are within a tolerance of the refs.
    The values are always printed, even if they agree.
    Unlike "assert len(df[diff > tol]) == 0", values that are missing (e.g., NaN or None) are errors.

    :param str label: describe the values in the printed output.
    :param values: a number or a list, array or pandas series of numbers.
    :param refs: the expected value(s).
    :param stdevs: the standard deviation(s) of the mean of the values (e.g., block_stdev).
    :param ref_stdevs: the standard deviation(s) of the mean of the refs.
    :param float z_factor: the tolerance is this many combined standard deviations.
    :param tolerance: if given, use instead of the standard deviations.

    >>> from feasst import compare
    >>> compare.assert_close('energy', [1.0, 2.1], [1.1, 2.0], stdevs=0.03, ref_stdevs=0.04)
    energy[0]: 1 vs 1.1 +/- 0.25 ok
    energy[1]: 2.1 vs 2 +/- 0.25 ok
    >>> compare.assert_close('density', 0.5, 0.7, tolerance=0.1)
    Traceback (most recent call last):
    ...
    AssertionError: density[0]: 0.5 vs 0.7 +/- 0.1 FAILED
    >>> compare.assert_close('missing', [1., float('nan')], 1., tolerance=0.1)
    Traceback (most recent call last):
    ...
    AssertionError: missing[1]: nan vs 1 +/- 0.1 FAILED
    >>> compare.assert_close('none', [None], 1., tolerance=0.1)
    Traceback (most recent call last):
    ...
    AssertionError: none[0]: nan vs 1 +/- 0.1 FAILED
    >>> compare.assert_close('empty', [], [], tolerance=0.1)
    Traceback (most recent call last):
    ...
    AssertionError: empty: no values to compare
    >>> compare.assert_close('no blocks', 1., 1., stdevs=0.)
    Traceback (most recent call last):
    ...
    AssertionError: no blocks[0]: 1 vs 1 +/- 0 FAILED
    """
    if tolerance is None:
        tolerance = z_factor*np.sqrt(np.square(np.asarray(stdevs, dtype=float)) +
                                     np.square(np.asarray(ref_stdevs, dtype=float)))
    vals, expected, tols = np.broadcast_arrays(*[np.atleast_1d(np.asarray(arr, dtype=float))
                                                 for arr in (values, refs, tolerance)])
    if vals.size == 0:
        raise AssertionError(label + ': no values to compare')
    failed = list()
    for index, (val, ref, tol) in enumerate(zip(vals.ravel(), expected.ravel(), tols.ravel())):
        # comparisons with NaN are False, so test for agreement instead of disagreement.
        # A tolerance of zero means the uncertainty is unknown (e.g., not enough blocks).
        passed = tol > 0 and np.abs(val - ref) <= tol
        line = '{}[{}]: {:.8g} vs {:.8g} +/- {:.3g} '.format(label, index, val, ref, tol)
        line += 'ok' if passed else 'FAILED'
        if passed:
            print(line)
        else:
            failed.append(line)
    if len(failed) > 0:
        raise AssertionError('\n'.join(failed))

def assert_sampled(prefix, suffix='_en.csv', min_samples=100):
    """
    Raise an AssertionError if any macrostate in multistate Analyze files has too few samples.
    For example, the simulation may have completed shortly after start_after_cycle was reached.

    :param str prefix: find all files beginning with this prefix.
    :param str suffix: find all files ending with this suffix.
    :param int min_samples: the minimum number of samples (moment0) in each macrostate.

    >>> from feasst import compare
    >>> compare.assert_sampled('tests/lj_enn0s', '.txt', min_samples=0)
    >>> compare.assert_sampled('tests/lj_enn0s00', '.txt') # doctest: +ELLIPSIS
    Traceback (most recent call last):
    ...
    AssertionError: fewer than 100 samples in:
    tests/lj_enn0s00.txt: ... of 376 macrostates (e.g., ...)
    >>> compare.assert_sampled('tests/does_not_exist')
    Traceback (most recent call last):
    ...
    AssertionError: no files found that match tests/does_not_exist*_en.csv
    """
    filenames = sorted(Path('.').glob(prefix+'*'+suffix))
    if len(filenames) == 0:
        raise AssertionError('no files found that match ' + prefix + '*' + suffix)
    failed = list()
    for filename in filenames:
        data = pd.read_csv(filename)
        # NaN is not sampled
        low = data[~(data['moment0'] >= min_samples)]
        if len(data) == 0 or len(low) > 0:
            example = '' if len(low) == 0 else ' (e.g., ' + str(low['state'].iloc[0]) + ')'
            failed.append('{}: {} of {} macrostates{}'.format(filename, len(low), len(data), example))
    if len(failed) > 0:
        raise AssertionError('fewer than ' + str(min_samples) + ' samples in:\n' + '\n'.join(failed))

if __name__ == "__main__":
    import doctest
    doctest.testmod()

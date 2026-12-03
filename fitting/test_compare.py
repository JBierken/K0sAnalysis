#!/usr/bin/env python3
# Run fit_strategy='compare' (legacy and adaptive on the same histogram) through
# count_peak_unbinned on one K0S-like toy (see k0s_toys.py) and check both against the truth.
# Exits with a non-zero code if the comparison fails or a result is incompatible with the truth.
# Run in the CMSSW environment: python3 fitting/test_compare.py
import os
import sys

# ensure package imports work
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__),'..')))
from fitting.count_peak import count_peak_unbinned
from fitting.k0s_toys import make_toy, check_count, MASS_BINS


def main():
    # toy: 800 K0S with a single-Gaussian shape (sigma 5 MeV) on 2000 background candidates.
    # The true shape is one both strategies can fit exactly, so a failed check means the fit
    # machinery is broken. The realistic peak with tails (where a single Gaussian undercounts
    # by ~5-10%) is covered by test_compare_detailed.py --scan.
    values, weights, truth = make_toy(nsig=800, nbkg=2000, seed=123, coresigma=0.005, tailfraction=0.)
    variable = {'bins': MASS_BINS}

    print('Running compare strategy...')
    try:
        result = count_peak_unbinned(
            values,
            weights,
            variable,
            mode='hybrid',
            label='toy',
            lumi=1000,
            extrainfo='K0S toy',
            histname='testhist',
            plotdir=None,
            fit_strategy='compare',
        )
    except Exception as exc:
        print('Compare run failed:', repr(exc))
        return False

    print('Compare result:')
    print('  legacy   =', result['legacy'])
    print('  adaptive =', result['adaptive'])
    print('\nResults (truth = {} signal candidates in the window):'.format(truth))
    ok = True
    for strategy in ['legacy', 'adaptive']:
        ok &= check_count(strategy, result[strategy]['peak_count'], result[strategy]['peak_error'], truth)
    return ok


if __name__ == '__main__':
    ok = main()
    print('\n{}'.format('Done: all checks passed' if ok else 'Done: SOME CHECKS FAILED'))
    sys.exit(0 if ok else 1)

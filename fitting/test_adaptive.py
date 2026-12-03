#!/usr/bin/env python3
# Run the legacy and the adaptive fit strategy on one K0S-like toy (see k0s_toys.py)
# through count_peak_unbinned, as the analysis does, and check both against the truth.
# Exits with a non-zero code if a strategy fails or is incompatible with the truth (> 3 sigma).
# Run in the CMSSW environment: python3 fitting/test_adaptive.py
import os
import sys
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__),'..')))
from fitting.count_peak import count_peak_unbinned
from fitting.k0s_toys import make_toy, check_count, MASS_BINS

# toy: 800 K0S with a single-Gaussian shape (sigma 5 MeV) on 2000 background candidates.
# The true shape is one both strategies can fit exactly, so a failed check means the fit
# machinery is broken. The realistic peak with tails (where a single Gaussian undercounts
# by ~5-10%) is covered by test_compare_detailed.py --scan.
values, weights, truth = make_toy(nsig=800, nbkg=2000, seed=123, coresigma=0.005, tailfraction=0.)
variable = {'bins': MASS_BINS}

ok = True
results = {}
for strategy in ['legacy', 'adaptive']:
    print('Running {} strategy...'.format(strategy))
    try:
        results[strategy] = count_peak_unbinned(values, weights, variable, mode='hybrid', label='toy', lumi=1000,
                                                extrainfo='K0S toy', histname='testhist_'+strategy, plotdir=None,
                                                fit_strategy=strategy)
    except Exception as e:
        print('{} run failed: {}'.format(strategy, repr(e)))
        ok = False

print('\nResults (truth = {} signal candidates in the window):'.format(truth))
for strategy, res in results.items():
    ok &= check_count(strategy, res[0], res[1], truth)

print('\n{}'.format('Done: all checks passed' if ok else 'Done: SOME CHECKS FAILED'))
sys.exit(0 if ok else 1)

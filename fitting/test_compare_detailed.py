#!/usr/bin/env python3
"""
Detailed comparison of legacy vs adaptive model selection strategies on K0S-like toys
(see k0s_toys.py: double-Gaussian K0S peak on a linear background, analysis binning).
Shows model choices and fit quality metrics side-by-side, and checks both peak counts
against the truth (|count - truth| <= 3 sigma). Exits with a non-zero code if a check fails.

Run in CMSSW environment:
  python3 K0sAnalysis/fitting/test_compare_detailed.py [--nsig 1000 --nbkg 4000 --seed 42]
  python3 K0sAnalysis/fitting/test_compare_detailed.py --scan [--ntoys 3]
      (scan over statistics, one summary line per toy; as in ADAPTIVE_STRATEGY_SUMMARY.md)
"""

import sys
import os
import io
import argparse
import contextlib
import numpy as np

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__),'..')))

import ROOT
ROOT.gROOT.SetBatch(ROOT.kTRUE)

import fitting.count_peak as cp
from fitting.k0s_toys import make_toy_hist, check_count


def format_comparison(result):
    """Format the comparison result as a readable table"""
    print("\n" + "="*80)
    print("LEGACY vs ADAPTIVE MODEL SELECTION COMPARISON")
    print("="*80)
    
    print(f"\nHistogram: {result['histogram_name']}")
    print(f"Effective Entries: {result['effective_entries']:.1f}")
    print(f"Fit Mode: {result['mode']}")
    
    legacy = result['legacy']
    adaptive = result['adaptive']
    
    # Model selection comparison
    print("\n" + "-"*80)
    print("MODEL SELECTION")
    print("-"*80)
    print(f"{'Strategy':<20} {'Background':<15} {'Signal':<15}")
    print("-"*80)
    print(f"{'Legacy':<20} {legacy['background_model']:<15} {legacy['signal_model']:<15}")
    print(f"{'Adaptive':<20} {adaptive['background_model']:<15} {adaptive['signal_model']:<15}")
    
    # Fit quality (for adaptive only, legacy doesn't track these)
    if adaptive['background_chi2'] is not None:
        print("\n" + "-"*80)
        print("FIT QUALITY (χ²/NDF)")
        print("-"*80)
        print(f"{'Component':<25} {'χ²':<12} {'NDF':<8} {'χ²/NDF':<12}")
        print("-"*80)
        
        print(f"{'Adaptive Background':<25}")
        print(f"  {'':<23} {adaptive['background_chi2']:<12.4g} {adaptive['background_ndf']:<8d} {adaptive['background_chi2_ndf']:<12.4g}")
        
        print(f"{'Adaptive Signal':<25}")
        print(f"  {'':<23} {adaptive['signal_chi2']:<12.4g} {adaptive['signal_ndf']:<8d} {adaptive['signal_chi2_ndf']:<12.4g}")
        
        print(f"{'Adaptive Confidence':<25}")
        print(f"  {'':<23} {adaptive['confidence_chi2']:<12.4g} {adaptive['confidence_ndf']:<8d} {adaptive['confidence_chi2_ndf']:<12.4g}")
    
    # Measurements comparison
    print("\n" + "-"*80)
    print("MEASUREMENT RESULTS")
    print("-"*80)
    print(f"{'Metric':<25} {'Legacy':<25} {'Adaptive':<25} {'Δ (rel %)':<15}")
    print("-"*80)
    
    # Peak count
    legacy_peak = legacy['peak_count']
    adaptive_peak = adaptive['peak_count']
    delta_peak = (adaptive_peak - legacy_peak) / legacy_peak * 100 if legacy_peak != 0 else np.nan
    print(f"{'Peak Count':<25} {legacy_peak:<25.4g} {adaptive_peak:<25.4g} {delta_peak:<15.2f}%")
    
    # Peak error
    legacy_erro = legacy['peak_error']
    adaptive_erro = adaptive['peak_error']
    delta_erro = (adaptive_erro - legacy_erro) / legacy_erro * 100 if legacy_erro != 0 else np.nan
    print(f"{'Peak Error':<25} {legacy_erro:<25.4g} {adaptive_erro:<25.4g} {delta_erro:<15.2f}%")
    
    # Confidence width
    legacy_conf = legacy['confidence']
    adaptive_conf = adaptive['confidence']
    delta_conf = (adaptive_conf - legacy_conf) / legacy_conf * 100 if legacy_conf != 0 else np.nan
    print(f"{'Confidence Width':<25} {legacy_conf:<25.4g} {adaptive_conf:<25.4g} {delta_conf:<15.2f}%")
    
    # Confidence error
    legacy_conf_err = legacy['conf_error']
    adaptive_conf_err = adaptive['conf_error']
    delta_conf_err = (adaptive_conf_err - legacy_conf_err) / legacy_conf_err * 100 if legacy_conf_err != 0 else np.nan
    print(f"{'Confidence Error':<25} {legacy_conf_err:<25.4g} {adaptive_conf_err:<25.4g} {delta_conf_err:<15.2f}%")
    
    print("\n" + "="*80)
    
    # Summary
    models_agree = (legacy['background_model'] == adaptive['background_model'] and 
                   legacy['signal_model'] == adaptive['signal_model'])
    print(f"\nModel Selection Agreement: {'YES ✓' if models_agree else 'NO ✗'}")
    print(f"Peak Count Difference: {abs(delta_peak):.2f}%")
    print("="*80 + "\n")


GARGS = {
    'helpdir': None,
    'helpdir2': None,
    'lumi': 1.0,  # 1fb-1
}

SCAN_POINTS = [(100, 400), (1000, 4000), (5000, 20000), (30000, 60000)]


def run_one(nsig, nbkg, seed, quiet=False):
    hist, truth = make_toy_hist(nsig, nbkg, seed=seed)
    if quiet:
        with contextlib.redirect_stdout(io.StringIO()):
            result = cp.count_peak_compare(hist, 'K0S toy', 'seed={}'.format(seed), GARGS, mode='subtract')
    else:
        result = cp.count_peak_compare(hist, 'K0S toy', 'seed={}'.format(seed), GARGS, mode='subtract')
    return result, truth


def adaptive_count(adaptive):
    # count_peak_adaptive only returns metadata (a dict) if the signal fit was used (N_eff > 50)
    if isinstance(adaptive, dict):
        return adaptive['peak_count'], adaptive['peak_error']
    return adaptive[0], adaptive[1]


def adaptive_model(adaptive):
    if isinstance(adaptive, dict):
        return '{} + {} ({})'.format(adaptive['signal_model'], adaptive['signal_background_model'],
                                     adaptive['signal_selection'])
    return 'cut-and-count'


def scan(ntoys):
    fmt = '{:>6} {:>6} {:>6} | {:<16} {:>16} | {:<28} {:>16}'
    print(fmt.format('nsig', 'nbkg', 'truth', 'legacy model', 'legacy count', 'adaptive model', 'adaptive count'))
    ok = True
    for ipoint, (nsig, nbkg) in enumerate(SCAN_POINTS):
        for k in range(ntoys):
            result, truth = run_one(nsig, nbkg, seed=100*ipoint+k, quiet=True)
            leg = result['legacy']
            acount, aerror = adaptive_count(result['adaptive'])
            print(fmt.format(nsig, nbkg, truth,
                             '{} + {}'.format(leg['signal_model'], leg['background_model']),
                             '{:.0f} +- {:.0f}'.format(leg['peak_count'], leg['peak_error']),
                             adaptive_model(result['adaptive']),
                             '{:.0f} +- {:.0f}'.format(acount, aerror)))
            ok &= check_count('legacy', leg['peak_count'], leg['peak_error'], truth)
            ok &= check_count('adaptive', acount, aerror, truth)
    return ok


def main():
    parser = argparse.ArgumentParser(description='Compare legacy and adaptive peak counting on K0S-like toys')
    parser.add_argument('--nsig',  type=int, default=1000)
    parser.add_argument('--nbkg',  type=int, default=4000)
    parser.add_argument('--seed',  type=int, default=42)
    parser.add_argument('--scan',  action='store_true', help='scan over statistics instead of a single toy')
    parser.add_argument('--ntoys', type=int, default=3, help='toys per statistics point in --scan mode')
    args = parser.parse_args()

    if args.scan:
        return scan(args.ntoys)

    print("\nCreating K0S-like toy histogram...")
    print("Running comparison (this runs both legacy and adaptive fits)...")
    result, truth = run_one(args.nsig, args.nbkg, args.seed)

    # formatted comparison needs the adaptive metadata (N_eff > 50)
    if isinstance(result['adaptive'], dict):
        format_comparison(result)
    else:
        print('Adaptive strategy used the cut-and-count fallback (N_eff <= 50); no model comparison.')

    acount, aerror = adaptive_count(result['adaptive'])
    print('Comparison with the truth ({} signal candidates in the window):'.format(truth))
    ok = check_count('legacy', result['legacy']['peak_count'], result['legacy']['peak_error'], truth)
    ok &= check_count('adaptive', acount, aerror, truth)
    return ok

if __name__ == '__main__':
    ok = main()
    print("\n{}".format("All checks passed" if ok else "SOME CHECKS FAILED"))
    sys.exit(0 if ok else 1)

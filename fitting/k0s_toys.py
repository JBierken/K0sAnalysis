#####################################################################
# K0S-like toy invariant-mass samples for testing the peak counting #
#####################################################################
# Shared by test_adaptive.py, test_compare.py and test_compare_detailed.py.
# The mass window and binning are the same as the sideband variable in the
# analysis configs (0.44-0.56 GeV, 30 bins), and the toy peak lies inside the
# parameter limits of tools/fittools.py (mean 0.45-0.53 GeV, sigma 2-30 MeV).

import numpy as np

K0S_MASS    = 0.4976
MASS_WINDOW = (0.44, 0.56)
MASS_BINS   = list(np.linspace(MASS_WINDOW[0], MASS_WINDOW[1], 31))


def make_toy(nsig, nbkg, seed=0, coresigma=0.004, tailsigma=0.010, tailfraction=0.3, bkgslope=0.5):
    ### return (values, weights, truth):
    ###   - signal: nsig K0S at K0S_MASS, a fraction tailfraction with width tailsigma and the rest
    ###     with width coresigma (so a double Gaussian is the true shape if tailfraction > 0);
    ###   - background: nbkg candidates, linear in the window, falling by bkgslope (relative)
    ###     from the low to the high edge (so pol1 is the true shape);
    ###   - truth: number of signal candidates inside the mass window.
    rng     = np.random.RandomState(seed)
    ntail   = int(round(tailfraction*nsig))
    sig     = np.concatenate([rng.normal(K0S_MASS, coresigma, nsig-ntail),
                              rng.normal(K0S_MASS, tailsigma, ntail)])
    lo, hi  = MASS_WINDOW
    bkg     = np.zeros(0)
    while len(bkg) < nbkg:
        x       = rng.uniform(lo, hi, 2*nbkg+10)
        keep    = rng.uniform(0., 1., len(x)) < 1.-bkgslope*(x-lo)/(hi-lo)
        bkg     = np.concatenate([bkg, x[keep]])
    bkg     = bkg[:nbkg]
    values  = np.concatenate([sig, bkg])
    values  = values[(values >= lo) & (values < hi)]
    truth   = int(np.sum((sig >= lo) & (sig < hi)))
    return values, np.ones_like(values), truth


def make_toy_hist(nsig, nbkg, seed=0, name=None, **kwargs):
    ### same as make_toy, but returns (ROOT.TH1F, truth) in the analysis binning
    import ROOT
    from array import array
    values, weights, truth = make_toy(nsig, nbkg, seed=seed, **kwargs)
    if name is None: name = 'toy_{}_{}_{}'.format(nsig, nbkg, seed)
    hist    = ROOT.TH1F(name, name, len(MASS_BINS)-1, array('f', MASS_BINS))
    hist.SetDirectory(0)
    counts  = np.histogram(values, MASS_BINS, weights=weights)[0]
    for i, c in enumerate(counts):
        hist.SetBinContent(i+1, c)
        hist.SetBinError(i+1, np.sqrt(c))
    return hist, truth


def check_count(name, npeak, nerror, truth, maxpull=3.):
    ### compare a peak count with the truth; returns True if it is compatible
    ### (finite, positive error and |npeak - truth| <= maxpull * error)
    ok      = (np.isfinite(npeak) and np.isfinite(nerror) and nerror > 0
               and abs(npeak-truth) <= maxpull*nerror)
    pull    = (npeak-truth)/nerror if (np.isfinite(nerror) and nerror > 0) else np.nan
    print('  {:<10} count = {:9.1f} +- {:7.1f}   truth = {:7d}   pull = {:6.2f}   {}'.format(
          name, npeak, nerror, truth, pull, 'OK' if ok else 'FAILED'))
    return ok

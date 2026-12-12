###########################################
# Some tools for doing fits to histograms #
###########################################

import ROOT
import collections
import numpy as np
from functools import partial

### polynomial function
def poly(x, par, degree=0, xcenter=0., xscale=1.):
    # par[k] = coefficient with t**k, where t = (x-xcenter)/xscale
    #          (default: t = x, i.e. plain polynomial in x)
    # note: in new versions of ROOT or CMSSW or python,
    #       one cannot rely on len(par) anymore to get the degree
    #       of the polynomial; instead it is passed here explicitly.
    # note: a centered/scaled variable (t in [-1,1] over the fit range)
    #       strongly reduces the correlations between the coefficients.
    t = (x[0]-xcenter)/xscale
    res = 0.
    for k in range(degree+1):
        res += par[k]*np.power(t, k)
    return res

#def poly_fit(hist, fitrange, initialguesses, optionstring="WLQ0"):
def poly_fit(hist, fitrange, initialguesses, optionstring="RMSE0", funcname="fitfunc", return_fitresult=False,
             xcenter=0., xscale=1.):
    # args: - histogram to be fitted on
    #        - tuple or list representing range to take into account for fit
    #        - (ordered) list of initial parameter guesses
    #        - option string for TH1F::Fit
    #        - return_fitresult: also return the TFitResultPtr (needs "S" in optionstring)
    #        - xcenter, xscale: polynomial in t = (x-xcenter)/xscale (see poly)
    # note: the fitobj object (see below) must be kept in memory explicitly
    #       for using fitfunc (else error "the callable was deleted"),
    #       so it is returned as well, but not meant to be used explicitly.
    
    degree = len(initialguesses)-1
    fitobj = partial(poly, degree=degree, xcenter=xcenter, xscale=xscale)
    fitfunc = ROOT.TF1(funcname, fitobj, fitrange[0], fitrange[1], len(initialguesses))
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
    fitresult = hist.Fit(fitfunc, optionstring)
    paramdict = collections.OrderedDict()
    for i in range(len(initialguesses)):
        paramdict['a'+str(i)] = float(fitfunc.GetParameter(i))
    if return_fitresult:
        return (fitfunc, paramdict, fitobj, fitresult)
    return (fitfunc, paramdict, fitobj)

### gaussian peak with no background
def gauss(x, par): 
    # par[0] = gauss prefactor, 
    # par[1] = gauss mean,
    # par[2] = gauss std
    if(par[2]==0): return par[0]
    arg = (x[0]-par[1])/par[2]
    return par[0]*np.exp(-0.5*arg*arg)

#def gauss_fit(hist, fitrange, initialguesses, optionstring="LQ0"):
def gauss_fit(hist, fitrange, initialguesses, optionstring="RMSE0"):
    # args: - histogram to be fitted on
    #        - tuple or list representing range to take into account for fit
    #        - (ordered) list of initial parameter guesses
    #        - option string for TH1F::Fit
    # note: the fitobj object (see below) must be kept in memory explicitly
    #       for using fitfunc (else error "the callable was deleted"),
    #       so it is returned as well, but not meant to be used explicitly.
    fitobj = gauss
    #fitfunc = ROOT.TF1("fitfunc", fitobj, fitrange[0], fitrange[1], 3)
    fitfunc = ROOT.TF1("fitfunc", "gaus(0)", fitrange[0], fitrange[1], 3)
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
    fitresult = hist.Fit("fitfunc", optionstring)
    paramdict = collections.OrderedDict()
    paramdict['amplitude'] = float(fitfunc.GetParameter(0))
    paramdict['mean'] = float(fitfunc.GetParameter(1))
    paramdict['std'] = float(abs(fitfunc.GetParameter(2)))
    return (fitfunc, paramdict, fitobj)

### polynomial background with gaussian peak
def poly_plus_gauss(x, par, degree=-1, xcenter=0., xscale=1.):
    # par[0] = mean
    # par[1] = prefactor
    # par[2] = std
    # par[k>2] = coefficient of t**(k-3), with t = (x-xcenter)/xscale (default t = x)
    # note: in new versions of ROOT or CMSSW or python,
    #       one cannot rely on len(par) anymore to get the degree
    #       of the polynomial; instead it is passed here explicitly.
    res = 0.
    if(degree>=0):
        t = (x[0]-xcenter)/xscale
        res = np.sum(np.array([par[k]*np.power(t,k-3) for k in range(3, 4+degree)]))
    if(par[2]==0): return res
    arg1 = (x[0]-par[0])/par[2]
    return res + par[1]*np.exp(-0.5*arg1*arg1)

### allowed range of the gaussian mean, derived from the fit window
def peak_mean_limits(fitrange):
    # [low + width/12, high - width/4] of the fit window, rounded to 1e-6 (to avoid floating point noise).
    # For the K0S window 0.44-0.56 GeV this is exactly the 0.45-0.53 GeV used since 2025-10-03 (8c8defa);
    # for the Lambda window 1.08-1.15 GeV it is 1.085833-1.1325 GeV (PDG mass 1.115683 GeV).
    # Until 2026-12-07 0.45-0.53 was hard-coded for every fit, so no Lambda peak could be fitted
    # (all Lambda sideband-subtracted results since 2025-10-03 were zero or NaN).
    low, high               = float(fitrange[0]), float(fitrange[1])
    width                   = high - low
    return (round(low + width/12., 6), round(high - width/4., 6))

### allowed range of the gaussian width(s)
SIGMA_MIN_BINFRACTION       = 0.5
SIGMA_MAX                   = 0.03
def peak_sigma_limits(hist):
    # lower limit: half the (first) bin width of the fitted histogram, rounded to 1e-6.
    # A narrower Gaussian can be fitted onto a single bin that fluctuates up, instead of the real peak
    # (seen in low-statistics K0S bins; the reason for the 2 MeV limit of 2025-10-03, 8c8defa).
    # For the K0S binning (0.44-0.56 GeV, 30 bins of 4 MeV) this is exactly that 2 MeV; for the
    # Lambda binning (1.08-1.15 GeV, 30 bins of 2.33 MeV) it is 1.17 MeV instead of 2 MeV, where the
    # narrow Lambda core (~1.7 MeV in 2022postEE data) sat at the limit (since 2026-12-07).
    return (round(SIGMA_MIN_BINFRACTION*hist.GetBinWidth(1), 6), SIGMA_MAX)

def poly_plus_gauss_fit(hist, fitrange, initialguesses, optionstring="RMSE0", funcname="fitfunc",
                        xcenter=0., xscale=1.):
    # args: - histogram to be fitted on
    #        - tuple or list representing range to take into account for fit
    #        - (ordered) list of initial parameter guesses
    #        - option string for TH1F::Fit
    # note: the fitobj object (see below) must be kept in memory explicitly
    #       for using fitfunc (else error "the callable was deleted"),
    #       so it is returned as well, but not meant to be used explicitly.
    degree                  = len(initialguesses)-4
    # (note: use -4 since len=3 implies no polynomial, i.e. should be set to -1)
    fitobj                  = partial(poly_plus_gauss, degree=degree, xcenter=xcenter, xscale=xscale)
    fitfunc                 = ROOT.TF1(funcname, fitobj, fitrange[0], fitrange[1], len(initialguesses))
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
        fitfunc.SetParError(i,0)                                # Set initial error to zero (before fit)
    fitfunc.SetParLimits(0, *peak_mean_limits(fitrange))        # Set range for where gaussian mean can be
    fitfunc.SetParLimits(1, 0.,     initialguesses[1]*100)      # Set minimal Amplitude to zero
    fitfunc.SetParLimits(2, *peak_sigma_limits(hist))           # Set (non-zero) mimimal sigma value
    
    fitresult               = hist.Fit(fitfunc, optionstring)
    paramdict               = collections.OrderedDict()
    paramdict['#mu']        = float(    fitfunc.GetParameter(0))
    paramdict['A']          = float(    fitfunc.GetParameter(1))
    paramdict[r'#sigma']    = float(abs(fitfunc.GetParameter(2)))
    for i in range(3,len(initialguesses)):
        paramdict['a'+str(i-3)] = float(fitfunc.GetParameter(i))
    
    return (fitfunc, paramdict, fitobj, fitresult)

### polynomial background with sum-of-two-gaussians peak (same mean, different std)
def poly_plus_doublegauss(x, par, degree=-1, xcenter=0., xscale=1.):
    # par[0] = mean
    # par[1] = prefactor 1
    # par[2] = std 1
    # par[3] = prefactor 2
    # par[4] = std2
    # par[k>4] = coefficient of t**(k-5), with t = (x-xcenter)/xscale (default t = x)
    # note: in new versions of ROOT or CMSSW or python,
    #       one cannot rely on len(par) anymore to get the degree
    #       of the polynomial; instead it is passed here explicitly.
    res = 0.
    if(degree>=0):
        t = (x[0]-xcenter)/xscale
        res = np.sum(np.array([par[k]*np.power(t,k-5) for k in range(5, 6+degree)]))
    if(par[2]==0 or par[4]==0): return res
    arg1 = (x[0]-par[0])/par[2]
    arg2 = (x[0]-par[0])/par[4]
    return res + par[1]*np.exp(-0.5*arg1*arg1) + par[3]*np.exp(-0.5*arg2*arg2)

#def poly_plus_doublegauss_fit(hist, fitrange, initialguesses, optionstring="WLQSE0"):
def poly_plus_doublegauss_fit(hist, fitrange, initialguesses, optionstring="RMSE0", funcname="fitfunc",
                              xcenter=0., xscale=1.):
    # args: - histogram to be fitted on
    #        - tuple or list representing rang:we to take into account for fit
    #        - (ordered) list of initial parameter guesses
    # note: the fitobj object (see below) must be kept in memory explicitly
    #       for using fitfunc (else error "the callable was deleted"),
    #       so it is returned as well, but not meant to be used explicitly.
    degree                      = len(initialguesses)-6
    # (note: use -6 since len=5 implies no polynomial, i.e. should be set to -1)
    fitobj                      = partial(poly_plus_doublegauss, degree=degree, xcenter=xcenter, xscale=xscale)
    fitfunc                     = ROOT.TF1(funcname, fitobj, fitrange[0], fitrange[1], len(initialguesses))
    
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
        fitfunc.SetParError(i,0)                                # Set initial error to zero (before fit)
    fitfunc.SetParLimits(0, *peak_mean_limits(fitrange))        # Set range for where gaussian mean can be
    fitfunc.SetParLimits(1, 0.,     initialguesses[1]*100)      # Set minimal Amplitude to zero
    fitfunc.SetParLimits(2, *peak_sigma_limits(hist))           # Set (non-zero) mimimal sigma value
    fitfunc.SetParLimits(3, 0.,     initialguesses[3]*100)      # Set minimal Amplitude to zero
    fitfunc.SetParLimits(4, *peak_sigma_limits(hist))           # Set (non-zero) mimimal sigma value
    
    fitresult                   = hist.Fit(fitfunc, optionstring)
    paramdict                   = collections.OrderedDict()
    paramdict[r'#mu']           = float(    fitfunc.GetParameter(0))
    paramdict[r'A_{1}']         = float(    fitfunc.GetParameter(1))
    paramdict[r'#sigma_{1}']    = float(abs(fitfunc.GetParameter(2)))
    paramdict[r'A_{2}']         = float(    fitfunc.GetParameter(3))
    paramdict[r'#sigma_{2}']    = float(abs(fitfunc.GetParameter(4)))
            
    for i in range(5,len(initialguesses)):
        paramdict['a'+str(i-5)] = float(fitfunc.GetParameter(i))
    
    return (fitfunc, paramdict, fitobj, fitresult)

### polynomial background with a double gaussian peak of fixed shape (tied components)
# Used to fit a sample with the peak shape of another (reference) fit: the second component has
# amplitude A1*rA and width sigma1*rs, with rA and rs fixed (taken from the reference double Gaussian),
# while mean, A1, sigma1 and the background float (see count_peak_adaptive, forcemodel; since 2026-12-09).
def poly_plus_doublegauss_tied(x, par, degree=-1, xcenter=0., xscale=1.):
    # par[0] = mean, par[1] = A1, par[2] = sigma1, par[3] = rA (fixed), par[4] = rs (fixed),
    # par[k>4] = coefficient of t**(k-5), with t = (x-xcenter)/xscale
    res = 0.
    if(degree>=0):
        t = (x[0]-xcenter)/xscale
        res = np.sum(np.array([par[k]*np.power(t,k-5) for k in range(5, 6+degree)]))
    if(par[2]==0 or par[4]==0): return res
    arg1 = (x[0]-par[0])/par[2]
    arg2 = (x[0]-par[0])/(par[2]*par[4])
    return res + par[1]*np.exp(-0.5*arg1*arg1) + par[1]*par[3]*np.exp(-0.5*arg2*arg2)

### polynomial background with a peak of fixed position and shape (only its yield floats)
# Used for cells with too few K0S to fit the peak position and width (--fixedshape in mcvsdata_fill.py,
# since 2026-12-11): the shape (mean, sigma1, tail fraction f, sigma2) comes from a template fit of the
# same sample elsewhere (see count_peak.fit_peak_template). With the shape fixed, the model is linear in
# all free parameters (yield and background), so the fit has a unique minimum and cannot move the peak
# onto a background fluctuation.
def poly_plus_fixedshape(x, par, degree=-1, xcenter=0., xscale=1., binwidth=1.):
    # par[0] = N, number of signal candidates (over all masses; may be negative),
    # par[1] = mean, par[2] = sigma1, par[3] = f (fraction of the second component), par[4] = sigma2
    #          (par[1..4] fixed in the fit),
    # par[k>4] = coefficient of t**(k-5), with t = (x-xcenter)/xscale.
    # The signal is N*binwidth*pdf(x), i.e. candidates per bin of width binwidth.
    res = 0.
    if(degree>=0):
        t = (x[0]-xcenter)/xscale
        res = np.sum(np.array([par[k]*np.power(t,k-5) for k in range(5, 6+degree)]))
    pdf = 0.
    for frac, sigma in ((1.-par[3], par[2]), (par[3], par[4])):
        if frac == 0 or sigma == 0: continue
        arg = (x[0]-par[1])/sigma
        pdf += frac*np.exp(-0.5*arg*arg)/(abs(sigma)*np.sqrt(2.*np.pi))
    return res + par[0]*binwidth*pdf

def poly_plus_fixedshape_fit(hist, fitrange, initialguesses, optionstring="RMSE0", funcname="fitfunc",
                             xcenter=0., xscale=1.):
    # initialguesses: [N, mean, sigma1, f, sigma2, a0, a1, (a2)]; mean, sigma1, f and sigma2 are fixed.
    # N has no limits (a cell without a peak must be able to fit zero or a negative yield).
    # The returned paramdict has the keys of poly_plus_doublegauss_fit (amplitudes A_{1}, A_{2} of the
    # two Gaussian components at the fitted N), so plots work unchanged.
    degree                      = len(initialguesses)-6
    binwidth                    = hist.GetBinWidth(1)
    fitobj                      = partial(poly_plus_fixedshape, degree=degree, xcenter=xcenter, xscale=xscale,
                                          binwidth=binwidth)
    fitfunc                     = ROOT.TF1(funcname, fitobj, fitrange[0], fitrange[1], len(initialguesses))
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
        fitfunc.SetParError(i,0)
    for i in range(1, 5): fitfunc.FixParameter(i, initialguesses[i])
    fitresult                   = hist.Fit(fitfunc, optionstring)
    n, mean, s1, f, s2          = [float(fitfunc.GetParameter(i)) for i in range(5)]
    paramdict                   = collections.OrderedDict()
    paramdict['N']              = n
    paramdict[r'#mu']           = mean
    paramdict[r'A_{1}']         = n*binwidth*(1.-f)/(abs(s1)*np.sqrt(2.*np.pi))
    paramdict[r'#sigma_{1}']    = abs(s1)
    paramdict[r'A_{2}']         = n*binwidth*f/(abs(s2)*np.sqrt(2.*np.pi)) if s2 != 0 else 0.
    paramdict[r'#sigma_{2}']    = abs(s2)
    for i in range(5,len(initialguesses)):
        paramdict['a'+str(i-5)] = float(fitfunc.GetParameter(i))
    return (fitfunc, paramdict, fitobj, fitresult)

def poly_plus_doublegauss_tied_fit(hist, fitrange, initialguesses, optionstring="RMSE0", funcname="fitfunc",
                                   xcenter=0., xscale=1.):
    # initialguesses: [mean, A1, sigma1, rA, rs, a0, a1, (a2)]; rA and rs are fixed in the fit.
    # The returned paramdict has the same keys as poly_plus_doublegauss_fit (A_{2} = A1*rA,
    # sigma_{2} = sigma1*rs), so plots and peak integrals work unchanged.
    degree                      = len(initialguesses)-6
    fitobj                      = partial(poly_plus_doublegauss_tied, degree=degree, xcenter=xcenter, xscale=xscale)
    fitfunc                     = ROOT.TF1(funcname, fitobj, fitrange[0], fitrange[1], len(initialguesses))
    for i,val in enumerate(initialguesses):
        fitfunc.SetParameter(i,val)
        fitfunc.SetParError(i,0)
    fitfunc.SetParLimits(0, *peak_mean_limits(fitrange))
    fitfunc.SetParLimits(1, 0.,     initialguesses[1]*100)
    fitfunc.SetParLimits(2, *peak_sigma_limits(hist))
    fitfunc.FixParameter(3, initialguesses[3])
    fitfunc.FixParameter(4, initialguesses[4])

    fitresult                   = hist.Fit(fitfunc, optionstring)
    paramdict                   = collections.OrderedDict()
    paramdict[r'#mu']           = float(    fitfunc.GetParameter(0))
    paramdict[r'A_{1}']         = float(    fitfunc.GetParameter(1))
    paramdict[r'#sigma_{1}']    = float(abs(fitfunc.GetParameter(2)))
    paramdict[r'A_{2}']         = float(    fitfunc.GetParameter(1)*fitfunc.GetParameter(3))
    paramdict[r'#sigma_{2}']    = float(abs(fitfunc.GetParameter(2)*fitfunc.GetParameter(4)))
    for i in range(5,len(initialguesses)):
        paramdict['a'+str(i-5)] = float(fitfunc.GetParameter(i))
    return (fitfunc, paramdict, fitobj, fitresult)

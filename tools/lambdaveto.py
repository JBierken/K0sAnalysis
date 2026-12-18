#################################################################
# Lambda veto for K0S candidates (see --lambdaveto in mcvsdata_fill.py)
#################################################################
# The ntuplizer keeps a pair as K0S only if its mass is closer to the K0S than to the
# Lambda/Lambdabar mass. For prompt pairs this shapes a broad fake peak at the K0S mass.
# Requiring |m(p pi) - m(Lambda)| > window for both assignments, with a window at least as wide
# as the K0S mass window, removes the candidates for which that choice could matter.

import numpy as np

MPI     = 0.13957
MP      = 0.93827
MLAMBDA = 1.1157

# branches needed from the laurelin tree
BRANCHES = ['_ptPos', '_ptNeg', '_pt', '_eta', '_mass', '_trackdR']


def lambda_masses(ptpos, ptneg, pt, eta, mass, trackdr):
    ### m(p pi-) and m(pbar pi+) of K0S candidates, as an array of shape (2, ncandidates).
    # The trees do not contain the eta of the tracks, but they follow from the stored variables:
    # pt and the track pts give dphi, the pi pi mass then |y1-y2|, and pt, eta, mass the total rapidity.
    # Which track is the more forward one is left open; the two solutions have a different deltaR,
    # so the one that matches the stored trackdR is taken.
    ptpos, ptneg, pt, eta, mass, trackdr = [np.asarray(x, dtype=float)
                                            for x in (ptpos, ptneg, pt, eta, mass, trackdr)]
    ptdot   = (pt**2 - ptpos**2 - ptneg**2)/2.
    dphi    = np.arccos(np.clip(ptdot/(ptpos*ptneg), -1., 1.))
    mtpos   = np.sqrt(ptpos**2 + MPI**2)
    mtneg   = np.sqrt(ptneg**2 + MPI**2)
    absdy   = np.arccosh(np.maximum((mass**2/2. - MPI**2 + ptdot)/(mtpos*mtneg), 1.))
    ysum    = np.arcsinh(pt*np.sinh(eta)/np.sqrt(mass**2 + pt**2))
    masses, residuals = [], []
    for dy in (absdy, -absdy):
        yneg    = ysum - np.arctanh(mtpos*np.sinh(dy)/(mtpos*np.cosh(dy) + mtneg))
        pzpos   = mtpos*np.sinh(yneg + dy)
        pzneg   = mtneg*np.sinh(yneg)
        deta    = np.arcsinh(pzpos/ptpos) - np.arcsinh(pzneg/ptneg)
        residuals.append(np.abs(np.hypot(deta, dphi) - trackdr))
        p2pos   = ptpos**2 + pzpos**2
        p2neg   = ptneg**2 + pzneg**2
        ptot2   = pt**2 + (pzpos + pzneg)**2
        masses.append([np.sqrt(np.maximum((np.sqrt(p2pos + m1**2) + np.sqrt(p2neg + m2**2))**2 - ptot2, 0.))
                       for m1, m2 in ((MP, MPI), (MPI, MP))])
    return np.where(residuals[0] <= residuals[1], masses[0], masses[1])


def lambda_veto_mask(tree, window, entry_stop=None, entry_start=None):
    ### boolean mask (one entry per candidate): True if both p-pi masses are more than window (GeV) from the Lambda
    missing = [b for b in BRANCHES if b not in tree.keys()]
    if len(missing)>0:
        raise Exception('ERROR: the Lambda veto needs branches {}, which are not in the tree.'.format(missing))
    values  = [tree[b].array(library='np', entry_start=entry_start, entry_stop=entry_stop) for b in BRANCHES]
    return (np.abs(lambda_masses(*values) - MLAMBDA) > window).all(axis=0)

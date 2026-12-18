############################################
# Read RPV variable and make distributions #
############################################
# With options for background subtraction, normalization, etc.


# import external modules
import os
import sys
import copy
import json
import argparse
import uproot
import numpy as np
import ROOT
from array import array
# import framework modules
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__),'..')))
from fitting.count_peak import count_peak_unbinned, fit_peak_template, FIXEDSHAPE_BKGDEG
from reweighting.pileup.pileupreweighter import PileupReweighter
from tools.lambdaveto import lambda_veto_mask


# Input files on the IIHE dCache (/pnfs/iihe/cms/store/...) are read over xrootd instead of the
# /pnfs NFS mount: on the worker nodes NFS reads of a file can hang forever in uninterruptible I/O
# after a failed NFSv4 delegation recall ('nfs4_handle_delegation_recall_error: unhandled error -22'
# in dmesg; seen 2026-11-29 and 2026-11-30 on the 2023preBPix MC file, ~150 jobs stuck).
# xrootd needs a grid proxy (GSI): mcvsdata_submit.py passes it to condor jobs (x509userproxy).
# If opening over xrootd fails (e.g. no valid proxy), it falls back to the mount with a WARNING.
# Set K0S_NO_XROOTD=1 to read through the mount instead.
PNFS_PREFIX     = '/pnfs/iihe/cms/store/'
XROOTD_PREFIX   = 'root://maite.iihe.ac.be:1094//store/'
XROOTD_TIMEOUT  = 600   # seconds per xrootd request; a stalled read raises instead of hanging

def open_input(path):
    ### open an input file with uproot, over xrootd if it is on the IIHE dCache
    if path.startswith(PNFS_PREFIX) and os.environ.get('K0S_NO_XROOTD', '0')!='1':
        url = XROOTD_PREFIX + path[len(PNFS_PREFIX):]
        try:
            return uproot.open(url, handler=uproot.source.xrootd.XRootDSource, timeout=XROOTD_TIMEOUT)
        except Exception as e:
            sys.stderr.write('WARNING: could not open {} over xrootd ({}: {}); reading it through the '
                             '/pnfs mount instead\n'.format(url, type(e).__name__, e))
    return uproot.open(path)


def hash_to_unit(keys):
    # map integer keys to quasi-uniform values in [0,1) with the splitmix64 finalizer
    # (deterministic, and well mixed even for consecutive event numbers)
    x = np.asarray(keys).astype(np.int64).view(np.uint64)
    with np.errstate(over='ignore'):
        x = x + np.uint64(0x9E3779B97F4A7C15)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        x = x ^ (x >> np.uint64(31))
    return (x >> np.uint64(11)).astype(np.float64) / float(2**53)


def get_split_mask(tree, nentries, splitrange, entry_start=0):
    # boolean mask selecting the entries [entry_start, nentries) whose event/run hash lies in splitrange = [lo, hi)
    lo, hi   = splitrange
    event_nb = None
    run_nb   = None
    for candidate_field in ['_eventNb', '_eventNum', '_eventID', 'event']:
        if candidate_field in tree.keys():
            event_nb = tree[candidate_field].array(library='np', entry_start=entry_start, entry_stop=nentries)
            break
    for candidate_field in ['_runNb', '_runNum', 'run']:
        if candidate_field in tree.keys():
            run_nb = tree[candidate_field].array(library='np', entry_start=entry_start, entry_stop=nentries)
            break

    if event_nb is not None:
        keys = event_nb.astype(np.int64)
        if run_nb is not None:
            with np.errstate(over='ignore'):
                keys = keys * np.int64(1000003) + run_nb.astype(np.int64)
    else:
        # fallback: hash of the entry index (still uniform, but depends on entry order)
        print('WARNING: No event number field found for hash-based split, falling back to entry index.')
        keys = np.arange(entry_start, nentries, dtype=np.int64)

    u = hash_to_unit(keys)
    return (u >= lo) & (u < hi)


# ----------------------------------------------------------------------------
# Merging of main-variable bins per row of the secondary variable (--binmerge auto, 2D only).
# The decision is made before any fit, from a cut-and-count estimate of the peak yield
# (never from fit results, which would tune the binning to fluctuations and fit failures):
#   S = sum(w in peak window) - r * sum(w in sidebands),  r = width(peak) / width(sidebands)
#   var(S) = sum(w^2 in peak window) + r^2 * sum(w^2 in sidebands),  relerr = sqrt(var(S)) / S
# (without sideband variable: relerr = sqrt(sum w^2) / sum w).
# A cell is good if relerr <= maxrelerr for data and for the total simulation (whose sum of w^2
# includes the loss of statistics from the pileup weights), and the data has at least minneff
# effective entries in the mass window. Per row, fine bins are merged from low to high values
# until the cell is good; a remaining tail is added to the last good cell. Merged cells never
# cross the hard edges (the normalization range), and data and simulation get the same cells.
# ----------------------------------------------------------------------------
MERGE_PEAKWINDOW    = (0.48, 0.52)
MERGE_SIDEWINDOWS   = ((0.44, 0.47), (0.53, 0.56))

def merge_cell_sums(events, xbins, ybins, masswindow=None):
    ### per fine bin sums of w and w^2: total ('T') if masswindow is None,
    ### else in the mass window ('W'), the peak window ('P') and the sidebands ('S')
    x, y, w = events['x'], events['y'], events['w']
    def h(mask):
        sw  = np.histogram2d(x[mask], y[mask], bins=(xbins, ybins), weights=w[mask])[0]
        sw2 = np.histogram2d(x[mask], y[mask], bins=(xbins, ybins), weights=np.power(w[mask], 2))[0]
        return np.array([sw, sw2])
    if masswindow is None:
        return {'T': h(np.ones(len(x), dtype=bool))}
    m = events['m']
    smask = np.zeros(len(m), dtype=bool)
    for lo, hi in MERGE_SIDEWINDOWS: smask |= ((m >= lo) & (m < hi))
    return {'W': h((m >= masswindow[0]) & (m <= masswindow[1])),
            'P': h((m >= MERGE_PEAKWINDOW[0]) & (m < MERGE_PEAKWINDOW[1])),
            'S': h(smask)}

def merge_relerr(sums, j, ilo, ihi):
    ### relative statistical uncertainty of the (cut-and-count) yield in cell (j, ilo..ihi)
    g = lambda key, q: np.sum(sums[key][q, ilo:ihi+1, j])
    if 'T' in sums:
        sw, sw2 = g('T', 0), g('T', 1)
        return np.sqrt(sw2)/sw if sw > 0 else np.inf
    r   = (MERGE_PEAKWINDOW[1]-MERGE_PEAKWINDOW[0]) / sum([hi-lo for lo, hi in MERGE_SIDEWINDOWS])
    s   = g('P', 0) - r*g('S', 0)
    var = g('P', 1) + r*r*g('S', 1)
    return np.sqrt(var)/s if s > 0 else np.inf

def merge_neff(sums, j, ilo, ihi):
    ### effective number of entries (sum w)^2 / sum w^2 in cell (j, ilo..ihi) (in the mass window)
    key = 'T' if 'T' in sums else 'W'
    sw, sw2 = np.sum(sums[key][0, ilo:ihi+1, j]), np.sum(sums[key][1, ilo:ihi+1, j])
    return sw*sw/sw2 if sw2 > 0 else 0.

def compute_mergemap(datasums, simsums, xbins, ybins, maxrelerr, minneff, hardedges=[]):
    ### datasums, simsums: output of merge_cell_sums, summed over all data resp. simulation files;
    ### hardedges: indices of xbins edges that may not be crossed.
    ### returns (cells, mergemap): cells = list of (j, ilo, ihi) (ihi inclusive),
    ### mergemap = {str(j): [[ilo, ihi], ...]}
    nxbins, nybins = len(xbins)-1, len(ybins)-1
    bounds = sorted(set([0, nxbins] + [k for k in hardedges if 0 < k < nxbins]))
    def isgood(j, ilo, ihi):
        return (merge_relerr(datasums, j, ilo, ihi) <= maxrelerr
                and merge_relerr(simsums, j, ilo, ihi) <= maxrelerr
                and merge_neff(datasums, j, ilo, ihi) >= minneff)
    def fmt(j, ilo, ihi):
        return '[{:g}, {:g}]: relerr data {:.3f}, sim {:.3f}, neff data {:.0f}'.format(
                xbins[ilo], xbins[ihi+1], merge_relerr(datasums, j, ilo, ihi),
                merge_relerr(simsums, j, ilo, ihi), merge_neff(datasums, j, ilo, ihi))
    cells    = []
    mergemap = {}
    print('Merging bins (maxrelerr = {}, minneff = {}, hard edges at {}):'.format(
          maxrelerr, minneff, [xbins[k] for k in bounds[1:-1]]))
    for j in range(nybins):
        groups = []
        for a, b in zip(bounds[:-1], bounds[1:]):
            seggroups = []
            start     = a
            for i in range(a, b):
                if isgood(j, start, i):
                    seggroups.append([start, i])
                    start = i+1
            if start < b:
                if len(seggroups) > 0:
                    seggroups[-1][1] = b-1
                else:
                    seggroups.append([a, b-1])
                    print('WARNING: row {} [{:g}, {:g}]: not enough statistics even after merging'
                          ' all bins in [{:g}, {:g}].'.format(j, ybins[j], ybins[j+1], xbins[a], xbins[b]))
            groups += seggroups
        mergemap[str(j)] = groups
        cells += [(j, ilo, ihi) for ilo, ihi in groups]
        print('  row {} [{:g}, {:g}]:'.format(j, ybins[j], ybins[j+1]))
        for i in range(nxbins): print('    fine   bin {}'.format(fmt(j, i, i)))
        for ilo, ihi in groups:
            print('    {} cell {}'.format('merged' if ihi > ilo else 'kept  ', fmt(j, ilo, ihi)))
    return (cells, mergemap)


if __name__=='__main__':

    sys.stderr.write('###starting###\n')

    # ------------------------------------------------------------------------
    # Get arguments
    # ------------------------------------------------------------------------
    parser = argparse.ArgumentParser( description = 'Fill histograms' )
    # general arguments
    parser.add_argument('-i',   '--inputconfig',    required=True,  type=os.path.abspath)
    parser.add_argument('-t',   '--treename',       required=True)
    parser.add_argument('-v',   '--variable',       required=True,  type=os.path.abspath)
    parser.add_argument('-o',   '--outputfile',     required=True)
    parser.add_argument('-n',   '--nprocess',                       type=int,               default=-1)
    # arguments for background subtraction
    parser.add_argument(        '--bkgmode',                                                default=None, 
                                choices=[None, 'sideband'])
    parser.add_argument(        '--sidevariable',                   type=os.path.abspath,   default=None)
    parser.add_argument(        '--sideplotdir',                                            default=None)
    # arguments for normalization
    parser.add_argument(        '--normmode',                                               default=None,
                                choices=[None, 'lumi', 'yield', 'range', 'rangeperbin', 'eventyield'])
    parser.add_argument(        '--normvariable',                   type=os.path.abspath,   default=None)
    parser.add_argument(        '--eventtreename',                                          default=None)
    # where the yields for 'range'/'rangeperbin' come from:
    #   fit:    a separate histogram (and, with a sideband variable, mass fit) of normvariable in its range;
    #   binsum: the sum of the already filled (fitted) bins of the main variable inside the range,
    #           so the normalization region closes exactly (requires normvariable == main variable
    #           and the range edges to be bin edges of the main variable)
    parser.add_argument(        '--normsource',                                             default='fit',
                                choices=['fit', 'binsum'])
    # arguments for secondary binning
    parser.add_argument(        '--yvariable',                      type=os.path.abspath,   default=None) 
    parser.add_argument(        '--fitstrategy',                                        default='legacy',
                                choices=['legacy', 'adaptive'])
    # arguments for merging bins of the main variable per bin of the secondary variable (2D only)
    parser.add_argument(        '--binmerge',                                           default='off',
                                choices=['off', 'auto'])
    parser.add_argument(        '--mergemaxrelerr',                 type=float,             default=0.10)
    parser.add_argument(        '--mergeminneff',                   type=float,             default=200)
    # use the same fit model for data and simulation in each cell (adaptive strategy, sideband mode):
    #   off:  every sample selects its own model (default)
    #   data: simulation gets the model of the data fit
    #   neff: the sample with the larger effective number of entries in the cell is the reference
    # the other sample is refitted with the reference model; a reference double Gaussian is imposed
    # with its shape (A2/A1 and sigma2/sigma1 fixed), see count_peak_adaptive (forcemodel)
    parser.add_argument(        '--fitmodelsync',                                       default='off',
                                choices=['off', 'data', 'neff'])
    # fixed peak shape in weak cells (adaptive strategy, sideband mode, 2D with --binmerge auto):
    #   off:  every cell is fitted as usual (default)
    #   weak: cells that still fail the merge criterion after merging (--mergemaxrelerr, --mergeminneff)
    #         are fitted with a fixed peak shape (only the yield and a pol2 background float), for data
    #         and simulation alike, each with a template from its own sample: the other (good) cells of
    #         the same row combined (see fit_peak_template in fitting/count_peak.py); --fitmodelsync does
    #         not apply to these cells
    parser.add_argument(        '--fixedshape',                                         default='off',
                                choices=['off', 'weak'])
    # Lambda veto for K0S candidates (laurelin tree): keep only candidates with both p-pi masses more than
    # this many MeV away from the Lambda mass; 0 = off (default). Removes the fake K0S peak that the K0S/Lambda
    # choice in the ntuplizer makes out of prompt pairs, see tools/lambdaveto.py. It only does so fully if the
    # value is at least the largest distance of the K0S mass window to the K0S mass (62.4 MeV for 0.44-0.56).
    parser.add_argument(        '--lambdaveto',             type=float,                 default=0.)
    # read the trees in chunks of this many entries (0 = in one pass, as before); only the selected
    # candidates of each chunk are kept, so memory scales with the kept candidates (for very large inputs,
    # e.g. V0 files without the d0 cut in the ntuplizer)
    parser.add_argument(        '--readchunk',              type=int,                   default=0)
    args = parser.parse_args()
    if args.lambdaveto<0:
        raise Exception('ERROR: --lambdaveto must be >= 0 (in MeV).')
    if args.lambdaveto>0 and args.treename!='laurelin':
        raise Exception('ERROR: --lambdaveto is only defined for the K0S tree (laurelin), not for {}.'.format(args.treename))
    if args.fixedshape!='off' and args.fitstrategy!='adaptive':
        raise Exception('ERROR: --fixedshape {} requires --fitstrategy adaptive.'.format(args.fixedshape))
    if args.fitmodelsync!='off' and args.fitstrategy!='adaptive':
        raise Exception('ERROR: --fitmodelsync {} requires --fitstrategy adaptive.'.format(args.fitmodelsync))

    # ------------------------------------------------------------------------
    # load input configuration
    # ------------------------------------------------------------------------
    with open(args.inputconfig) as f:
        temp        = json.load(f)
    datain        = temp['datain']
    simin         = temp['mcin']
    ndatafiles    = len(datain)
    nsimfiles     = len(simin)

    # prints for checking
    print('Found following input configuration:')
    for i,datadict in enumerate(datain):
        print('  - Data file {}'.format(i+1))
        for key,val in datadict.items():
            print('    {}: {}'.format(key, val))
    for i,simdict in enumerate(simin):
        print('  - Simulation file {}'.format(i+1))
        for key,val in simdict.items():
            print('    {}: {}'.format(key, val))

    # check if all input files exist
    missing = []
    for sample in simin + datain:
        if not os.path.exists(sample['file']):
            missing.append(sample['file'])
    if len(missing)>0:
        msg = 'ERROR: following input files do not seem to exist:\n'
        for f in missing: msg += '  - {}\n'.format(f)
        raise Exception(msg)

    # era-vs-era comparisons (mcvsdata_submit.py --refera): 'simulation' entries with isdataref are data files
    # of a reference era. They get a constant weight xsection*lumi, with xsection = 1/(reference luminosity),
    # i.e. they are scaled to the luminosity of the data; no generator/pileup weights, hCounter or MC split.
    DATAREFFILES = set(s['file'] for s in simin if s.get('isdataref'))
    if len(DATAREFFILES)>0:
        if not all(s.get('isdataref') for s in simin):
            raise Exception('ERROR: cannot mix simulation and reference data (isdataref) in mcin.')
        if args.fitmodelsync!='off':
            raise Exception('ERROR: --fitmodelsync is not supported for reference data (isdataref).')

    # check luminosity
    totallumi = sum([sample['luminosity'] for sample in simin])
    lumitest  = sum([sample['luminosity'] for sample in datain])
    if( abs(lumitest-totallumi)/float(totallumi)>0.001 ):
        print('WARNING: total luminosity for data and simulation do not agree!')
        print(' (luminosity values for data are only used for plot labels;')
        print(' the values for simulations are used in event weighting and to calculate the sum)')

    # ------------------------------------------------------------------------
    # load variable
    # ------------------------------------------------------------------------
    # load main variable
    with open(args.variable) as f:
        variable = json.load(f)
    print('Found following main variable:')
    for key,val in variable.items(): print('  {}: {}'.format(key,val))

    # load sideband variable
    sidevariable = None # default case if no background subtraction
    if args.bkgmode in ['sideband']:
        if args.sidevariable is None:
            msg = 'ERROR: requested background subtraction via sideband,'
            msg += ' but sideband variable was not specified.'
            raise Exception(msg)
        with open(args.sidevariable) as f:
            sidevariable = json.load(f)
        print('Found following sideband variable:')
        for key,val in sidevariable.items(): print('  {}: {}'.format(key,val))

    # load normalization variable
    normvariable = None # default case if no normalization in range
    if args.normmode in ['range', 'rangeperbin']:
        if args.normvariable is None:
            msg = 'ERROR: requested normalization in range,'
            msg += ' but normalization variable was not specified.'
            raise Exception(msg)
        with open(args.normvariable) as f:
            normvariable = json.load(f)
        print('Found following normalization variable:')
        for key,val in normvariable.items(): print('  {}: {}'.format(key,val))
        # do check on binning of normalization variable
        if len(normvariable['bins'])>2:
            msg = 'WARNING: found more than one bin for normalization variable'
            msg += ' but only min and max are taken into account for normalization range;'
            msg += ' intermediate bin edges are ignored.'
            print(msg)
            normvariable['bins'] = [normvariable['bins'][0], normvariable['bins'][-1]]

    # load secondary variable
    yvariable = None # default case if no secondary variable
    if args.yvariable is not None:
        with open(args.yvariable) as f:
            yvariable = json.load(f)
        print('Found following secondary variable:')
        for key,val in yvariable.items(): print('  {}: {}'.format(key,val))

    if args.normmode=='rangeperbin' and yvariable is None:
        msg = 'ERROR: normalization mode rangeperbin requires a secondary variable (--yvariable).'
        raise Exception(msg)

    # check the settings for --normsource binsum and find the main-variable bins in the normalization range
    normbinrange = None # (first, last) main-variable bin index inside the normalization range
    if args.normsource=='binsum' and args.normmode in ['range', 'rangeperbin']:
        if normvariable['variable']!=variable['variable']:
            msg = 'ERROR: --normsource binsum requires the normalization variable ({})'.format(normvariable['variable'])
            msg += ' to be the main variable ({}).'.format(variable['variable'])
            raise Exception(msg)
        edgeidx = []
        for edge in normvariable['bins']:
            idx = np.nonzero(np.isclose(variable['bins'], edge))[0]
            if len(idx)==0:
                msg = 'ERROR: --normsource binsum requires the normalization range edge {}'.format(edge)
                msg += ' to be a bin edge of the main variable {}.'.format(variable['bins'])
                raise Exception(msg)
            edgeidx.append(int(idx[0]))
        normbinrange = (edgeidx[0], edgeidx[1]-1)
        print('Normalization from the sum of main-variable bins {} to {} ({} < {} < {}).'.format(
              normbinrange[0], normbinrange[1], variable['bins'][edgeidx[0]], variable['variable'],
              variable['bins'][edgeidx[1]]))
    elif args.normsource=='binsum':
        print('WARNING: --normsource binsum only applies to normmode range or rangeperbin; ignoring it.')

    # set luminosity and xsection for simulation to 1 if no lumi scaling is requested
    if args.normmode is None:
        for simdict in simin:
            simdict['luminosity'] = 1
            simdict['xsection']   = 1


    # ------------------------------------------------------------------------
    # define help functions to process a single file:
    #
    #     load_events:    - reads a single input file (+ tree name within that file)
    #                       and returns the per-candidate arrays after all masks
    #                       ('x', 'y', 'w' and, with a sideband variable, 'm');
    #                     - if variable is None, it returns only the weights ('w').
    #     histogram_from_events:
    #                     - fills (or, with a sideband variable, fits) these arrays
    #                       in the bins of variable (and yvariable);
    #                     - output: counts, errors, confidence, confidence_error;
    #                       two-dimensional arrays if a secondary variable is provided,
    #                       or, if a list of cells (j, ilo, ihi) is given (merged Δ bins,
    #                       see compute_mergemap), one-dimensional arrays over these cells.
    #     get_histogram:  - load_events + histogram_from_events for a single file;
    #                     - if variable is None, return sum of weights and corresponding error.
    #     note:   - the counts are normalized to the provided xsection and lumi
    #               (if isdata is False, else each value simply gets weight 1)
    # ------------------------------------------------------------------------
    # diagnostics of every mass fit (one dict per fit, see fitting/count_peak.py::_fit_record),
    # written to histograms.root as the json TNamed 'fitinfo'; they do not affect the histograms
    FITRECORDS = []
    # cells fitted with a fixed peak shape (--fixedshape weak; filled after the merge decision)
    WEAKCELLS = []

    # --fitmodelsync: per cell, the data and simulation fits of the same sample pair (labels
    # '<era> data' and '<era> sim', same cell) are matched here. Data cells are always fitted first
    # (main loop, normalization fits); if the simulation turns out to be the reference ('neff'),
    # the data cell is refitted with the simulation model and the result is applied afterwards
    # (apply_data_refits).
    SYNCREG = {}

    def sync_key(label, j, ilo, ihi):
        base = str(label)
        for tag in (' data', ' sim'):
            base = base.replace(tag, '')
        return (base, int(j), int(ilo), int(ihi))

    def neff_in_window(values, weights, sidevariable):
        inwin = (values >= sidevariable['bins'][0]) & (values < sidevariable['bins'][-1])
        w = weights[inwin]
        sw2 = np.sum(np.power(w, 2))
        return float(np.sum(w)**2/sw2) if sw2 > 0 else 0.

    def forcemodel_from(rec):
        # model of a (free) reference fit as forcemodel dict, or None if it gives no usable model
        if rec is None or rec.get('method') != 'fit' or rec.get('full_integral_fallback'):
            return None
        model = rec.get('sig_model')
        if model == 'single':
            return {'model': 'single', 'bkgdeg': int(rec['sig_bkgdeg']), 'ratios': None}
        if model == 'double' and rec.get('sig_ampratio') is not None:
            return {'model': 'double', 'bkgdeg': int(rec['sig_bkgdeg']),
                    'ratios': (rec['sig_ampratio'], rec['sig_sigmaratio'], rec['sig_sigmacore'])}
        return None

    def apply_data_refits(kind, target=None):
        # apply pending data refits (see histogram_from_events) of the given kind:
        #   'main': update the count arrays of the data dicts in target (list of data dicts)
        #   'norm': return {(base, j): (old count, new count)} for the normalization fits
        out = {}
        for key, entry in SYNCREG.items():
            d = entry.get('data')
            if d is None or d.get('refit') is None or d.get('applied'): continue
            isnorm = '_normrange' in key[0]
            if (kind == 'norm') != isnorm: continue
            new = d['refit']
            if kind == 'main':
                for datadict in target:
                    if sync_key(datadict['label'].strip(' .'), 0, 0, 0)[0] != key[0]: continue
                    for q, name in enumerate(['counts', 'errors', 'confidences', 'conf_errors']):
                        datadict[name][d['pos']] = new[q]
            else:
                out[(key[0], key[1])] = (d['result'][0], new[0])
            d['applied'] = True
        return out

    def load_events(inputfile,
                    treename,
                    variable        = None,
                    isdata          = False,
                    yvariable       = None,
                    xsection        = 1,
                    lumi            = 1,
                    weightvarname   = '_weight',
                    splitrange      = None,          # [lo, hi) fraction of MC to keep (hash split)
                    hcountername    = 'hCounter',
                    sidevariable    = None,
                    nentries        = None,
                    year            = None,          # for reweighter
                    campaign        = None           # for reweighter
        ):
        # open the file and read hcounter
        print('Now running on file {}...'.format(inputfile))
        with open_input(inputfile) as f:
            sumweights            = 1             # default case for data, overwritten for simulation below
            prescale              = None          # to implement later
            isdataref             = (not isdata) and (inputfile in DATAREFFILES)
            if not isdata and not isdataref:
                # hCounter holds the sum of generator weights of all generated events (before any selection);
                # without it the simulation cannot be normalized, so fail instead of guessing
                try:
                    sumweights     = f[hcountername].values()[0]
                except:
                    msg               = 'ERROR: isdata was set to False, but no valid hCounter found in file {}'.format(inputfile)
                    msg               += ' (for provided key {}).'.format(hcountername)
                    msg               += ' Valid keys are {}'.format(f.keys())
                    raise Exception(msg)
                if not sumweights > 0:
                    raise Exception('ERROR: hCounter in file {} has non-positive sum of weights {}'.format(inputfile, sumweights))

            # get main tree and manage number of entries
            tree                  = f[treename]
            nentries_reweight     = 1.

            if( nentries is not None and nentries>0 and nentries<tree.num_entries ):
                nentries_reweight   = tree.num_entries / nentries
            else: nentries        = tree.num_entries
            msg   =   'Tree {} was found to have {} entries,'.format(                     treename, tree.num_entries)
            msg   +=  ' of which {} will be read (using reweighting factor {}).'.format(  nentries, nentries_reweight)
            print(msg)

            # The tree is read in chunks of args.readchunk entries (one chunk if 0). Per chunk the MC split,
            # the x/y ranges and the Lambda veto are applied and only the kept candidates are stored; the
            # global quantities (sum of generator weights in the split) are summed over the chunks and the
            # normalization is applied at the end, with the same operations as for a single pass, so a single
            # chunk gives bit-identical results.
            chunksize             = args.readchunk if args.readchunk>0 else nentries
            chunks                = [(c, min(c+chunksize, nentries)) for c in range(0, nentries, chunksize)]
            if len(chunks)>1: print('Reading {} entries in {} chunks of {}.'.format(nentries, len(chunks), chunksize))
            def read(branch, c0, c1):
                return tree[branch].array(library='np', entry_start=c0, entry_stop=c1)

            # Optional MC split: keep the events whose hash value u in [0,1) falls in splitrange = [lo, hi).
            # The hash is computed from event/run number, so it is uncorrelated with entry order and kinematics,
            # and the subsets of different years (see get_mc_split_info in mcvsdata_getfiles.py) are disjoint.
            dosplit               = (not isdata) and (not isdataref) and (splitrange is not None)
            if not isdata and not isdataref:
                # pileup reweighting (done before normalization, so normalization uses post-pileup weights);
                # per-era names are mapped back to their pileup year (need more elegant solution, but should work)
                if year in ['2022postEEE', '2022postEEF', '2022postEEG']:
                    year_pu         = '2022postEE'
                elif '2022' in year:
                    year_pu             = year.rstrip('BCD')
                else:
                    year_pu             = year.rstrip('ABCDEFGHI')
                pileupreweighter    = PileupReweighter(campaign, year_pu)
                pileupreweighter.initsample(inputfile)

            # 1D: dummy secondary variable (easier than if else statements below); its range needs the
            # minimum and maximum over all entries
            dim = 1
            if yvariable is not None: dim = 2
            elif variable is not None:
                dummyvar            = tree.keys()[0]
                dummymin            = None
                dummymax            = None
                for (c0, c1) in chunks:
                    dummyvalues     = read(dummyvar, c0, c1)
                    if dosplit:
                        dummyvalues = dummyvalues[get_split_mask(tree, c1, splitrange, entry_start=c0)]
                    if len(dummyvalues)==0: continue
                    cmin, cmax      = np.min(dummyvalues), np.max(dummyvalues)
                    dummymin        = cmin if dummymin is None else min(dummymin, cmin)
                    dummymax        = cmax if dummymax is None else max(dummymax, cmax)
                yvariable           = {'variable': dummyvar, 'bins': [dummymin/2., dummymax*2]}

            nsel                  = 0
            sumraw                = 0.
            sumrawsplit           = 0.
            nveto                 = 0
            nvetoall              = 0
            parts                 = {'w': [], 'x': [], 'y': [], 'm': []}
            for (c0, c1) in chunks:
                splitmask = None
                if dosplit:
                    splitmask = get_split_mask(tree, c1, splitrange, entry_start=c0)
                    nsel     += int(np.count_nonzero(splitmask))

                # unnormalized weights
                if isdata or isdataref:
                    rawpu           = None
                else:
                    rawweights      = read(weightvarname, c0, c1)
                    sumraw          += np.sum(rawweights)
                    if splitmask is not None:
                        rawweights  = rawweights[splitmask]
                        sumrawsplit += np.sum(rawweights)
                    ntrueint        = read('_nTrueInt', c0, c1)
                    if splitmask is not None:
                        ntrueint    = ntrueint[splitmask]
                    rawpu           = np.multiply(rawweights, pileupreweighter.getreweight(ntrueint))

                # if no variable was specified, only the weights are needed
                if variable is None:
                    parts['w'].append(rawpu if rawpu is not None else np.ones(c1-c0))
                    continue

                # get the variable and some masks
                varvalues           = read(variable['variable'], c0, c1)
                if splitmask is not None:
                    varvalues       = varvalues[splitmask]
                nanmask             = np.isnan(varvalues)
                rangemask           = ((varvalues > variable['bins'][0]) & (varvalues < variable['bins'][-1]))
                totalmask           = ((~nanmask) & rangemask)
                if args.lambdaveto>0:
                    vetomask        = lambda_veto_mask(tree, args.lambdaveto/1000., entry_stop=c1, entry_start=c0)
                    if splitmask is not None:
                        vetomask    = vetomask[splitmask]
                    nveto           += int(np.count_nonzero(vetomask))
                    nvetoall        += len(vetomask)
                    totalmask       = (totalmask & vetomask)

                # get the secondary variable
                yvarvalues          = read(yvariable['variable'], c0, c1)
                if splitmask is not None:
                    yvarvalues      = yvarvalues[splitmask]
                ynanmask            = np.isnan(yvarvalues)
                yrangemask          = ((yvarvalues >= yvariable['bins'][0]) & (yvarvalues <= yvariable['bins'][-1]))
                totalmask           = (totalmask & (~ynanmask) & yrangemask)

                # keep only the candidates inside the x and y ranges
                # (the per-bin masks in histogram_from_events are stricter, so this changes nothing)
                parts['x'].append(varvalues[totalmask])
                parts['y'].append(yvarvalues[totalmask])
                parts['w'].append(rawpu[totalmask] if rawpu is not None else np.ones(int(np.count_nonzero(totalmask))))
                if sidevariable is not None:
                    sidebandvalues  = read(sidevariable['variable'], c0, c1)
                    if splitmask is not None:
                        sidebandvalues = sidebandvalues[splitmask]
                    parts['m'].append(sidebandvalues[totalmask])

            if dosplit:
                print('Applying MC split [{:.4f}, {:.4f}): selected {}/{} entries.'.format(
                    splitrange[0], splitrange[1], nsel, nentries))
                if nsel == 0:
                    msg = 'ERROR: MC split {} selected 0 events.'.format(splitrange)
                    raise Exception(msg)
            if args.lambdaveto>0 and variable is not None:
                print('Lambda veto ({:g} MeV) keeps {} of {} candidates.'.format(args.lambdaveto, nveto, nvetoall))

            # normalize the weights
            weights               = np.concatenate(parts['w']) if len(parts['w'])>0 else np.zeros(0)
            if isdata:
                pass
            elif isdataref:
                weights    = weights * xsection * lumi
            else:
                # fraction of the generated sample in this split: the hash is independent of the selection,
                # so it can be estimated from the selected events in the tree
                splitfraction       = 1.
                if dosplit:
                    splitfraction   = sumrawsplit / sumraw
                    print('MC split keeps a fraction {:.4f} of the sum of generator weights.'.format(splitfraction))
                # normalize to xsection*lumi with the sum of generator weights of all generated events
                # (hCounter, scaled by the split fraction), so that the selection efficiency is kept.
                # Until 2026-11-27 this divided by the sum of the selected (pileup-reweighted) weights,
                # which set every simulation total to xsection*lumi (efficiency = 1).
                # The pileup ratio is normalized to the MC profile (sum(w*mc) = 1), so it needs no extra factor.
                weights             = weights / (sumweights * splitfraction) * xsection * lumi

            # correct for reading only part of the tree (data and simulation)
            weights               = weights * nentries_reweight

            # if no variable was specified, only the weights are needed
            if variable is None:
                return {'w': weights}

            events = {'dim': dim, 'yvariable': yvariable,
                      'x': np.concatenate(parts['x']), 'y': np.concatenate(parts['y']), 'w': weights}
            if sidevariable is not None:
                events['m']         = np.concatenate(parts['m'])
        return events


    def histogram_from_events(events,
                    variable,
                    sidevariable    = None,
                    isdata          = False,
                    lumi            = 1,
                    label           = None,
                    cells           = None           # list of (j, ilo, ihi): merged cells (2D only)
        ):
        dim             = events['dim']
        yvariable       = events['yvariable']
        varvalues       = events['x']
        yvarvalues      = events['y']
        weights         = events['w']
        nxbins          = len(variable['bins'])-1
        nybins          = len(yvariable['bins'])-1

        # case of no background subtraction
        if sidevariable is None:
            counts              = np.histogram2d(
                                    varvalues,
                                    yvarvalues,
                                    bins    = (variable['bins'], yvariable['bins']),
                                    weights = weights
                                )[0]
            errors              = np.sqrt(np.histogram2d(
                                        varvalues,
                                        yvarvalues,
                                        bins    = (variable['bins'], yvariable['bins']),
                                        weights = np.power(weights,2))[0]
                                )
            # sum the fine bins of each merged cell
            if cells is not None:
                counts          = np.array([np.sum(counts[ilo:ihi+1, j]) for (j, ilo, ihi) in cells])
                errors          = np.array([np.sqrt(np.sum(np.power(errors[ilo:ihi+1, j], 2)))
                                            for (j, ilo, ihi) in cells])

        # do background subtraction
        else:
            sidebandvalues      = events['m']

            # list of cells to fit: every fine bin (main variable outer, secondary variable inner),
            # or the merged cells if provided
            fitcells            = cells
            if cells is None:
                fitcells        = [(j, i, i) for i in range(nxbins) for j in range(nybins)]
            results             = np.zeros((len(fitcells), 4))
            i_of_k              = [ilo for (j, ilo, ihi) in fitcells]

            # peak templates for the weak cells (--fixedshape weak), per row j: the other (good) cells of
            # row j combined; if row j has none, all good cells of all rows. Only within the fitted cells.
            templates           = {}
            weakhere            = [c for c in fitcells if c in WEAKCELLS] if cells is not None else []
            def cellmask(cs):
                m = np.zeros(len(varvalues), dtype=bool)
                for (jj, a, b) in cs:
                    m |= ((varvalues > variable['bins'][a]) & (varvalues < variable['bins'][b+1])
                          & (yvarvalues > yvariable['bins'][jj]) & (yvarvalues < yvariable['bins'][jj+1]))
                return m
            for j in sorted(set(c[0] for c in weakhere)):
                good    = [c for c in fitcells if c[0]==j and c not in WEAKCELLS]
                source  = 'row'
                if len(good)==0:
                    good    = [c for c in fitcells if c not in WEAKCELLS]
                    source  = 'allrows'
                tpl     = None
                if len(good)>0:
                    m       = cellmask(good)
                    tpl     = fit_peak_template(sidebandvalues[m], weights[m], sidevariable,
                                                name='{}_template_ybin{}'.format(label, j).replace(' ','_'))
                if tpl is not None:
                    tpl['source'] = source
                    tpl['cells']  = [list(c) for c in good]
                else:
                    print('WARNING: --fixedshape: no peak template for {} row {}; its weak cells are fitted freely.'.format(label, j))
                templates[j] = tpl

            # loop over cells
            for k, (j, ilo, ihi) in enumerate(fitcells):
                low, high       = variable['bins'][ilo], variable['bins'][ihi+1]
                ylow, yhigh     = yvariable['bins'][j], yvariable['bins'][j+1]
                # subselect sideband variable values in this cell
                mask                = ((varvalues > low) & (varvalues < high)
                                       & (yvarvalues > ylow) & (yvarvalues < yhigh))
                thissidebandvalues  = sidebandvalues[mask]
                thisweights         = weights[mask]

                # make extra info
                extrainfo           = '{0:.2f} < '.format(low)
                extrainfo           += variable['label']
                extrainfo           += ' < {0:.2f}'.format(high)
                if dim==2:
                    extrainfo         += '<< {0:.2f} < '.format(ylow)
                    extrainfo         += yvariable['label']
                    extrainfo         += ' < {0:.2f}'.format(yhigh)

                # fit background and count what is left in peak
                histlabel = 'Data' if isdata else ('Reference data' if len(DATAREFFILES)>0 else 'Simulation')
                if ilo==ihi:    histname    = '{}_bin{}'.format(label, ilo)
                else:           histname    = '{}_bin{}-{}'.format(label, ilo, ihi)
                if dim==2: histname     += '_ybin{}'.format(j)

                # fit diagnostics of this fit (written as the 'fitinfo' TNamed, see FITRECORDS)
                fitrecord       = {
                    'sample':   str(label).split('_normrange')[0],
                    'kind':     'norm' if '_normrange' in str(label) else 'main',
                    'isdata':   int(bool(isdata)),
                    'ix_lo':    int(ilo), 'ix_hi': int(ihi), 'iy': int(j),
                    'xlow':     float(low), 'xhigh': float(high),
                    'ylow':     float(ylow), 'yhigh': float(yhigh),
                }
                fitkwargs       = dict(
                    mode            = 'hybrid',
                    label           = histlabel,
                    lumi            = lumi,
                    extrainfo       = extrainfo,
                    histname        = histname,
                    plotdir         = args.sideplotdir,
                    fit_strategy    = args.fitstrategy,
                )
                # --fixedshape weak: fixed peak shape from the template of this row (no fitmodelsync)
                if (j, ilo, ihi) in weakhere and templates.get(j) is not None:
                    tpl         = templates[j]
                    shape       = {key: tpl[key] for key in ('mean', 'sigma1', 'frac', 'sigma2')}
                    fitkwargs['extrainfo'] = extrainfo + '<<Fixed peak shape ({})'.format(
                                             'this row' if tpl['source']=='row' else 'all rows')
                    results[k]  = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, fixedshape=shape, **fitkwargs)
                    fitrecord.update({'fixedshape_cell': 1, 'template_source': tpl['source'],
                                      'template_model': tpl['model'], 'template_neff': tpl['neff'],
                                      'template_cells': tpl['cells']})
                    FITRECORDS.append(fitrecord)
                    continue
                if args.fitmodelsync=='off':
                    results[k]  = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, **fitkwargs)
                    FITRECORDS.append(fitrecord)
                    continue

                # --fitmodelsync: pair data and simulation fits of this cell
                key             = sync_key(label, j, ilo, ihi)
                entry           = SYNCREG.setdefault(key, {})
                pos             = (k,) if cells is not None else ((i_of_k[k], j) if dim==2 else (i_of_k[k],))
                thisneff        = neff_in_window(thissidebandvalues, thisweights, sidevariable)
                if isdata:
                    # data is fitted first, with a free model choice
                    basekeys    = dict(fitrecord)
                    results[k]  = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, **fitkwargs)
                    entry['data'] = {'record': fitrecord, 'recidx': len(FITRECORDS), 'pos': pos,
                                     'neff': thisneff, 'result': tuple(results[k]),
                                     'values': thissidebandvalues, 'weights': thisweights,
                                     'fitkwargs': fitkwargs, 'basekeys': basekeys}
                    FITRECORDS.append(fitrecord)
                    continue
                d               = entry.get('data')
                if d is None:
                    print('WARNING: --fitmodelsync: no data fit found for {}; fitting freely.'.format(key))
                    results[k]  = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, **fitkwargs)
                    FITRECORDS.append(fitrecord)
                    continue
                simref          = (args.fitmodelsync=='neff' and thisneff > d['neff'])
                if not simref:
                    # simulation follows the data model
                    force       = forcemodel_from(d['record'])
                    results[k]  = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, forcemodel=force, **fitkwargs)
                    fitrecord.update({'sync_role': 'follower' if force is not None else 'free',
                                      'sync_ref_neff': d['neff']})
                    d['record']['sync_role'] = 'reference'
                    FITRECORDS.append(fitrecord)
                    continue
                # simulation is the reference: free fit, then refit the data cell with its model
                results[k]      = count_peak_unbinned(thissidebandvalues, thisweights, sidevariable,
                                                      fitrecord=fitrecord, **fitkwargs)
                fitrecord.update({'sync_role': 'reference'})
                FITRECORDS.append(fitrecord)
                force           = forcemodel_from(fitrecord)
                if force is None:
                    d['record']['sync_role'] = 'free'
                    continue
                newrecord       = dict(d['basekeys'])
                d['refit']      = tuple(count_peak_unbinned(d['values'], d['weights'], sidevariable,
                                                            fitrecord=newrecord, forcemodel=force,
                                                            **d['fitkwargs']))
                newrecord.update({'sync_role': 'follower', 'sync_ref_neff': thisneff,
                                  'npeak_free': d['result'][0]})
                FITRECORDS[d['recidx']] = newrecord

            if cells is None:
                results         = results.reshape((nxbins, nybins, 4))
                counts, errors, confidence, confidence_error = [results[:,:,q] for q in range(4)]
            else:
                counts, errors, confidence, confidence_error = [results[:,q] for q in range(4)]

        # remove superfluous dimension for one-dimensional arrays
        if dim==1:
            counts = counts[:,0]
            errors = errors[:,0]

        # return histogram with counts and corresponding errors
        if sidevariable is None:
            return (counts, errors, 0, 0)
        return (counts, errors, confidence, confidence_error)


    def get_histogram(inputfile,
                    treename,
                    variable        = None,
                    isdata          = False,
                    yvariable       = None,
                    xsection        = 1,
                    lumi            = 1,
                    weightvarname   = '_weight',
                    splitrange      = None,          # [lo, hi) fraction of MC to keep (hash split)
                    hcountername    = 'hCounter',
                    sidevariable    = None,
                    label           = None,
                    nentries        = None,
                    year            = None,          # for reweighter
                    campaign        = None           # for reweighter
        ):
        events = load_events(inputfile, treename,
                    variable        = variable,
                    isdata          = isdata,
                    yvariable       = yvariable,
                    xsection        = xsection,
                    lumi            = lumi,
                    weightvarname   = weightvarname,
                    splitrange      = splitrange,
                    hcountername    = hcountername,
                    sidevariable    = sidevariable,
                    nentries        = nentries,
                    year            = year,
                    campaign        = campaign)

        # if no variable was specified, return sum of weights
        if variable is None:
            weights         = events['w']
            return (np.sum(weights), np.sqrt(np.sum(np.power(weights, 2))), 0, 0)

        return histogram_from_events(events, variable,
                    sidevariable    = sidevariable,
                    isdata          = isdata,
                    lumi            = lumi,
                    label           = label)
 
    # ------------------------------------------------------------------------
    # loop over input files and fill histograms
    # ------------------------------------------------------------------------
    # Optional merging of main-variable bins per secondary-variable bin (see compute_mergemap):
    # each file is read once into memory, the merge decision is made from the statistics of all
    # data and simulation files together, and then every file is fitted in the merged cells.
    mergecells  = None
    mergemap    = None
    cellrows    = None
    if args.binmerge=='auto' and yvariable is None:
        print('WARNING: --binmerge auto only applies to two-dimensional histograms; ignoring it.')
    domerge     = (args.binmerge=='auto' and yvariable is not None)
    if args.fixedshape!='off' and not (domerge and sidevariable is not None):
        print('WARNING: --fixedshape {} only applies to two-dimensional histograms with --binmerge auto'
              ' and a sideband variable; ignoring it.'.format(args.fixedshape))

    def load_sample(sdict, isdata):
        if isdata:
            return load_events(sdict['file'], args.treename,
                               variable        = variable,
                               yvariable       = yvariable,
                               isdata          = True,
                               lumi            = sdict['luminosity'],
                               sidevariable    = sidevariable,
                               nentries        = args.nprocess)
        return load_events(sdict['file'], args.treename,
                           variable        = variable,
                           yvariable       = yvariable,
                           isdata          = False,
                           xsection        = sdict['xsection'],
                           lumi            = sdict['luminosity'],
                           splitrange      = sdict.get('splitrange', None),
                           sidevariable    = sidevariable,
                           nentries        = args.nprocess,
                           year            = sdict['year'],
                           campaign        = sdict['campaign'])

    if domerge:
        print('===== BIN MERGING: reading all files once to decide on the merged bins =====')
        masswindow  = None
        if sidevariable is not None:
            masswindow  = (sidevariable['bins'][0], sidevariable['bins'][-1])
            for lo, hi in (MERGE_PEAKWINDOW,)+MERGE_SIDEWINDOWS:
                if lo < masswindow[0] or hi > masswindow[1]:
                    print('WARNING: merge window [{}, {}] is outside the sideband variable range {}.'.format(
                          lo, hi, masswindow))
        sumstot     = {True: None, False: None}
        for sdict, isdata in [(d, True) for d in datain] + [(s, False) for s in simin]:
            sdict['events'] = load_sample(sdict, isdata)
            sums            = merge_cell_sums(sdict['events'], variable['bins'], yvariable['bins'], masswindow)
            if sumstot[isdata] is None: sumstot[isdata] = sums
            else: sumstot[isdata] = {key: sumstot[isdata][key]+sums[key] for key in sums}
        if sumstot[True] is None or sumstot[False] is None:
            raise Exception('ERROR: --binmerge auto needs at least one data and one simulation file.')
        # hard edges: the normalization range, if it is defined in the main variable
        hardedges   = []
        if normvariable is not None and normvariable['variable']==variable['variable']:
            for edge in normvariable['bins']:
                idx = np.nonzero(np.isclose(variable['bins'], edge))[0]
                if len(idx)>0: hardedges.append(int(idx[0]))
                else: print('WARNING: normalization range edge {} is not a bin edge;'.format(edge)
                            + ' merged bins may cross it.')
        mergecells, mergemap = compute_mergemap(sumstot[True], sumstot[False],
                                    variable['bins'], yvariable['bins'],
                                    args.mergemaxrelerr, args.mergeminneff, hardedges=hardedges)
        cellrows    = np.array([j for (j, ilo, ihi) in mergecells])
        # cells that fail the merge criterion even after merging (--fixedshape weak)
        if args.fixedshape=='weak' and sidevariable is not None:
            for (j, ilo, ihi) in mergecells:
                rd, rs  = merge_relerr(sumstot[True], j, ilo, ihi), merge_relerr(sumstot[False], j, ilo, ihi)
                nd      = merge_neff(sumstot[True], j, ilo, ihi)
                if not (rd <= args.mergemaxrelerr and rs <= args.mergemaxrelerr and nd >= args.mergeminneff):
                    WEAKCELLS.append((j, ilo, ihi))
            print('--fixedshape weak: {} of {} cells get a fixed peak shape: {}'.format(len(WEAKCELLS), len(mergecells),
                  ', '.join('row {} [{:g}, {:g}]'.format(j, variable['bins'][ilo], variable['bins'][ihi+1])
                            for (j, ilo, ihi) in WEAKCELLS)))

    def fill_sample(sdict, isdata):
        label   = sdict['label'].strip(' .')
        if domerge:
            res = histogram_from_events(sdict.pop('events'), variable,
                                        sidevariable    = sidevariable,
                                        isdata          = isdata,
                                        lumi            = sdict['luminosity'],
                                        label           = label,
                                        cells           = mergecells)
        elif isdata:
            res = get_histogram(sdict['file'], args.treename,
                                variable        = variable,
                                yvariable       = yvariable,
                                isdata          = True,
                                lumi            = sdict['luminosity'],
                                sidevariable    = sidevariable,
                                label           = label,
                                nentries        = args.nprocess)
        else:
            res = get_histogram(sdict['file'], args.treename,
                                variable        = variable,
                                yvariable       = yvariable,
                                isdata          = False,
                                xsection        = sdict['xsection'],
                                lumi            = sdict['luminosity'],
                                splitrange      = sdict.get('splitrange', None),
                                sidevariable    = sidevariable,
                                label           = label,
                                nentries        = args.nprocess,
                                year            = sdict['year'],
                                campaign        = sdict['campaign'])
        sdict['counts'], sdict['errors'], sdict['confidences'], sdict['conf_errors'] = res

    # Data files
    print('===== STARTING MAIN LOOP: Reading DATA files =====')
    for datadict in datain:
        print('Now running on data file {}...'.format(datadict['file']))
        fill_sample(datadict, True)
    # Simulation files
    for simdict in simin:
        print('Now running on simulation file {}...'.format(simdict['file']))
        fill_sample(simdict, False)
    # data cells refitted with the simulation model (--fitmodelsync neff)
    if args.fitmodelsync!='off':
        apply_data_refits('main', datain)
        nfit = sum(1 for r in FITRECORDS if r.get('sync_role') is not None)
        print('fitmodelsync {}: {} paired fits, {} data refits'.format(args.fitmodelsync, nfit,
              sum(1 for r in FITRECORDS if r.get('isdata') and r.get('sync_role')=='follower')))

    # clip histograms to minimum zero
    for datadict in datain:
        datadict['counts']      = np.clip(datadict['counts'],           0, None)
        datadict['errors']      = np.clip(datadict['errors'],           0, None)
        datadict['confidences'] = np.clip(datadict['confidences'],      0, None)
        datadict['conf_errors'] = np.clip(datadict['conf_errors'],      0, None)
    for simdict in simin:
        simdict['counts']       = np.clip(simdict['counts'],            0, None)
        simdict['errors']       = np.clip(simdict['errors'],            0, None)
        simdict['confidences']  = np.clip(simdict['confidences'],       0, None)
        simdict['conf_errors']  = np.clip(simdict['conf_errors'],       0, None)

    # ------------------------------------------------------------------------
    # helper for --normsource binsum: sum of the filled (and clipped) counts
    # in the main-variable bins inside the normalization range,
    # returned per bin of the secondary variable (an array of length 1 for 1D histograms)
    # ------------------------------------------------------------------------
    def normrange_binsum(counts):
        ifirst, ilast = normbinrange
        if mergecells is not None:
            # merged cells: one-dimensional array over the cells (j, ilo, ihi)
            res = np.zeros(len(yvariable['bins'])-1)
            for k, (j, ilo, ihi) in enumerate(mergecells):
                inside  = (ilo>=ifirst and ihi<=ilast)
                outside = (ihi<ifirst or ilo>ilast)
                if not (inside or outside):
                    msg = 'ERROR: merged cell (row {}, bins {}-{}) crosses the normalization range.'.format(j, ilo, ihi)
                    raise Exception(msg)
                if inside: res[j] += counts[k]
            return res
        if np.ndim(counts)==1:
            return np.array([np.sum(counts[ifirst:ilast+1])])
        return np.sum(counts[ifirst:ilast+1, :], axis=0)

    # ------------------------------------------------------------------------
    # Apply Normalization:
    #     - now need to manage additional normalization of histograms.
    #       for normmode=None and normmode='lumi', no additional steps are needed;
    #     - other cases: treated below
    # ------------------------------------------------------------------------
    # for normmode 'yield', normalize sum of simulation to sum of data
    if args.normmode=='yield':
        print('Normalizing simulation yield to data yield...')
    
        # Get Simulation count
        simsum                          = 0
        for simdict in simin: simsum    += np.sum(simdict['counts'])
    
        # Get Data count
        datasum                         = 0
        for datadict in datain: datasum += np.sum(datadict['counts'])
    
        # Compare data vs. sim
        scale                           = datasum / simsum
    
        # Scale simulation to sum of data
        for simdict in simin:
            simdict['counts']     = simdict['counts']*scale
            simdict['errors']     = simdict['errors']*scale
            simdict['confidences']= simdict['confidences']*scale
            simdict['conf_errors']= simdict['conf_errors']*scale

    # ------------------------------------------------------------------------
    # ------------------------------------------------------------------------
    # for normmode 'range', normalize sum of simulation to sum of data,
    # but the sum is calculated only for a given variable in given range
    if args.normmode=='range' and args.normsource=='binsum':
        print('Normalizing simulation yield to data yield in range (sum of the filled bins)...')
        datasum     = sum(np.sum(normrange_binsum(datadict['counts'])) for datadict in datain)
        simsum      = sum(np.sum(normrange_binsum(simdict['counts']))  for simdict in simin)
        scale       = datasum / simsum
        print('  data = {:.6g}, sim = {:.6g}, scale = {:.6g}'.format(datasum, simsum, scale))
        for simdict in simin:
            simdict['counts']             = simdict['counts']*scale
            simdict['errors']             = simdict['errors']*scale
            simdict['confidences']        = simdict['confidences']*scale
            simdict['conf_errors']        = simdict['conf_errors']*scale

    if args.normmode=='range' and args.normsource=='fit':
        print('Normalizing simulation yield to data yield in range...')
    
        # Get Data count
        datasum     = 0
        for datadict in datain:
            counts, _, confs, c_ = get_histogram(
            #counts, _   = get_histogram(
                               datadict['file'], 
                           args.treename,
                           variable    =normvariable,
                           isdata      =True,
                           label       =datadict['label'].strip(' .')+'_normrange',
                           sidevariable=sidevariable,
                           nentries    =args.nprocess
                        )
            if len(counts)!=1:
                msg = 'ERROR: counts has unexpected length, check the binning of normvariable.'
                raise Exception(msg)


            datasum  += counts[0]
    
        # Get Simulation count
        simsum      = 0
        for simdict in simin:
            xsection     = simdict['xsection']
            lumi         = simdict['luminosity']
            splitrange   = simdict.get('splitrange', None)
            

            
            # Also compute file-level sum for diagnostic comparison
            file_total, _, _, _ = get_histogram(
                            simdict['file'], 
                            args.treename,
                            variable    = None,  # This returns sum(weights) for entire file
                            isdata      = False,
                            xsection    = xsection,
                            lumi        = lumi,
                            splitrange  = splitrange,
                            label       = simdict['label'].strip(' .')+'_filetotal',
                            nentries    = args.nprocess,
                            year        = simdict['year'],
                            campaign    = simdict['campaign']
                        )
            
            counts, _, confs, c_ = get_histogram(
            #counts, _   = get_histogram(
                            simdict['file'], 
                            args.treename,
                            variable    =normvariable,
                            isdata      =False, 
                            xsection    =xsection, 
                            lumi        =lumi,
                            splitrange  = splitrange,
                            label       =simdict['label'].strip(' .')+'_normrange',
                            sidevariable=sidevariable,
                            nentries    =args.nprocess,
                            year        =simdict['year'], 
                            campaign    =simdict['campaign']
                        )
            if len(counts)!=1:
                msg = 'ERROR: counts has unexpected length, check the binning of normvariable.'
                raise Exception(msg)

            simsum  += counts[0]

        # data normalization fits refitted with the simulation model (--fitmodelsync neff)
        for (base, j), (old, new) in apply_data_refits('norm').items():
            if base.endswith('_normrange'): datasum += new - old
    
        # Compare data vs. sim
        scale   = datasum / simsum
        print('  data = {:.6g}, sim = {:.6g}, scale = {:.6g}'.format(datasum, simsum, scale))

    
        # Scale simulation to sum of data
        for simdict in simin:
            simdict['counts']             = simdict['counts']*scale
            simdict['errors']             = simdict['errors']*scale
            simdict['confidences']        = simdict['confidences']*scale
            simdict['conf_errors']        = simdict['conf_errors']*scale

    # ------------------------------------------------------------------------
    # for normmode 'rangeperbin' (2D only), normalize simulation to data
    # separately in each bin of the secondary variable (y):
    # for every y bin j, the scale factor is the ratio of data to simulation
    # for normvariable in its range (e.g. _RPV in [0, 0.5] cm) within that y bin,
    # and it is applied to the full row j (all bins of the main variable).
    if args.normmode=='rangeperbin':
        print('Normalizing simulation yield to data yield in range, per bin of the secondary variable...')
        nybins      = len(yvariable['bins'])-1

        # Get Data count per y bin
        datasum     = np.zeros(nybins)
        simsum      = np.zeros(nybins)
        if args.normsource=='binsum':
            print('  (from the sum of the filled bins in the normalization range)')
            for datadict in datain: datasum += normrange_binsum(datadict['counts'])
            for simdict in simin:   simsum  += normrange_binsum(simdict['counts'])
        for datadict in (datain if args.normsource=='fit' else []):
            counts, _, _, _ = get_histogram(
                           datadict['file'],
                           args.treename,
                           variable    =normvariable,
                           yvariable   =yvariable,
                           isdata      =True,
                           label       =datadict['label'].strip(' .')+'_normrangeperbin',
                           sidevariable=sidevariable,
                           nentries    =args.nprocess
                        )
            if counts.shape!=(1, nybins):
                msg = 'ERROR: counts has unexpected shape {}, check the binning of normvariable.'.format(counts.shape)
                raise Exception(msg)
            datasum += np.clip(counts[0], 0, None)

        # Get Simulation count per y bin
        for simdict in (simin if args.normsource=='fit' else []):
            counts, _, _, _ = get_histogram(
                            simdict['file'],
                            args.treename,
                            variable    =normvariable,
                            yvariable   =yvariable,
                            isdata      =False,
                            xsection    =simdict['xsection'],
                            lumi        =simdict['luminosity'],
                            splitrange  =simdict.get('splitrange', None),
                            label       =simdict['label'].strip(' .')+'_normrangeperbin',
                            sidevariable=sidevariable,
                            nentries    =args.nprocess,
                            year        =simdict['year'],
                            campaign    =simdict['campaign']
                        )
            if counts.shape!=(1, nybins):
                msg = 'ERROR: counts has unexpected shape {}, check the binning of normvariable.'.format(counts.shape)
                raise Exception(msg)
            simsum += np.clip(counts[0], 0, None)

        # data normalization fits refitted with the simulation model (--fitmodelsync neff)
        for (base, j), (old, new) in apply_data_refits('norm').items():
            if base.endswith('_normrangeperbin'): datasum[j] += max(new, 0) - max(old, 0)

        # Compare data vs. sim per y bin
        scale       = np.zeros(nybins)
        for j in range(nybins):
            ylow, yhigh = yvariable['bins'][j], yvariable['bins'][j+1]
            if simsum[j]>0:
                scale[j] = datasum[j] / simsum[j]
            else:
                msg = 'WARNING: simulation yield in normalization range is zero'
                msg += ' for {} < {} < {}; setting scale factor to 0 for this bin.'.format(
                        ylow, yvariable['variable'], yhigh)
                print(msg)
            print('  y bin {} [{}, {}]: data = {:.6g}, sim = {:.6g}, scale = {:.6g}'.format(
                    j, ylow, yhigh, datasum[j], simsum[j], scale[j]))

        # Scale each row (y bin) of simulation with its own factor
        for simdict in simin:
            for key in ['counts', 'errors', 'confidences', 'conf_errors']:
                if np.ndim(simdict[key])==2:
                    simdict[key] = simdict[key]*scale[np.newaxis, :]
                # merged cells: one-dimensional arrays over the cells, cellrows holds each cell's row
                elif mergecells is not None and np.ndim(simdict[key])==1:
                    simdict[key] = simdict[key]*scale[cellrows]

    # ------------------------------------------------------------------------
    # for normmode 'eventyield', scale using event weights
    if args.normmode=='eventyield':
        print('Normalizing simulation event yield to data event yield...')
        if args.eventtreename is None:
            msg = 'ERROR: requested normalization by event yield, but event tree name was not specified.'
            raise Exception(msg)
    
        # Get Data count
        datasum     = 0
        for datadict in datain:
            sumweights, _, confs, c_ = get_histogram(
            #sumweights, _   = get_histogram(
                                datadict['file'], 
                                args.eventtreename, 
                                isdata    =True, 
                                nentries  =args.nprocess
                            )

            print('Eventyield data {} sumweights = {}'.format(datadict['label'].strip(' .'), sumweights))
            datasum  += sumweights
    
        # Get Simulation count
        simsum      = 0
        for simdict in simin:
            xsection      = simdict['xsection']
            lumi          = simdict['luminosity']
            sumweights, _, confs, c_ = get_histogram(
            #sumweights, _ = get_histogram(
                                simdict['file'], 
                                args.eventtreename,
                                isdata      =False, 
                                xsection    =xsection, 
                                lumi        =lumi,
                                splitrange  =simdict.get('splitrange', None),
                                nentries    =args.nprocess,
                                year        =simdict['year'], 
                                campaign    =simdict['campaign']
                            )

            print('Eventyield sim {} split={} sumweights = {}'.format(simdict['label'].strip(' .'), simdict.get('splitrange', None), sumweights))
            simsum  += sumweights
    
        # Compare data vs. sim
        scale = datasum / simsum
    
        # Scale simulation to sum of data
        for simdict in simin:
            simdict['counts']             = simdict['counts']*scale
            simdict['errors']             = simdict['errors']*scale
            simdict['confidences']        = simdict['confidences']*scale
            simdict['conf_errors']        = simdict['conf_errors']*scale

    # ------------------------------------------------------------------------
    # write histograms and meta-info to file:
    #     note:   - for now this is done with PyROOT instead of uproot
    # ------------------------------------------------------------------------
    print('Writing histograms to file...')

    # conversion of a counts/errors array to a ROOT histogram:
    # TH1 (1D), TH2 (2D) or, with merged bins, TH2Poly (one poly bin per merged cell)
    def make_hist(name, values, errs):
        if mergecells is not None:
            xbins, ybins = variable['bins'], yvariable['bins']
            hist = ROOT.TH2Poly(name, name, xbins[0], xbins[-1], ybins[0], ybins[-1])
            for k, (j, ilo, ihi) in enumerate(mergecells):
                b = hist.AddBin(xbins[ilo], ybins[j], xbins[ihi+1], ybins[j+1])
                hist.SetBinContent(b, values[k])
                hist.SetBinError(  b, errs[k])
        elif(len(values.shape)==1):
            hist = ROOT.TH1F(name, name, len(variable['bins'])-1, array('f', variable['bins']))
            for i, (value, error) in enumerate(zip(values, errs)):
                hist.SetBinContent( i+1, value)
                hist.SetBinError(   i+1, error)
        elif(len(values.shape)==2):
            hist = ROOT.TH2F(name, name,
                    len(variable['bins'])-1, array('f', variable['bins']),
                    len(yvariable['bins'])-1, array('f', yvariable['bins']))
            for i in range(values.shape[0]):
                for j in range(values.shape[1]):
                    hist.SetBinContent(   i+1, j+1, values[i,j])
                    hist.SetBinError(     i+1, j+1, errs[i,j])
        else:
            msg = 'ERROR: shape of counts array could not be converted to TH1 or TH2.'
            raise Exception(msg)
        return hist

    # meta-info (written to the main and the confidence file)
    def write_meta():
        # write variable
        varname_st        = ROOT.TNamed('variable', variable['name'])
        varname_st.Write()
        # write secondary variable
        if yvariable is not None:
            yvarname_st     = ROOT.TNamed('yvariable', yvariable['name'])
            yvarname_st.Write()
        # write normalization
        normalization_st  = ROOT.TNamed('normalization', str(args.normmode))
        normalization_st.Write()
        normsource_st     = ROOT.TNamed('normsource', str(args.normsource))
        normsource_st.Write()
        # write norm range
        if args.normmode in ['range', 'rangeperbin']:
            normrange_st    = ROOT.TVectorD(2)
            normrange_st[0] = normvariable['bins'][0]
            normrange_st[1] = normvariable['bins'][1]
            normrange_st.Write("normrange")
            normvariable_st = ROOT.TNamed('normvariable', normvariable['name'])
            normvariable_st.Write()
        # write luminosity
        lumi_st           = ROOT.TVectorD(1)
        lumi_st[0]        = totallumi
        lumi_st.Write("lumi")
        # write background mode
        bkgmode_st        = ROOT.TNamed('bkgmode', str(args.bkgmode))
        bkgmode_st.Write()
        # write tree name
        treename_st       = ROOT.TNamed('treename', str(args.treename))
        treename_st.Write()
        # write fit strategy
        fitstrategy_st    = ROOT.TNamed('fitstrategy', str(args.fitstrategy))
        fitstrategy_st.Write()
        ROOT.TNamed('fitmodelsync', str(args.fitmodelsync)).Write()
        ROOT.TNamed('lambdaveto', '{:g}'.format(args.lambdaveto)).Write()
        ROOT.TNamed('fixedshape', json.dumps({'mode': args.fixedshape if len(WEAKCELLS)>0 or args.fixedshape=='off'
                                                       else args.fixedshape+' (no weak cells)',
                                              'bkgdeg': FIXEDSHAPE_BKGDEG,
                                              'weakcells': [list(c) for c in WEAKCELLS]})).Write()
        if len(DATAREFFILES)>0: ROOT.TNamed('refera', str(simin[0]['era'])).Write()
        # write bin merging (the fine grid and the merged cells per row, for the plotter)
        binmerge_st       = ROOT.TNamed('binmerge', 'auto' if mergecells is not None else 'off')
        binmerge_st.Write()
        if mergecells is not None:
            ROOT.TNamed('mergemap', json.dumps(mergemap)).Write()
            ROOT.TNamed('basexbins', json.dumps(list(variable['bins']))).Write()
            ROOT.TNamed('baseybins', json.dumps(list(yvariable['bins']))).Write()
            ROOT.TNamed('mergecriterion', json.dumps({
                'maxrelerr': args.mergemaxrelerr, 'minneff': args.mergeminneff,
                'peakwindow': MERGE_PEAKWINDOW, 'sidewindows': MERGE_SIDEWINDOWS})).Write()

    # write histogram for integral count
    f = ROOT.TFile.Open(args.outputfile, "recreate")
    for ddict in simin + datain:
        hist = make_hist(ddict['label'], ddict['counts'], ddict['errors'])
        hist.Write(hist.GetName())
    write_meta()
    # fit diagnostics (only with a sideband variable; python json, so NaN is written as NaN)
    if len(FITRECORDS) > 0:
        # significance of the peak count (count / error), e.g. to flag cells whose simulation yield is
        # compatible with zero (data/sim ratio without a finite 95% CL interval if sig_z < 1.96)
        for r in FITRECORDS:
            if 'npeak' in r and r.get('npeak_error', 0) > 0: r['sig_z'] = r['npeak']/r['npeak_error']
        ROOT.TNamed('fitinfo', json.dumps(FITRECORDS)).Write()
    f.Close()

    if sidevariable is not None and (len((simin+datain)[-1]['counts'].shape)==2 or mergecells is not None):
        # write histogram for confidence count
        outputname = args.outputfile.split(".")
        outputname = outputname[0] + "_confidence.root"
        f2 = ROOT.TFile.Open(outputname, "recreate")
        for ddict in simin + datain:
            name  = ddict['label']
            if len(ddict['confidences'].shape)==1 and mergecells is None: name += " confidence"
            hist2 = make_hist(name, ddict['confidences'], ddict['conf_errors'])
            hist2.Write(hist2.GetName())
        write_meta()
        f2.Close()
        
    sys.stderr.write('###done###\n')

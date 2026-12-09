#!/usr/bin/env python3
"""
Quantitative comparison of the legacy and adaptive fit strategies (count_peak.py),
using the histograms.root outputs of two mcvsdata_submit.py runs with identical settings
apart from --fitstrategy.

Metrics (per variable, for every bkgsideband output present in both trees):

  M1  Era additivity closure (data only).
      For a parent period P with sub-eras e (e.g. 2024 = 2024C..I) the data are a disjoint
      union, so an additive counting method satisfies sum_e N_e(cell) == N_P(cell).
      Fits are not additive; a bias that depends on statistics (the eras are fitted with
      less statistics than P) shows up as sum_e N_e != N_P.
      NOTE: sum_e N_e and N_P come from the same events, so they are almost fully correlated.
      The ideal value is ~0 (cut-and-count gives exactly 0), NOT a unit-width pull. Reported:
        - frac  = sum_e N_e / N_P - 1                     (independent of the error estimate)
        - pullc = (sum_e N_e - N_P) / sigma_common        (sigma_common = sigma of the
          difference built from the average of the two strategies' errors, i.e. the same
          yardstick for both strategies)
        - pullo = same, in each strategy's own errors     (flatters the larger errors)
  M2  Error size: sigma_adaptive / sigma_legacy per cell, for data and simulation.
  M3  Shift between the strategies per cell, for data, simulation and data/sim:
        (X_adaptive - X_legacy) / sigma_adaptive   and   X_adaptive / X_legacy - 1.
      The two fits use the same events, so this is a shift in units of the statistical
      error, not a significance.

Run with cmsenv (uproot + PyROOT), from anywhere:
  python3 compare_fitstrategies.py [-l <legacydir>] [-a <adaptivedir>] [-o <outdir>]
      [--subdirs ks2dvars ksvars] [--vars <substr> ...]
Outputs: <outdir>/summary.md, summary.csv, overview_*.png and one folder per variable
(<subdir>/<var>/) with pooled plots and per-period maps.
"""

import os
import sys
import csv
import json
import re
import argparse
import numpy as np
import uproot
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetPaintTextFormat('.3f')
ROOT.gErrorIgnoreLevel = ROOT.kWarning

BASE = os.path.expanduser('~/public_html/K0sAnalysis/run3')

# parent period -> data sub-eras whose data are a disjoint partition of the parent's data
# (2022, 2023, run3 are not fits of merged data but several histograms side by side,
#  and 2023postBPix has a single era, so they are not additivity tests)
ERA_GROUPS = {
    '2022preEE':   ['2022preEEB', '2022preEEC', '2022preEED'],
    '2022postEE':  ['2022postEEE', '2022postEEF', '2022postEEG'],
    '2023preBPix': ['2023preBPixB', '2023preBPixC'],
    '2024':        ['2024C', '2024D', '2024E', '2024F', '2024G', '2024H', '2024I'],
    '2025':        ['2025B', '2025C', '2025D', '2025E', '2025F', '2025G'],
    '2026':        ['2026A', '2026B', '2026D'],
}
# periods for which per-cell maps are drawn (M2, M3)
MAP_PERIODS = ['2022preEE', '2022postEE', '2023preBPix', '2023postBPix', '2024', '2025', '2026']

STRATS = ('legacy', 'adaptive')
COLORS = {'legacy': ROOT.kRed + 1, 'adaptive': ROOT.kAzure + 2}
MARKERS = {'legacy': 24, 'adaptive': 20}


# ---------------------------------------------------------------- reading

class Result(object):
    """Data and simulation histograms of one histograms.root (single period only)."""
    def __init__(self, path):
        f = uproot.open(path)
        data, sim = [], []
        self.ndim = None
        for key, cls in f.classnames().items():
            if not (cls.startswith('TH1') or cls.startswith('TH2')):
                continue
            h = f[key]
            name = key.split(';')[0]
            entry = (np.asarray(h.values(), dtype=float), np.sqrt(np.asarray(h.variances(), dtype=float)))
            if name.endswith(' data'):
                data.append(entry)
            elif name.endswith(' sim.'):
                sim.append(entry)
            else:
                continue
            self.ndim = 2 if cls.startswith('TH2') else 1
            if self.ndim == 2:
                self.xedges, self.yedges = h.axis(0).edges(), h.axis(1).edges()
            else:
                self.xedges, self.yedges = h.axis().edges(), None
        if len(data) != 1 or len(sim) != 1:
            raise ValueError('{}: expected one data and one sim histogram, found {} and {}'.format(
                path, len(data), len(sim)))
        self.data, self.sim = data[0], sim[0]
        self.xtitle, self.ytitle = self._label(path, 'variable.json'), self._label(path, 'yvariable.json')
        # per-fit diagnostics (M4), only in outputs made since the fit records were added
        self.fitinfo = None
        if 'fitinfo' in f:
            self.fitinfo = json.loads(str(f['fitinfo'].member('fTitle')))
        with np.errstate(all='ignore'):
            d, ed = self.data
            s, es = self.sim
            sf = d / s
            self.sf = (sf, np.abs(sf) * np.sqrt((ed / d)**2 + (es / s)**2))


    @staticmethod
    def _label(path, name):
        jf = os.path.join(os.path.dirname(path), name)
        try:
            with open(jf) as f:
                return json.load(f).get('label', '')
        except (IOError, ValueError):
            return ''


def load(base, subdir, period, var):
    path = os.path.join(base, subdir, period, var, 'histograms.root')
    if not os.path.exists(path):
        return None
    try:
        return Result(path)
    except Exception as e:
        sys.stderr.write('WARNING: cannot read {}: {}\n'.format(path, e))
        return None


def good(*arrs):
    m = np.ones(arrs[0].shape, dtype=bool)
    for a in arrs:
        m &= np.isfinite(a)
    return m


# ---------------------------------------------------------------- metrics

def metric1(res, subdir, var):
    """Era additivity closure. Returns {strategy: dict of flat arrays} pooled over all groups,
    and per-group summary rows."""
    pooled = {s: {'frac': [], 'pullc': [], 'pullo': [], 'yield': []} for s in STRATS}
    rows = []
    maps = {}
    for parent, eras in ERA_GROUPS.items():
        R = {s: res(s, parent) for s in STRATS}
        E = {s: [res(s, e) for e in eras] for s in STRATS}
        if any(R[s] is None for s in STRATS) or any(x is None for s in STRATS for x in E[s]):
            continue
        tot, sig = {}, {}
        for s in STRATS:
            tot[s] = sum(x.data[0] for x in E[s])
            sig[s] = np.sqrt(sum(x.data[1]**2 for x in E[s]))
        # common yardstick: average of the two strategies' errors
        sigc_sum = 0.5 * (sig['legacy'] + sig['adaptive'])
        sigc_par = 0.5 * (R['legacy'].data[1] + R['adaptive'].data[1])
        yld = R['adaptive'].data[0]
        row = {'subdir': subdir, 'var': var, 'parent': parent, 'neras': len(eras)}
        for s in STRATS:
            npar, epar = R[s].data
            with np.errstate(all='ignore'):
                frac = tot[s] / npar - 1
                pullc = (tot[s] - npar) / np.sqrt(sigc_sum**2 + sigc_par**2)
                pullo = (tot[s] - npar) / np.sqrt(sig[s]**2 + epar**2)
            m = good(frac, pullc, pullo, yld) & (npar > 0)
            nbad = int(np.sum(~good(npar, tot[s]) | (npar <= 0)))
            for k, v in (('frac', frac), ('pullc', pullc), ('pullo', pullo), ('yield', yld)):
                pooled[s][k].append(v[m].ravel())
            maps[(parent, s)] = np.where(m, frac, np.nan)
            row.update({
                'ncells': int(m.sum()),
                s + '_nbad': nbad,
                s + '_medabsfrac': float(np.median(np.abs(frac[m]))) if m.any() else np.nan,
                s + '_p90absfrac': float(np.percentile(np.abs(frac[m]), 90)) if m.any() else np.nan,
                s + '_rmspullc': float(np.sqrt(np.mean(pullc[m]**2))) if m.any() else np.nan,
                s + '_rmspullo': float(np.sqrt(np.mean(pullo[m]**2))) if m.any() else np.nan,
                s + '_n3pullc': int(np.sum(np.abs(pullc[m]) > 3)),
            })
        rows.append(row)
    for s in STRATS:
        for k in pooled[s]:
            pooled[s][k] = np.concatenate(pooled[s][k]) if pooled[s][k] else np.array([])
    return pooled, rows, maps


def metric23(res, periods):
    """Error ratio (M2) and shifts (M3), pooled over all periods. Returns flat arrays and
    per-period maps."""
    out = {q: {'ratio': [], 'shift': [], 'rel': [], 'yield': []} for q in ('data', 'sim', 'sf')}
    maps = {}
    nbad = {s: 0 for s in STRATS}
    for p in periods:
        L, A = res('legacy', p), res('adaptive', p)
        if L is None or A is None:
            continue
        for s, r in (('legacy', L), ('adaptive', A)):
            nbad[s] += int(np.sum(~good(r.sf[0]) | (r.data[0] <= 0) | (r.sim[0] <= 0)))
        yld = A.data[0]
        for q in ('data', 'sim', 'sf'):
            (xl, el), (xa, ea) = getattr(L, q), getattr(A, q)
            with np.errstate(all='ignore'):
                ratio = ea / el
                shift = (xa - xl) / ea
                rel = xa / xl - 1
            m = good(ratio, shift, rel, yld) & (el > 0) & (ea > 0)
            out[q]['ratio'].append(ratio[m].ravel())
            out[q]['shift'].append(shift[m].ravel())
            out[q]['rel'].append(rel[m].ravel())
            out[q]['yield'].append(yld[m].ravel())
            maps[(p, q)] = (np.where(m, ratio, np.nan), np.where(m, shift, np.nan), np.where(m, rel, np.nan))
    for q in out:
        for k in out[q]:
            out[q][k] = np.concatenate(out[q][k]) if out[q][k] else np.array([])
    return out, maps, nbad


# ---------------------------------------------------------------- plotting

_keep = []


def _canvas(name, w=800, h=600):
    c = ROOT.TCanvas(name, name, w, h)
    c.SetLeftMargin(0.13)
    c.SetBottomMargin(0.12)
    c.SetRightMargin(0.05)
    return c


def _label(text, x=0.15, y=0.93, size=0.035):
    t = ROOT.TLatex()
    t.SetNDC()
    t.SetTextSize(size)
    t.DrawLatex(x, y, text)
    _keep.append(t)


def plot_hists(arrays, xtitle, outfile, title, xrange_=(-6, 6), nbins=48, unitgauss=False, stats=None):
    """Overlay of distributions, one per strategy (arrays: {label: (values, color, style)})."""
    c = _canvas('c')
    leg = ROOT.TLegend(0.50, 0.72, 0.94, 0.90)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.03)
    hists, ymax = [], 0
    for i, (lab, (vals, col, style)) in enumerate(arrays.items()):
        h = ROOT.TH1F('h{}'.format(i), '', nbins, *xrange_)
        h.Sumw2(False)
        for v in np.clip(vals, xrange_[0] + 1e-9, xrange_[1] - 1e-9):  # over/underflow into edge bins
            h.Fill(v)
        h.SetLineColor(col)
        h.SetLineWidth(2)
        h.SetLineStyle(style)
        hists.append(h)
        ymax = max(ymax, h.GetMaximum())
        n = len(vals)
        rms = np.sqrt(np.mean(vals**2)) if n else np.nan
        extra = stats(vals) if stats else 'RMS {:.2f}'.format(rms)
        leg.AddEntry(h, '{} (N={}, {})'.format(lab, n, extra), 'l')
    for i, h in enumerate(hists):
        h.SetMaximum(1.3 * ymax)
        h.GetXaxis().SetTitle(xtitle)
        h.GetYaxis().SetTitle('cells')
        h.Draw('hist' if i == 0 else 'hist same')
    if unitgauss and hists:
        n = max(len(v[0]) for v in arrays.values())
        g = ROOT.TF1('g', '[0]*exp(-0.5*x*x)', *xrange_)
        g.SetParameter(0, n * (xrange_[1] - xrange_[0]) / nbins / np.sqrt(2 * np.pi))
        g.SetLineColor(ROOT.kGray + 1)
        g.SetLineStyle(2)
        g.Draw('same')
        leg.AddEntry(g, 'N(0,1) reference', 'l')
        _keep.append(g)
    leg.Draw()
    _label(title)
    c.SaveAs(outfile)
    c.Close()


def plot_scatter(series, ytitle, outfile, title, yrange_=None, hline=None, logy=False,
                 xtitle='data K^{0}_{S} yield in cell (adaptive)'):
    """y vs data yield of the cell (log x), one graph per series ({label: (x, y, color, marker)})."""
    c = _canvas('c')
    c.SetLogx()
    if logy:
        c.SetLogy()
    allx = np.concatenate([s[0] for s in series.values()] + [np.array([])])
    ally = np.concatenate([s[1] for s in series.values()] + [np.array([])])
    if allx.size == 0:
        c.Close()
        return
    xlo, xhi = max(allx[allx > 0].min() / 2, 1e-1) if np.any(allx > 0) else 1, allx.max() * 2
    if yrange_ is None:
        lo, hi = np.percentile(ally, [1, 99])
        pad = 0.2 * (hi - lo) if hi > lo else 1
        yrange_ = (lo - pad, hi + pad)
    frame = c.DrawFrame(xlo, yrange_[0], xhi, yrange_[1])
    frame.GetXaxis().SetTitle(xtitle)
    frame.GetYaxis().SetTitle(ytitle)
    leg = ROOT.TLegend(0.70, 0.78, 0.94, 0.90)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    if hline is not None:
        ln = ROOT.TLine(xlo, hline, xhi, hline)
        ln.SetLineStyle(2)
        ln.SetLineColor(ROOT.kGray + 1)
        ln.Draw()
        _keep.append(ln)
    for lab, (x, y, col, mk) in series.items():
        if x.size == 0:
            continue
        y = np.clip(y, yrange_[0], yrange_[1])  # show out-of-range points on the frame edge
        g = ROOT.TGraph(len(x), np.asarray(x, dtype='d'), np.asarray(y, dtype='d'))
        g.SetMarkerStyle(mk)
        g.SetMarkerColor(col)
        g.SetMarkerSize(0.8)
        g.Draw('P same')
        leg.AddEntry(g, lab, 'p')
        _keep.append(g)
    leg.Draw()
    _label(title)
    c.SaveAs(outfile)
    c.Close()


def _edge_labels(edges):
    return ['[{:g},{:g}]'.format(round(edges[i], 3), round(edges[i + 1], 3)) for i in range(len(edges) - 1)]


def plot_profile(series, ref, outfile, title, ytitle, yrange_):
    """1D variables: per-bin values vs the main variable ({label: (values, color, marker)})."""
    os.makedirs(os.path.dirname(outfile), exist_ok=True)
    c = _canvas('c', 1000, 600)
    edges = np.asarray(ref.xedges, dtype='d')
    frame = c.DrawFrame(edges[0], yrange_[0], edges[-1], yrange_[1])
    frame.GetXaxis().SetTitle(ref.xtitle or 'main variable')
    frame.GetYaxis().SetTitle(ytitle)
    ln = ROOT.TLine(edges[0], 0, edges[-1], 0)
    ln.SetLineStyle(2)
    ln.SetLineColor(ROOT.kGray + 1)
    ln.Draw()
    leg = ROOT.TLegend(0.70, 0.78, 0.94, 0.90)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.035)
    centres = 0.5 * (edges[1:] + edges[:-1])
    for lab, (vals, col, mk) in series.items():
        vals = np.asarray(vals, dtype='d').ravel()
        m = np.isfinite(vals)
        if not m.any():
            continue
        y = np.clip(vals[m], yrange_[0], yrange_[1])
        g = ROOT.TGraph(int(m.sum()), np.ascontiguousarray(centres[m]), np.ascontiguousarray(y))
        g.SetMarkerStyle(mk)
        g.SetMarkerColor(col)
        g.SetLineColor(col)
        g.Draw('PL same')
        leg.AddEntry(g, lab, 'p')
        _keep.append(g)
    leg.Draw()
    _keep.append(ln)
    _label(title, x=0.13, y=0.95)
    c.SaveAs(outfile)
    c.Close()


def plot_map(values, ref, outfile, title, ztitle, zrange_, palette=ROOT.kLightTemperature, texts=None):
    """Per-cell map on bin-index axes (handles irregular binning). values: (nx, ny).
    texts: optional (nx, ny) array of strings drawn in the cells instead of the values.
    1D variables are drawn with plot_profile instead."""
    if ref.ndim == 1:
        plot_profile({'': (values, ROOT.kBlack, 20)}, ref, outfile, title, ztitle, zrange_)
        return
    xl = _edge_labels(ref.xedges)
    nx = len(xl)
    if ref.ndim == 2:
        yl = _edge_labels(ref.yedges)
        ny = len(yl)
    else:
        yl, ny = [''], 1
        values = values.reshape(nx, 1)
    os.makedirs(os.path.dirname(outfile), exist_ok=True)
    ROOT.gStyle.SetPalette(palette)
    c = _canvas('c', 1000, 600)
    c.SetRightMargin(0.15)
    c.SetBottomMargin(0.16)
    h = ROOT.TH2F('m', '', nx, 0, nx, ny, 0, ny)
    for i in range(nx):
        h.GetXaxis().SetBinLabel(i + 1, xl[i])
        for j in range(ny):
            v = values[i, j]
            if np.isfinite(v):
                h.SetBinContent(i + 1, j + 1, np.clip(v, zrange_[0] + 1e-9, zrange_[1] - 1e-9))
            else:
                h.SetBinContent(i + 1, j + 1, -1e9)  # drawn white (below the z range)
    for j in range(ny):
        h.GetYaxis().SetBinLabel(j + 1, yl[j])
    h.SetMinimum(zrange_[0])
    h.SetMaximum(zrange_[1])
    h.GetZaxis().SetTitle(ztitle)
    h.GetXaxis().SetTitle(ref.xtitle or 'main variable')
    h.GetXaxis().SetTitleOffset(1.6)
    h.GetYaxis().SetTitle(ref.ytitle or 'y variable')
    h.GetXaxis().LabelsOption('v' if nx > 8 else 'h')
    h.Draw('colz')
    # values as text (unclipped)
    t = ROOT.TLatex()
    t.SetTextAlign(22)
    t.SetTextSize(0.025 if nx * ny < 60 else 0.016)
    for i in range(nx):
        for j in range(ny):
            v = values[i, j]
            if texts is not None:
                t.DrawLatex(i + 0.5, j + 0.5, texts[i, j] or 'n/a')
            else:
                t.DrawLatex(i + 0.5, j + 0.5, '{:.2f}'.format(v) if np.isfinite(v) else 'n/a')
    _label(title, x=0.13, y=0.95)
    c.SaveAs(outfile)
    c.Close()


# ---------------------------------------------------------------- driver

# ---------------------------------------------------------------- M4: fit health

# N_eff regimes of the fitted mass histogram (the legacy model-choice thresholds)
REGIMES = [('neff<=1000', 0, 1000), ('1000<neff<=20000', 1000, 20000), ('neff>20000', 20000, np.inf)]
DATASETS = [('data', 1), ('sim', 0)]


def collect_fitinfo(res, periods):
    """Main-variable fit records of every single period, per strategy (None if absent)."""
    out = {}
    for s in STRATS:
        recs, missing = [], 0
        for p in periods:
            r = res(s, p)
            if r is None:
                continue
            if r.fitinfo is None:
                missing += 1
                continue
            for rec in r.fitinfo:
                if rec.get('kind') == 'main':
                    rec = dict(rec)
                    rec['period'] = p
                    recs.append(rec)
        out[s] = recs if recs else None
    return out


def fit_arrays(recs):
    """Columns of a list of fit records as numpy arrays (missing values: NaN / -1)."""
    def col(key, default=np.nan):
        return np.array([r.get(key, default) if r.get(key, default) is not None else default for r in recs],
                        dtype=float)
    a = {k: col(k) for k in ('neff', 'npeak', 'npeak_error', 'sig_prob', 'sig_chi2', 'sig_ndf',
                             'sig_sigma1', 'sig_sigma2', 'sig_mean')}
    for k in ('isdata', 'sig_migrad', 'sig_hesse', 'sig_covstatus', 'sig_bkgdeg', 'sig_sigma_atlimit',
              'sig_mean_atlimit', 'sig_amp_zero', 'full_integral_fallback', 'signal_error_fallback',
              'ix_lo', 'iy'):
        a[k] = col(k, -1)
    a['fit'] = np.array([r.get('method') == 'fit' for r in recs])
    a['cutcount'] = np.array([r.get('method') == 'cutcount' for r in recs])
    a['double'] = np.array([r.get('sig_model') == 'double' for r in recs])
    a['selfallback'] = np.array([r.get('selection') == 'fallback' for r in recs])
    a['period'] = np.array([r.get('period', '') for r in recs])
    with np.errstate(all='ignore'):
        a['chi2ndf'] = a['sig_chi2'] / a['sig_ndf']
    return a


def health_rows(arrs, label):
    """Fit-health table rows (per strategy, data/sim and N_eff regime)."""
    rows = []
    for s in STRATS:
        a = arrs.get(s)
        if a is None:
            continue
        for dname, dval in DATASETS:
            for rname, lo, hi in [('all', -np.inf, np.inf)] + REGIMES:
                m = (a['isdata'] == dval) & (a['neff'] > lo) & (a['neff'] <= hi)
                n = int(m.sum())
                if n == 0:
                    continue
                f = m & a['fit']
                nf = max(int(f.sum()), 1)
                p = a['sig_prob'][f]
                p = p[np.isfinite(p)]

                def pct(mask, base=f, nbase=nf):
                    return 100. * np.sum(mask & base) / nbase
                rows.append({
                    'set': label, 'strategy': s, 'dataset': dname, 'regime': rname, 'nfits': n,
                    'pct_cutcount': 100. * np.sum(m & a['cutcount']) / n,
                    'pct_migrad_ok': pct(a['sig_migrad'] == 0),
                    'pct_hesse_ok': pct(a['sig_hesse'] == 0),
                    'pct_cov_accurate': pct(a['sig_covstatus'] == 3),
                    'pct_cov_forced': pct(a['sig_covstatus'] == 2),
                    'pct_double': pct(a['double']),
                    'pct_pol2': pct(a['sig_bkgdeg'] == 2),
                    'pct_sigma_atlimit': pct(a['sig_sigma_atlimit'] == 1),
                    'pct_mean_atlimit': pct(a['sig_mean_atlimit'] == 1),
                    'pct_amp_zero': pct(a['sig_amp_zero'] == 1),
                    'pct_fullint_fallback': pct(a['full_integral_fallback'] == 1),
                    'pct_sigerr_fallback': pct(a['signal_error_fallback'] == 1),
                    'pct_selection_fallback': pct(a['selfallback']),
                    'med_prob': float(np.median(p)) if p.size else np.nan,
                    'pct_prob_lt_0p01': 100. * np.mean(p < 0.01) if p.size else np.nan,
                })
    return rows


def plot_fractions(series, ytitle, outfile, title, nbins=12):
    """Fraction of fits with a property in log bins of N_eff ({label: (neff, flag, color, style)})."""
    c = _canvas('c')
    c.SetLogx()
    alln = np.concatenate([v[0] for v in series.values()] + [np.array([])])
    alln = alln[alln > 0]
    if alln.size == 0:
        c.Close()
        return
    edges = np.logspace(np.log10(alln.min()), np.log10(alln.max() * 1.0001), nbins + 1)
    frame = c.DrawFrame(edges[0] / 1.5, 0, edges[-1] * 1.5, 1.25)
    frame.GetXaxis().SetTitle('N_{eff} of the fitted mass histogram')
    frame.GetYaxis().SetTitle(ytitle)
    leg = ROOT.TLegend(0.15, 0.77, 0.70, 0.90)
    leg.SetNColumns(2)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.03)
    for thr in (1000, 20000):
        if edges[0] < thr < edges[-1]:
            ln = ROOT.TLine(thr, 0, thr, 1.0)
            ln.SetLineStyle(3)
            ln.SetLineColor(ROOT.kGray + 1)
            ln.Draw()
            _keep.append(ln)
    for lab, (neff, flag, col, style) in series.items():
        idx = np.digitize(neff, edges) - 1
        xs, ys = [], []
        for b in range(nbins):
            m = idx == b
            if m.sum() >= 3:
                xs.append(np.sqrt(edges[b] * edges[b + 1]))
                ys.append(float(np.mean(flag[m])))
        if not xs:
            continue
        g = ROOT.TGraph(len(xs), np.array(xs, dtype='d'), np.array(ys, dtype='d'))
        g.SetLineColor(col)
        g.SetMarkerColor(col)
        g.SetLineStyle(style)
        g.SetLineWidth(2)
        g.SetMarkerStyle(20 if style == 1 else 24)
        g.Draw('LP same')
        leg.AddEntry(g, lab, 'lp')
        _keep.append(g)
    leg.Draw()
    _label(title)
    c.SaveAs(outfile)
    c.Close()


def fitcode(rec):
    """Short code of one fit for the maps: S/D (single/double Gaussian) + background degree,
    then flags: * covariance not accurate, L mean or sigma at a limit, Z an amplitude at 0,
    F fallback (full integral, signal-error or adaptive selection fallback); C = cut-and-count."""
    if rec.get('method') == 'cutcount':
        return 'C'
    code = ('D' if rec.get('sig_model') == 'double' else 'S') + str(rec.get('sig_bkgdeg', '?'))
    if rec.get('sig_covstatus') != 3:
        code += '*'
    if rec.get('sig_mean_atlimit') == 1 or rec.get('sig_sigma_atlimit') == 1:
        code += 'L'
    if rec.get('sig_amp_zero') == 1:
        code += 'Z'
    if (rec.get('full_integral_fallback') == 1 or rec.get('signal_error_fallback') == 1
            or rec.get('selection') == 'fallback'):
        code += 'F'
    return code


def fit_map(ref, recs, isdata):
    """(log10 p-value, code) arrays per cell of one period, from its fit records."""
    nx = len(ref.xedges) - 1
    ny = len(ref.yedges) - 1 if ref.ndim == 2 else 1
    vals = np.full((nx, ny), np.nan)
    texts = np.full((nx, ny), '', dtype=object)
    for rec in recs:
        if rec.get('isdata') != isdata or rec.get('ix_lo') != rec.get('ix_hi'):
            continue
        i, j = rec['ix_lo'], rec['iy']
        if i >= nx or j >= ny:
            continue
        p = rec.get('sig_prob')
        if rec.get('method') == 'fit' and p is not None and np.isfinite(p):
            vals[i, j] = np.log10(max(p, 1e-10))
        texts[i, j] = fitcode(rec)
    return vals, texts


def concat_arrays(alist):
    """Concatenate fit_arrays outputs (list of {strategy: arrays})."""
    out = {}
    for s in STRATS:
        parts = [a[s] for a in alist if a is not None and a.get(s) is not None]
        if parts:
            out[s] = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    return out


def m4_pooled_plots(A, outdir, prefix, tag):
    """M4 plots pooled over cells (and periods, variables): A = {strategy: fit_arrays}."""
    for dname, dval in DATASETS:
        for rname, lo, hi in [('all', -np.inf, np.inf)] + REGIMES:
            arrays = {}
            for s in STRATS:
                a = A[s]
                m = (a['isdata'] == dval) & a['fit'] & (a['neff'] > lo) & (a['neff'] <= hi) & np.isfinite(a['sig_prob'])
                arrays[s] = (a['sig_prob'][m], COLORS[s], 1)
            if all(v[0].size == 0 for v in arrays.values()):
                continue
            plot_hists(arrays, '#chi^{2} p-value of the signal+background fit',
                       os.path.join(outdir, prefix + 'm4_prob_{}_{}.png'.format(dname, regime_tag(rname))),
                       'M4 fit p-values, {} {}: {}'.format(dname, rname, tag), xrange_=(0, 1), nbins=20,
                       stats=lambda v: 'p<0.01: {:.0f}%'.format(100. * np.mean(v < 0.01)) if len(v) else 'n/a')
        plot_scatter({s: (A[s]['neff'][(A[s]['isdata'] == dval) & A[s]['fit']],
                          A[s]['chi2ndf'][(A[s]['isdata'] == dval) & A[s]['fit']], COLORS[s], MARKERS[s]) for s in STRATS},
                     '#chi^{2}/ndf', os.path.join(outdir, prefix + 'm4_chi2ndf_vs_neff_{}.png'.format(dname)),
                     'M4 #chi^{{2}}/ndf, {}: {}'.format(dname, tag), yrange_=(0.1, 30), hline=1, logy=True,
                     xtitle='N_{eff} of the fitted mass histogram')
        plot_scatter({s: (A[s]['neff'][(A[s]['isdata'] == dval) & A[s]['fit']],
                          1000. * A[s]['sig_sigma1'][(A[s]['isdata'] == dval) & A[s]['fit']], COLORS[s], MARKERS[s]) for s in STRATS},
                     'fitted core #sigma (MeV)', os.path.join(outdir, prefix + 'm4_sigma_vs_neff_{}.png'.format(dname)),
                     'M4 fitted peak width, {}: {}'.format(dname, tag), yrange_=(0, 16), hline=2.,
                     xtitle='N_{eff} of the fitted mass histogram')
    # model choice and health against N_eff (data and simulation together: it depends on the histogram only)
    fitted = {s: A[s]['fit'] for s in STRATS}
    plot_fractions({'{} double Gauss'.format(s): (A[s]['neff'][fitted[s]], A[s]['double'][fitted[s]], COLORS[s], 1) for s in STRATS}
                   | {'{} pol2'.format(s): (A[s]['neff'][fitted[s]], (A[s]['sig_bkgdeg'] == 2)[fitted[s]], COLORS[s], 2) for s in STRATS},
                   'fraction of fits', os.path.join(outdir, prefix + 'm4_modelchoice_vs_neff.png'), 'M4 model choice: ' + tag)
    plot_fractions({'{} cov. accurate'.format(s): (A[s]['neff'][fitted[s]], (A[s]['sig_covstatus'] == 3)[fitted[s]], COLORS[s], 1) for s in STRATS}
                   | {'{} p < 0.01'.format(s): (A[s]['neff'][fitted[s]], (A[s]['sig_prob'] < 0.01)[fitted[s]], COLORS[s], 2) for s in STRATS},
                   'fraction of fits', os.path.join(outdir, prefix + 'm4_health_vs_neff.png'), 'M4 fit health: ' + tag)


def regime_tag(rname):
    return rname.replace('<=', 'le').replace('<', 'lt').replace('>', 'gt')


def metric4_plots(res, fi, outdir, tag, var):
    """M4 plots of one variable (fi = collect_fitinfo output with both strategies present)."""
    A = {s: fit_arrays(fi[s]) for s in STRATS}
    m4_pooled_plots(A, outdir, '', tag)
    # per-period maps (2D) / profiles (1D) of the fit p-value, with the model and flag codes
    for p in MAP_PERIODS:
        ref = res('adaptive', p)
        if ref is None:
            continue
        for dname, dval in DATASETS:
            maps = {}
            for s in STRATS:
                r = res(s, p)
                if r is None or r.fitinfo is None:
                    continue
                maps[s] = fit_map(ref, [x for x in r.fitinfo if x.get('kind') == 'main'], dval)
            if len(maps) < 2:
                continue
            if ref.ndim == 1:
                plot_profile({s: (maps[s][0][:, 0], COLORS[s], MARKERS[s]) for s in STRATS}, ref,
                             os.path.join(outdir, 'maps', 'm4_logprob_{}_{}.png'.format(dname, p)),
                             'M4 log_{{10}} p-value, {} {}: {}'.format(dname, p, var), 'log_{10} p-value', (-10.5, 0.5))
                continue
            for s in STRATS:
                plot_map(maps[s][0], ref, os.path.join(outdir, 'maps', 'm4_fitmap_{}_{}_{}.png'.format(dname, p, s)),
                         'M4 fits {} {} {}: {}'.format(s, dname, p, var), 'log_{10} p-value', (-4, 0),
                         palette=ROOT.kBird, texts=maps[s][1])
    return A


def fmt(x, f='{:.2f}'):
    return f.format(x) if isinstance(x, (int, float)) and np.isfinite(x) else '–'


def stat_frac(v):
    return 'med|.| {:.2%}'.format(np.median(np.abs(v))) if len(v) else 'n/a'


def analyse_var(args, subdir, var, outdir):
    cache = {}

    def res(strategy, period):
        key = (strategy, period)
        if key not in cache:
            base = args.legacy if strategy == 'legacy' else args.adaptive
            cache[key] = load(base, subdir, period, var)
        return cache[key]

    os.makedirs(outdir, exist_ok=True)
    tag = '{}/{}'.format(subdir, var)

    # M1
    m1, rows, m1maps = metric1(res, subdir, var)
    if m1['legacy']['frac'].size:
        plot_hists({'legacy': (m1['legacy']['pullc'], COLORS['legacy'], 1),
                    'adaptive': (m1['adaptive']['pullc'], COLORS['adaptive'], 1)},
                   '(#Sigma_{eras} N - N_{period}) / #sigma_{common}',
                   os.path.join(outdir, 'm1_additivity_pull_common.png'),
                   'M1 era additivity (data), common #sigma: ' + tag)
        plot_hists({'legacy': (m1['legacy']['pullo'], COLORS['legacy'], 1),
                    'adaptive': (m1['adaptive']['pullo'], COLORS['adaptive'], 1)},
                   '(#Sigma_{eras} N - N_{period}) / #sigma_{own}',
                   os.path.join(outdir, 'm1_additivity_pull_own.png'),
                   'M1 era additivity (data), own #sigma: ' + tag)
        plot_scatter({s: (m1[s]['yield'], m1[s]['frac'], COLORS[s], MARKERS[s]) for s in STRATS},
                     '#Sigma_{eras} N / N_{period} - 1',
                     os.path.join(outdir, 'm1_additivity_frac_vs_yield.png'),
                     'M1 era additivity (data): ' + tag, yrange_=(-0.5, 0.5), hline=0)
        for parent in ERA_GROUPS:
            ref = res('adaptive', parent)
            if (parent, 'legacy') not in m1maps or ref is None:
                continue
            if ref.ndim == 1:
                plot_profile({s: (m1maps[(parent, s)], COLORS[s], MARKERS[s]) for s in STRATS}, ref,
                             os.path.join(outdir, 'maps', 'm1_frac_{}.png'.format(parent)),
                             'M1 #Sigma_{{eras}}/N - 1, {}: {}'.format(parent, var),
                             '#Sigma_{eras} N / N_{period} - 1', (-0.2, 0.2))
                continue
            for s in STRATS:
                plot_map(m1maps[(parent, s)], ref,
                         os.path.join(outdir, 'maps', 'm1_frac_{}_{}.png'.format(parent, s)),
                         'M1 #Sigma_{{eras}}/N - 1, {} {}: {}'.format(s, parent, var),
                         '#Sigma_{eras} N / N_{period} - 1', (-0.2, 0.2))

    # M2, M3 over every period that exists in both trees
    periods = sorted(set(os.listdir(os.path.join(args.adaptive, subdir))) &
                     set(os.listdir(os.path.join(args.legacy, subdir))))
    periods = [p for p in periods if os.path.isdir(os.path.join(args.adaptive, subdir, p))]
    single = [p for p in periods if p not in ('2022', '2023', 'run3')]  # multi-histogram files
    m23, m23maps, nbad = metric23(res, single)
    if m23['data']['ratio'].size:
        plot_scatter({'data': (m23['data']['yield'], m23['data']['ratio'], ROOT.kBlack, 20),
                      'simulation': (m23['sim']['yield'], m23['sim']['ratio'], ROOT.kOrange + 7, 24)},
                     '#sigma_{adaptive} / #sigma_{legacy}',
                     os.path.join(outdir, 'm2_errorratio_vs_yield.png'),
                     'M2 error ratio, all periods: ' + tag, yrange_=(0.3, 10), hline=1, logy=True)
        for q, lab in (('data', 'data'), ('sim', 'simulation'), ('sf', 'data/sim')):
            plot_scatter({lab: (m23[q]['yield'], m23[q]['shift'], ROOT.kBlack, 20)},
                         '(X_{adaptive} - X_{legacy}) / #sigma_{adaptive}',
                         os.path.join(outdir, 'm3_shift_{}_vs_yield.png'.format(q)),
                         'M3 shift of {}, all periods: {}'.format(lab, tag), yrange_=(-6, 6), hline=0)
        plot_hists({'data': (m23['data']['shift'], ROOT.kBlack, 1),
                    'simulation': (m23['sim']['shift'], ROOT.kOrange + 7, 1),
                    'data/sim': (m23['sf']['shift'], ROOT.kAzure + 2, 2)},
                   '(X_{adaptive} - X_{legacy}) / #sigma_{adaptive}',
                   os.path.join(outdir, 'm3_shift_hist.png'), 'M3 shifts, all periods: ' + tag)
        for p in MAP_PERIODS:
            ref = res('adaptive', p)
            if ref is None or (p, 'data') not in m23maps:
                continue
            plot_map(m23maps[(p, 'data')][0], ref, os.path.join(outdir, 'maps', 'm2_errratio_data_{}.png'.format(p)),
                     'M2 #sigma_{{adaptive}}/#sigma_{{legacy}} data, {}: {}'.format(p, var),
                     '#sigma_{adaptive} / #sigma_{legacy}', (0, 3), palette=ROOT.kBird)
            plot_map(m23maps[(p, 'sim')][0], ref, os.path.join(outdir, 'maps', 'm2_errratio_sim_{}.png'.format(p)),
                     'M2 #sigma_{{adaptive}}/#sigma_{{legacy}} sim, {}: {}'.format(p, var),
                     '#sigma_{adaptive} / #sigma_{legacy}', (0, 3), palette=ROOT.kBird)
            for q in ('data', 'sim', 'sf'):
                plot_map(m23maps[(p, q)][1], ref, os.path.join(outdir, 'maps', 'm3_shift_{}_{}.png'.format(q, p)),
                         'M3 (X_{{A}}-X_{{L}})/#sigma_{{A}} {}, {}: {}'.format(q, p, var),
                         'shift / #sigma_{adaptive}', (-3, 3))
                plot_map(m23maps[(p, q)][2], ref, os.path.join(outdir, 'maps', 'm3_rel_{}_{}.png'.format(q, p)),
                         'M3 X_{{A}}/X_{{L}} - 1 {}, {}: {}'.format(q, p, var),
                         'X_{adaptive} / X_{legacy} - 1', (-0.2, 0.2))

    # M4: fit health from the per-fit records (outputs made with fit records only)
    fi = collect_fitinfo(res, single)
    A = None
    if all(fi[s] is not None for s in STRATS):
        A = metric4_plots(res, fi, outdir, tag, var)

    def med(a):
        return float(np.median(a)) if a.size else np.nan

    def rms(a):
        return float(np.sqrt(np.mean(a**2))) if a.size else np.nan

    summary = {'subdir': subdir, 'var': var, 'parent': 'ALL',
               'ncells': int(m1['adaptive']['frac'].size),
               'm2_med_errratio_data': med(m23['data']['ratio']),
               'm2_med_errratio_sim': med(m23['sim']['ratio']),
               'm3_rms_shift_data': rms(m23['data']['shift']),
               'm3_rms_shift_sim': rms(m23['sim']['shift']),
               'm3_rms_shift_sf': rms(m23['sf']['shift']),
               'm3_med_absrel_sf': med(np.abs(m23['sf']['rel']))}
    for s in STRATS:
        summary[s + '_medabsfrac'] = med(np.abs(m1[s]['frac']))
        summary[s + '_p90absfrac'] = float(np.percentile(np.abs(m1[s]['frac']), 90)) if m1[s]['frac'].size else np.nan
        summary[s + '_rmspullc'] = rms(m1[s]['pullc'])
        summary[s + '_rmspullo'] = rms(m1[s]['pullo'])
        summary[s + '_n3pullc'] = int(np.sum(np.abs(m1[s]['pullc']) > 3))
        summary[s + '_nbad'] = nbad[s]
        # M4 per variable: data fits, all N_eff
        if A is not None:
            a = A[s]
            f = (a['isdata'] == 1) & a['fit']
            p = a['sig_prob'][f]
            p = p[np.isfinite(p)]
            summary[s + '_m4_nfits'] = int(f.sum())
            summary[s + '_m4_medprob'] = med(p)
            summary[s + '_m4_pct_p001'] = 100. * np.mean(p < 0.01) if p.size else np.nan
            summary[s + '_m4_pct_covok'] = 100. * np.mean(a['sig_covstatus'][f] == 3) if f.any() else np.nan
            summary[s + '_m4_pct_limit'] = (100. * np.mean((a['sig_sigma_atlimit'][f] == 1) | (a['sig_mean_atlimit'][f] == 1))
                                            if f.any() else np.nan)
    return summary, rows, m1, m23, A


# Reading guide written into summary.md ({groups} and {maps} are filled in, {{ }} are literal braces)
GUIDE = """
## What is compared

Two output trees of `mcvsdata_submit.py`, made with identical settings apart from `--fitstrategy
legacy` / `--fitstrategy adaptive` (see `fitting/count_peak.py`). Only `bkgsideband` outputs are
used: with `bkgdefault` no mass fit is done, so both strategies give identical histograms.

Every number below is per **cell**: one bin of a 1D variable, or one (main variable, y variable)
bin of a 2D variable, in one data-taking period. The data value of a cell is the fitted K0S
yield, the simulation value is the fitted and normalized simulation yield, and "data/sim" (SF) is
their ratio with the statistical errors of both added in quadrature. As in the analysis, the
uncertainty of the normalization factor itself is not included.

Data have no truth, so the comparison is built on consistency checks.

### M1: era additivity (data only)

A period is the disjoint union of its eras:
{groups}

A method that just counts (cut-and-count) is additive: in every cell, Σ_eras N_era = N_period
exactly. A fit is not additive in general. If its bias depends on the statistics of the fitted
histogram, the era fits (fewer events per cell) are biased differently from the period fit
(more events), and Σ_eras N_era ≠ N_period. A failure of M1 therefore points to a
statistics-dependent bias. A fixed model choice from N_eff thresholds produces exactly that: legacy
fits a single Gaussian below 20000 effective entries and a double Gaussian above, and a single
Gaussian undercounts a peak with tails by ~5–10% (`ADAPTIVE_STRATEGY_SUMMARY.md`, section 5). The
typical legacy signature is then a one-sided *negative* frac (the eras get a single Gaussian, the
period a double one) in cells whose yield lies between the two regimes.

Quantities:
- **frac** = Σ_eras N / N_period − 1. It does not depend on the error estimate: the main number.
- **pull_c** = (Σ_eras N − N_period) / σ_common, with σ_common = √(σ_Σ² + σ_P²) built from the
  *average* of the two strategies' errors in that cell, so both strategies are measured with the
  same yardstick.
- **pull_o**: the same with each strategy's own errors. Shown for completeness only: it flatters
  the strategy with the larger errors (adaptive, see M2).

Caveats:
- Σ_eras N and N_period are fitted on the *same events*, so they are almost fully correlated. The
  ideal is pull ≈ 0 (a narrow spike), **not** a unit-width Gaussian. An RMS of ~1 already means
  that the non-additivity is as large as the statistical error of the cell.
- M1 does not test whether the errors have the right size (coverage); that needs toys.
- A bias that is the same fraction of the yield at all statistics passes M1.
- 2022, 2023 and run3 are not fits of merged data (their files hold one histogram per
  sub-period), and 2023postBPix has a single era, so they are not part of M1.

### M2: error size

σ_adaptive / σ_legacy per cell, for data and for simulation, over all single periods (every era,
year and `combined` period present in both trees). Values > 1 mean that adaptive quotes the larger
statistical error. Adaptive propagates the covariance of the model it selects (often pol2 and/or a
double Gaussian), while legacy often uses a model with fewer free parameters, so larger adaptive
errors are expected and not a problem by themselves.

Read M1 together with M2: a better **frac** is a better accuracy; a better pull alone could come
from larger errors.

### M3: shift between the strategies

Per cell and per quantity X ∈ {{data, simulation, data/sim}}:
- **shift** = (X_adaptive − X_legacy) / σ_adaptive: the change in units of the adaptive
  statistical error;
- **rel** = X_adaptive / X_legacy − 1: the relative change.

Both strategies fit the same events, so the shift is not a significance: the statistical
fluctuation is common to both. Only the method differs, so |shift| ≳ 1 means that the choice of
method changes the result by as much as its full statistical error. Expect small shifts in
high-statistics cells (both fits describe the peak well) and larger ones at low and intermediate
statistics.

For data/sim, a change of the normalization factor (a fit of the normalization region, per y row
with `normrangeperbin`) moves every cell of the histogram (or row) coherently, while its
uncertainty is not part of σ. The SF shifts in units of σ are therefore inflated, most of all for
`normrangeperbin`. Use **rel** for the SF.

### M4: fit health

M1–M3 compare the *results*; M4 looks *inside* every mass fit, to show why the results differ and
which cells of a result rest on a poor fit. Since 2026-12-09, `mcvsdata_fill.py` stores one record
per mass fit in `histograms.root` (json TNamed `fitinfo`, see `_fit_record` in
`fitting/count_peak.py`); the counts are unchanged by it. M4 is only shown for outputs that have
these records, for both strategies. Only the fits of the main variable are used (not the extra fit
of the normalization region), for every single period.

Per fit, for the signal+background fit that gives the count:
- **model**: single or double Gaussian, and the background degree (pol1/pol2). Legacy chooses it
  from N_eff (pol1 up to 1000, pol2 above; single Gaussian up to 20000, double above), adaptive from
  the F-test among the converged candidates.
- **convergence**: MIGRAD and HESSE status, and the covariance-matrix status (3 = accurate,
  2 = forced positive-definite: the matrix was not positive-definite and was modified, so the
  quoted errors of that fit are unreliable).
- **χ² p-value**: the probability of a χ² at least as large if the model described the peak. For
  fits that describe the data, the p-values are uniform between 0 and 1. A pile-up near 0 means
  that the model does not describe the mass distribution (typically a single Gaussian on a peak
  with tails), and then its count is biased.
- **parameters at a limit**: Gaussian mean at the edge of its allowed range (0.45–0.53 GeV for
  K0S) or a width at its lower (half a bin, 2 MeV for K0S) or upper (30 MeV) limit. A fit with a
  parameter at a limit has not found a free minimum: typically a narrow peak put on one upward
  fluctuation, or a wide Gaussian absorbing background. An amplitude at 0 ("ampl. 0") means one
  Gaussian component vanished.
- **fallbacks**: cut-and-count (N_eff ≤ 50, both strategies), full-integral count (the fitted
  background is unphysical, < −5 somewhere in the window), signal-error fallback (the covariance
  matrix gives no valid error on the signal integral), and for adaptive the selection fallback
  (no candidate converged with an accurate covariance).

Results are split in the three N_eff regimes of legacy (≤ 1000, 1000–20000, > 20000), where its
model is fixed: that is where the strategies are expected to differ.

Caveats:
- A good fit is not an unbiased count (M1 and toys measure the bias); M4 explains and flags.
- Simulation histograms are weighted (pileup), so their χ² is only approximately χ²-distributed;
  rely on the data.
- Adaptive picks the best of up to four models, so its p-values are slightly optimistic compared
  to a fixed model.
- At very high statistics no simple model is exact, so p-values near 0 for both strategies there
  are a limitation of the peak model, not of the strategy.

## Output layout

```
summary.md, summary.csv                 this file; the csv has the same numbers (one row per
                                        variable with parent=ALL, then one per variable and M1 period)
overview_<subdir>_m1_frac.png           M1 frac, all variables of <subdir> pooled
overview_<subdir>_m1_pull_common.png    M1 pull_c, all variables of <subdir> pooled
<subdir>/<variable>/                    per variable (output folder name of mcvsdata_submit.py)
    m1_additivity_pull_common.png
    m1_additivity_pull_own.png
    m1_additivity_frac_vs_yield.png
    m2_errorratio_vs_yield.png
    m3_shift_{{data,sim,sf}}_vs_yield.png
    m3_shift_hist.png
    m4_prob_<data|sim>_<regime>.png     M4 (only with fit records)
    m4_chi2ndf_vs_neff_<data|sim>.png
    m4_sigma_vs_neff_<data|sim>.png
    m4_modelchoice_vs_neff.png
    m4_health_vs_neff.png
    maps/                               per-period maps (2D variables) or profiles (1D variables)
overview_<subdir>_m4_*.png              the M4 plots, all variables of <subdir> pooled
m4_fithealth.csv                        the M4 fit-health table
```

The data fits do not depend on the normalization mode, so M1 and the data parts of M2/M3 are
identical for, e.g., `..._normrange_...` and `..._normrangeperbin_...` of the same variable and
binning. The overview plots count each data set once.

## How to read the plots

In all plots legacy is red (open markers) and adaptive blue (filled markers). Values outside the
plotted range are put on the edge of the frame or in the edge bins of a histogram, so they stay
visible.

**overview_<subdir>_m1_frac.png** (start here). Histogram of frac over all cells of all variables
and M1 periods. x: Σ_eras N / N_period − 1 (range ±0.3); the legend gives the number of cells and
the median |frac|. Ideal: a spike at 0. Look at the width and at the tails: a tail on one side is a
bias that depends on statistics.

**overview_<subdir>_m1_pull_common.png**. The same cells in units of σ_common (range ±6); the
legend gives the RMS. Ideal: a narrow spike at 0 (see the M1 caveats: not a unit Gaussian).
Entries in the edge bins are cells where the summed eras miss the period by more than 6σ.

**m1_additivity_pull_common.png**, **m1_additivity_pull_own.png**. The same as the overview, for
one variable, in the common σ and in each strategy's own σ.

**m1_additivity_frac_vs_yield.png**. One point per cell and M1 period: frac (y, ±0.5) against the
adaptive data yield of the period in that cell (x, log). Shows *where* a strategy stops adding up.
Expect both near 0 at high yield and more scatter at low yield. A coherent band away from 0 at
intermediate yield is the model-switching bias described under M1.

**maps/m1_frac_<period>_<strategy>.png** (2D variables). frac per cell for one period: main variable
on x, y variable on y. Bins are drawn with equal size and labelled with their edges. The colour
scale is ±0.2 and saturates beyond; the number in the cell is the unclipped value; white with
"n/a" means no valid value (zero or non-finite yield). Compare the legacy and adaptive maps of the
same period: the cells where legacy deviates are where the 2D data/sim maps of the two strategies
should be expected to differ.

**maps/m1_frac_<period>.png** (1D variables). frac per bin against the variable, both strategies on
one plot (±0.2).

**m2_errorratio_vs_yield.png**. σ_adaptive/σ_legacy (y, log, 0.3–10) per cell of every single
period, for data (black) and simulation (orange), against the adaptive *data* yield of the cell
(x; also for the simulation points, so that data and simulation of a cell share one x). A ratio of
exactly 1 at very low yield is expected where both strategies use the same cut-and-count fallback
(N_eff ≤ 50).

**maps/m2_errratio_{{data,sim}}_<period>.png**. The same ratio per cell (colour 0–3), for the periods
{maps}.

**m3_shift_{{data,sim,sf}}_vs_yield.png**. shift (y, ±6) per cell of every single period against the
data yield: at which statistics the two strategies give different answers.

**m3_shift_hist.png**. Histograms of the shift for data (black), simulation (orange) and data/sim
(blue, dashed), with their RMS.

**maps/m3_shift_{{data,sim,sf}}_<period>.png**, **maps/m3_rel_{{data,sim,sf}}_<period>.png**. shift
(colour ±3) and rel (colour ±0.2) per cell for one period: where the result changes between legacy
and adaptive. Read them with the M1 maps of the same period:
- a cell that moves in M3 *and* where legacy fails M1 is one where legacy is biased and adaptive
  corrects it;
- a cell that moves in M3 while both strategies pass M1 is a difference that M1 cannot decide.

### M4 plots

The overview versions (`overview_<subdir>_m4_*.png`) pool all variables of a subdir (each data set
once); the per-variable versions pool the periods of that variable.

**m4_prob_<data|sim>_<regime>.png** (start with `overview_<subdir>_m4_prob_data_all.png`). Histogram
of the χ² p-values of the fits, legacy (red) and adaptive (blue), for all fits or one N_eff regime
(`neffle1000`, `1000ltneffle20000`, `neffgt20000`). The legend gives the share with p < 0.01.
Ideal: flat. A spike in the first bin means that the model does not describe the peak. Compare the
regimes: legacy is expected to fail most where it is stuck with a single Gaussian at high
statistics (1000–20000) and in the lowest bin of the > 20000 regime.

**m4_chi2ndf_vs_neff_<data|sim>.png**. χ²/ndf (y, log, 0.1–30) per fit against the N_eff of the fitted
histogram (x, log). Ideal: scattered around 1 (gray line) at all N_eff. A rise with N_eff shows where
a model stops being good enough: with more statistics, a small mismatch of the peak shape gives a
large χ².

**m4_sigma_vs_neff_<data|sim>.png**. Fitted core width σ (MeV, the narrower Gaussian for a double
Gaussian) against N_eff. Gray line: the lower limit for the K0S binning (2 MeV). Points on the line
are fits pinned at the limit. The real K0S resolution changes smoothly (with Δ2D and pT), so outliers
are suspicious fits.

**m4_modelchoice_vs_neff.png**. Fraction of fits using a double Gaussian (solid) and a pol2
background (dashed) in log bins of N_eff, for legacy (red) and adaptive (blue); data and simulation
together. Gray dotted lines: the legacy thresholds 1000 and 20000. Legacy is a step function by
construction; adaptive shows how much complexity the data actually need at a given N_eff.

**m4_health_vs_neff.png**. Fraction of fits with an accurate covariance matrix (solid) and with
p < 0.01 (dashed) in log bins of N_eff. Ideal: solid at 1, dashed near 0.01.

**maps/m4_fitmap_<data|sim>_<period>_<strategy>.png** (2D variables). One cell per fit: colour =
log10 of the χ² p-value (−4 to 0; dark = bad fit, saturates at −4), text = fit code:
- `S`/`D` single/double Gaussian, followed by the background degree (`S1` = single Gaussian + pol1);
- `*` covariance not accurate (forced positive-definite or worse);
- `L` mean or width at a limit; `Z` a Gaussian amplitude at 0;
- `F` a fallback (full-integral count, signal-error fallback or adaptive selection fallback);
- `C` cut-and-count (no fit; no colour).
Compare legacy and adaptive maps of the same period, and with the M1 and M3 maps: a cell where
legacy shows `*`, `L` or a dark colour while adaptive does not is where adaptive's result is the
more trustworthy one.

**maps/m4_logprob_<data|sim>_<period>.png** (1D variables). log10 of the p-value per bin against the
variable, both strategies.

## Table columns

| column | meaning |
|---|---|
| cells | (cell, M1 period) pairs with a valid value for both strategies |
| med\\|frac\\| L/A | median of \\|Σ_eras N / N_period − 1\\| (M1), legacy / adaptive |
| p90\\|frac\\| L/A | 90th percentile of the same: the tail, where the strategies differ most |
| RMS pull_c L/A | RMS of the M1 pull in the common σ (ideal ≈ 0) |
| n>3 L/A | cells with \\|pull_c\\| > 3 |
| σA/σL data/sim | median σ_adaptive/σ_legacy (M2) |
| M3 shift data/SF | RMS of (X_A − X_L)/σ_A over all cells of all single periods |
| med\\|ΔSF\\| | median \\|SF_A/SF_L − 1\\| |
| bad L/A | cells (all single periods) whose data, simulation or data/sim value is zero, negative or non-finite. This includes genuinely empty bins as well as failed fits, so compare the two columns rather than reading the absolute number. |
| eras (per-period table) | number of eras summed |

M4 tables: `fits` = number of fits (cells × periods; for the health table including cut-and-count),
`cut&count %` of all fits; every other percentage is of the fitted cells. `cov. accurate/forced` =
covariance status 3 / 2; `full-int. fb`, `σ-err. fb`, `sel. fb` = the fallbacks listed under M4;
`median p`, `p<0.01 %` = χ² p-values; `at limit` (per-variable table) = mean or width at a limit.
"""


def overview_text(summaries, pooled_stats):
    """Short automatic summary of the numbers of this run, for the top of summary.md."""
    out = ['## Overview of this run\n']
    for subdir, st in pooled_stats.items():
        L, A = st['legacy'], st['adaptive']
        out.append('- **{}**, all sideband variables pooled (each data set once): median |frac| '
                   '{:.2%} (legacy) vs {:.2%} (adaptive), 90th percentile {:.2%} vs {:.2%}, '
                   'RMS pull_c {:.2f} vs {:.2f}, cells with |pull_c| > 3: {}/{} vs {}/{}.'.format(
                       subdir, L['medabsfrac'], A['medabsfrac'], L['p90absfrac'], A['p90absfrac'],
                       L['rmspullc'], A['rmspullc'], L['n3'], L['n'], A['n3'], A['n']))
    # the data (hence M1) do not depend on the normalization mode: list each data set once
    worse = sorted({'{}/{}'.format(s['subdir'], re.sub(r'_norm[a-z]+_', '_norm*_', s['var']))
                    for s in summaries
                    if np.isfinite(s['adaptive_rmspullc']) and np.isfinite(s['legacy_rmspullc'])
                    and (s['adaptive_rmspullc'] > s['legacy_rmspullc']
                         or s['adaptive_p90absfrac'] > s['legacy_p90absfrac'])})
    if worse:
        out.append('- Variables where adaptive is *worse* in RMS pull_c or in the 90th percentile of '
                   '|frac| (check these before generalizing): '
                   + ', '.join('`{}`'.format(w) for w in worse) + '.')
    return '\n'.join(out) + '\n'


def m4_overview_text(health):
    """Headline numbers of M4 (data fits, all N_eff, per subdir) for the top of summary.md."""
    if not health:
        return ('- **M4 (fit health)**: not available, the outputs contain no fit records (`fitinfo`). '
                'They are written by `mcvsdata_fill.py` since 2026-12-09; rerun the fills of both strategies.\n')
    out = []
    for subdir in sorted({r['set'] for r in health}):
        sel = {r['strategy']: r for r in health if r['set'] == subdir and r['dataset'] == 'data' and r['regime'] == 'all'}
        if not all(s in sel for s in STRATS):
            continue
        L, A = sel['legacy'], sel['adaptive']
        out.append('- **M4 {}**, data fits: χ² p < 0.01 in {:.0f}% (legacy) vs {:.0f}% (adaptive), accurate '
                   'covariance in {:.0f}% vs {:.0f}%, mean or σ at a limit in {:.0f}%/{:.0f}% vs {:.0f}%/{:.0f}% '
                   '(see [M4 fit health](#m4-fit-health-tables) for the split per N_eff regime).'.format(
                       subdir, L['pct_prob_lt_0p01'], A['pct_prob_lt_0p01'], L['pct_cov_accurate'], A['pct_cov_accurate'],
                       L['pct_mean_atlimit'], L['pct_sigma_atlimit'], A['pct_mean_atlimit'], A['pct_sigma_atlimit']))
    return '\n'.join(out) + '\n'


def m4_tables(health, summaries):
    """M4 tables for summary.md: fit health per subdir/strategy/dataset/regime, and per variable."""
    if not health:
        return ''
    cols = [('nfits', 'fits', '{:d}'), ('pct_cutcount', 'cut&count %', '{:.1f}'),
            ('pct_migrad_ok', 'MIGRAD ok %', '{:.1f}'), ('pct_hesse_ok', 'HESSE ok %', '{:.1f}'),
            ('pct_cov_accurate', 'cov. accurate %', '{:.1f}'), ('pct_cov_forced', 'cov. forced %', '{:.1f}'),
            ('pct_double', 'double G %', '{:.1f}'), ('pct_pol2', 'pol2 %', '{:.1f}'),
            ('pct_mean_atlimit', 'mean at limit %', '{:.1f}'), ('pct_sigma_atlimit', 'σ at limit %', '{:.1f}'),
            ('pct_amp_zero', 'ampl. 0 %', '{:.1f}'), ('pct_fullint_fallback', 'full-int. fb %', '{:.1f}'),
            ('pct_sigerr_fallback', 'σ-err. fb %', '{:.1f}'), ('pct_selection_fallback', 'sel. fb %', '{:.1f}'),
            ('med_prob', 'median p', '{:.3f}'), ('pct_prob_lt_0p01', 'p<0.01 %', '{:.1f}')]
    out = ['\n## M4 fit health tables\n',
           'All main-variable fits of all single periods, pooled over the variables of each subdir (each data set '
           'once). Percentages of the fitted cells (not counting cut-and-count) unless stated otherwise; see '
           '[M4 plots](#m4-plots) for the definitions. Also in `m4_fithealth.csv`.\n']
    for subdir in sorted({r['set'] for r in health}):
        out.append('\n### {}\n'.format(subdir))
        out.append('| strategy | dataset | N_eff | ' + ' | '.join(c[1] for c in cols) + ' |')
        out.append('|' + '---|' * (len(cols) + 3))
        for r in health:
            if r['set'] != subdir:
                continue
            vals = [fmt(r[k], f) if k != 'nfits' else str(r[k]) for k, _, f in cols]
            out.append('| {} | {} | {} | {} |'.format(r['strategy'], r['dataset'], r['regime'], ' | '.join(vals)))
    out.append('\n### M4 per variable (data fits)\n')
    out.append('| variable | fits L | fits A | median p L | median p A | p<0.01 % L | p<0.01 % A '
               '| cov. accurate % L | cov. accurate % A | at limit % L | at limit % A |')
    out.append('|' + '---|' * 11)
    seen = set()
    for s in summaries:
        if 'legacy_m4_nfits' not in s:
            continue
        key = '{}/{}'.format(s['subdir'], re.sub(r'_norm[a-z]+_', '_norm*_', s['var']))
        if key in seen:
            continue
        seen.add(key)
        out.append('| `{}` | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |'.format(
            key, s['legacy_m4_nfits'], s['adaptive_m4_nfits'],
            fmt(s['legacy_m4_medprob'], '{:.3f}'), fmt(s['adaptive_m4_medprob'], '{:.3f}'),
            fmt(s['legacy_m4_pct_p001'], '{:.1f}'), fmt(s['adaptive_m4_pct_p001'], '{:.1f}'),
            fmt(s['legacy_m4_pct_covok'], '{:.1f}'), fmt(s['adaptive_m4_pct_covok'], '{:.1f}'),
            fmt(s['legacy_m4_pct_limit'], '{:.1f}'), fmt(s['adaptive_m4_pct_limit'], '{:.1f}')))
    return '\n'.join(out) + '\n'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('-l', '--legacy', default=os.path.join(BASE, 'legacyFit'))
    p.add_argument('-a', '--adaptive', default=os.path.join(BASE, 'adaptiveFit'))
    p.add_argument('-o', '--outdir', default=os.path.join(BASE, 'fitStrategyComparison'))
    p.add_argument('--subdirs', nargs='+', default=['ks2dvars', 'ksvars'],
                   help='variable-config subfolders to compare (lavars: only outputs made after the'
                        ' 2026-12-07 Lambda fit fix are meaningful)')
    p.add_argument('--vars', nargs='+', default=None,
                   help='only variables (output folder names) containing one of these substrings')
    args = p.parse_args()

    summaries, rows = [], []
    pooled = {}  # per subdir: pooled M1/M3 arrays over all variables, deduplicated on the data
    for subdir in args.subdirs:
        ref = os.path.join(args.adaptive, subdir, '2024')
        if not os.path.isdir(ref) or not os.path.isdir(os.path.join(args.legacy, subdir)):
            sys.stderr.write('WARNING: {} missing in one of the trees, skipped\n'.format(subdir))
            continue
        allvars = sorted(v for v in os.listdir(ref) if '_bkgsideband_' in v
                         and os.path.exists(os.path.join(args.legacy, subdir, '2024', v)))
        if args.vars:
            allvars = [v for v in allvars if any(s in v for s in args.vars)]
        seen_data = set()
        pooled[subdir] = {s: {'pullc': [], 'frac': []} for s in STRATS}
        pooled[subdir]['sfshift'] = []
        pooled[subdir]['m4'] = []
        for var in allvars:
            print('{}/{}'.format(subdir, var))
            summary, r, m1, m23, A = analyse_var(args, subdir, var, os.path.join(args.outdir, subdir, var))
            summaries.append(summary)
            rows += r
            # the fits do not depend on the normalization mode: pool each data set once
            datakey = var.split('_norm')[0] + '_' + var.split('_')[-1]
            if datakey not in seen_data:
                seen_data.add(datakey)
                for s in STRATS:
                    pooled[subdir][s]['pullc'].append(m1[s]['pullc'])
                    pooled[subdir][s]['frac'].append(m1[s]['frac'])
                if A is not None:
                    pooled[subdir]['m4'].append(A)
            if m23['sf']['shift'].size:
                pooled[subdir]['sfshift'].append(m23['sf']['shift'])

    os.makedirs(args.outdir, exist_ok=True)
    # overview plots per subdir
    pooled_stats = {}
    health = []
    for subdir, d in pooled.items():
        cat = {s: np.concatenate(d[s]['pullc']) if d[s]['pullc'] else np.array([]) for s in STRATS}
        catf = {s: np.concatenate(d[s]['frac']) if d[s]['frac'] else np.array([]) for s in STRATS}
        if cat['legacy'].size:
            pooled_stats[subdir] = {st: {'n': int(cat[st].size),
                                         'rmspullc': float(np.sqrt(np.mean(cat[st]**2))),
                                         'n3': int(np.sum(np.abs(cat[st]) > 3)),
                                         'medabsfrac': float(np.median(np.abs(catf[st]))),
                                         'p90absfrac': float(np.percentile(np.abs(catf[st]), 90))}
                                    for st in STRATS}
            plot_hists({s: (cat[s], COLORS[s], 1) for s in STRATS},
                       '(#Sigma_{eras} N - N_{period}) / #sigma_{common}',
                       os.path.join(args.outdir, 'overview_{}_m1_pull_common.png'.format(subdir)),
                       'M1 era additivity, all {} sideband variables'.format(subdir))
            plot_hists({s: (catf[s], COLORS[s], 1) for s in STRATS},
                       '#Sigma_{eras} N / N_{period} - 1',
                       os.path.join(args.outdir, 'overview_{}_m1_frac.png'.format(subdir)),
                       'M1 era additivity, all {} sideband variables'.format(subdir),
                       xrange_=(-0.3, 0.3), nbins=60, stats=stat_frac)
        # M4 pooled over all variables (each data set once)
        if d['m4']:
            A = concat_arrays(d['m4'])
            if all(s in A for s in STRATS):
                m4_pooled_plots(A, args.outdir, 'overview_{}_'.format(subdir),
                                'all {} sideband variables'.format(subdir))
                health += health_rows(A, subdir)

    # M4 fit-health table
    if health:
        hkeys = list(health[0].keys())
        with open(os.path.join(args.outdir, 'm4_fithealth.csv'), 'w') as f:
            w = csv.DictWriter(f, fieldnames=hkeys)
            w.writeheader()
            for r in health:
                w.writerow(r)

    # tables
    keys = ['subdir', 'var', 'parent', 'ncells',
            'legacy_medabsfrac', 'adaptive_medabsfrac', 'legacy_p90absfrac', 'adaptive_p90absfrac', 'legacy_rmspullc', 'adaptive_rmspullc',
            'legacy_rmspullo', 'adaptive_rmspullo', 'legacy_n3pullc', 'adaptive_n3pullc',
            'legacy_nbad', 'adaptive_nbad', 'm2_med_errratio_data', 'm2_med_errratio_sim',
            'm3_rms_shift_data', 'm3_rms_shift_sim', 'm3_rms_shift_sf', 'm3_med_absrel_sf', 'neras']
    keys += ['{}_m4_{}'.format(s, k) for k in ('nfits', 'medprob', 'pct_p001', 'pct_covok', 'pct_limit') for s in STRATS]
    with open(os.path.join(args.outdir, 'summary.csv'), 'w') as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore')
        w.writeheader()
        for r in summaries + rows:
            w.writerow(r)

    with open(os.path.join(args.outdir, 'summary.md'), 'w') as f:
        f.write('# Legacy vs adaptive fit strategy\n\n')
        f.write('legacy: `{}`  \nadaptive: `{}`\n\n'.format(args.legacy, args.adaptive))
        f.write(overview_text(summaries, pooled_stats))
        f.write(m4_overview_text(health))
        f.write(GUIDE.format(groups='\n'.join('  - `{}` = {}'.format(k, ' + '.join(v)) for k, v in ERA_GROUPS.items()),
                             maps=', '.join(MAP_PERIODS)))
        f.write(m4_tables(health, summaries))
        f.write('\n## Results per variable\n\nColumns: see [Table columns](#table-columns). L = legacy, A = adaptive.\n\n')
        f.write('| variable | cells | med\\|frac\\| L | med\\|frac\\| A | p90\\|frac\\| L | p90\\|frac\\| A | RMS pull_c L | RMS pull_c A '
                '| n>3 L | n>3 A | σA/σL data | σA/σL sim | M3 shift data | M3 shift SF | med\\|ΔSF\\| | bad L | bad A |\n')
        f.write('|' + '---|' * 17 + '\n')
        for s in summaries:
            f.write('| {}/{} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |\n'.format(
                s['subdir'], s['var'], s['ncells'],
                fmt(s['legacy_medabsfrac'], '{:.2%}'), fmt(s['adaptive_medabsfrac'], '{:.2%}'),
                fmt(s['legacy_p90absfrac'], '{:.2%}'), fmt(s['adaptive_p90absfrac'], '{:.2%}'),
                fmt(s['legacy_rmspullc']), fmt(s['adaptive_rmspullc']),
                s['legacy_n3pullc'], s['adaptive_n3pullc'],
                fmt(s['m2_med_errratio_data']), fmt(s['m2_med_errratio_sim']),
                fmt(s['m3_rms_shift_data']), fmt(s['m3_rms_shift_sf']), fmt(s['m3_med_absrel_sf'], '{:.2%}'),
                s['legacy_nbad'], s['adaptive_nbad']))
        f.write('\n## M1 per period\n\n| variable | period | eras | cells | med\\|frac\\| L | med\\|frac\\| A '
                '| p90\\|frac\\| L | p90\\|frac\\| A | RMS pull_c L | RMS pull_c A | n>3 L | n>3 A |\n' + '|' + '---|' * 12 + '\n')
        for r in rows:
            f.write('| {}/{} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |\n'.format(
                r['subdir'], r['var'], r['parent'], r['neras'], r['ncells'],
                fmt(r['legacy_medabsfrac'], '{:.2%}'), fmt(r['adaptive_medabsfrac'], '{:.2%}'),
                fmt(r['legacy_p90absfrac'], '{:.2%}'), fmt(r['adaptive_p90absfrac'], '{:.2%}'),
                fmt(r['legacy_rmspullc']), fmt(r['adaptive_rmspullc']),
                r['legacy_n3pullc'], r['adaptive_n3pullc']))
    print('Written to {}'.format(args.outdir))


if __name__ == '__main__':
    main()

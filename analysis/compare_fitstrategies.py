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


def plot_scatter(series, ytitle, outfile, title, yrange_=None, hline=None, logy=False):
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
    frame.GetXaxis().SetTitle('data K^{0}_{S} yield in cell (adaptive)')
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


def plot_map(values, ref, outfile, title, ztitle, zrange_, palette=ROOT.kLightTemperature):
    """Per-cell map on bin-index axes (handles irregular binning). values: (nx, ny).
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
            t.DrawLatex(i + 0.5, j + 0.5, '{:.2f}'.format(v) if np.isfinite(v) else 'n/a')
    _label(title, x=0.13, y=0.95)
    c.SaveAs(outfile)
    c.Close()


# ---------------------------------------------------------------- driver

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
    return summary, rows, m1, m23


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
        for var in allvars:
            print('{}/{}'.format(subdir, var))
            summary, r, m1, m23 = analyse_var(args, subdir, var, os.path.join(args.outdir, subdir, var))
            summaries.append(summary)
            rows += r
            # the data fits do not depend on the normalization mode: pool each data set once
            datakey = var.split('_norm')[0] + '_' + var.split('_')[-1]
            if datakey not in seen_data:
                seen_data.add(datakey)
                for s in STRATS:
                    pooled[subdir][s]['pullc'].append(m1[s]['pullc'])
                    pooled[subdir][s]['frac'].append(m1[s]['frac'])
            if m23['sf']['shift'].size:
                pooled[subdir]['sfshift'].append(m23['sf']['shift'])

    os.makedirs(args.outdir, exist_ok=True)
    # overview plots per subdir
    for subdir, d in pooled.items():
        cat = {s: np.concatenate(d[s]['pullc']) if d[s]['pullc'] else np.array([]) for s in STRATS}
        catf = {s: np.concatenate(d[s]['frac']) if d[s]['frac'] else np.array([]) for s in STRATS}
        if cat['legacy'].size:
            plot_hists({s: (cat[s], COLORS[s], 1) for s in STRATS},
                       '(#Sigma_{eras} N - N_{period}) / #sigma_{common}',
                       os.path.join(args.outdir, 'overview_{}_m1_pull_common.png'.format(subdir)),
                       'M1 era additivity, all {} sideband variables'.format(subdir))
            plot_hists({s: (catf[s], COLORS[s], 1) for s in STRATS},
                       '#Sigma_{eras} N / N_{period} - 1',
                       os.path.join(args.outdir, 'overview_{}_m1_frac.png'.format(subdir)),
                       'M1 era additivity, all {} sideband variables'.format(subdir),
                       xrange_=(-0.3, 0.3), nbins=60, stats=stat_frac)

    # tables
    keys = ['subdir', 'var', 'parent', 'ncells',
            'legacy_medabsfrac', 'adaptive_medabsfrac', 'legacy_p90absfrac', 'adaptive_p90absfrac', 'legacy_rmspullc', 'adaptive_rmspullc',
            'legacy_rmspullo', 'adaptive_rmspullo', 'legacy_n3pullc', 'adaptive_n3pullc',
            'legacy_nbad', 'adaptive_nbad', 'm2_med_errratio_data', 'm2_med_errratio_sim',
            'm3_rms_shift_data', 'm3_rms_shift_sim', 'm3_rms_shift_sf', 'm3_med_absrel_sf', 'neras']
    with open(os.path.join(args.outdir, 'summary.csv'), 'w') as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction='ignore')
        w.writeheader()
        for r in summaries + rows:
            w.writerow(r)

    with open(os.path.join(args.outdir, 'summary.md'), 'w') as f:
        f.write('# Legacy vs adaptive fit strategy\n\n')
        f.write('legacy: `{}`  \nadaptive: `{}`\n\n'.format(args.legacy, args.adaptive))
        f.write('**M1** era additivity of the data yields, pooled over the periods {}. '
                '|frac| = |Σ eras / period − 1| (median and 90th percentile); pull_c = (Σ eras − period)/σ in a common σ '
                '(average of both strategies\' errors), RMS; n>3 = cells with |pull_c| > 3. '
                'Σ eras and the period use the same events, so the ideal is 0, not a unit-width pull. '
                '**M2** median σ_adaptive/σ_legacy per cell. **M3** RMS of (X_adaptive − X_legacy)/σ_adaptive '
                'and median |X_A/X_L − 1| per cell, all periods. bad = cells with a non-finite or '
                'non-positive data, simulation or data/sim value.\n\n'.format(', '.join(ERA_GROUPS)))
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

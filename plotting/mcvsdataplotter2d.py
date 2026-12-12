###################################
# Making sim vs. data plots in 2D #
###################################

import os
import sys
import json
import argparse
import ROOT
import numpy as np
from array import array
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__),'..')))
import plotting.plottools as pt
import tools.histtools as ht
from mcvsdataplotter import loadobjects

# -----------------------------------------------------------------------------------------
# Plot the 2D scalefactors for Data/MC:
#   binmode:        - 'default', 'category' or 'equal'.
#   outrootfile:    - name of the root file to which the histogram corresponding to the figure 
#                     will be written (if None, no output root file is created, only the figure).
# -----------------------------------------------------------------------------------------
def plotmcvsdata2d( mchistlist, datahistlist, outfile,
                    xaxtitle=None, yaxtitle=None, title=None,
                    xaxtitleoffset=None, yaxtitleoffset=None,
                    axtitlesize=None, titlesize=None,
                    p1topmargin=None, p1bottommargin=None,
                    p1leftmargin=None, p1rightmargin=None,
                    drawbox=None, lumistr='', extracmstext='',
                    writebincontents=True,
                    binmode='default',
                    outrootfile=None,
                    extrainfos=None, infoleft=None, infotop=None ):
    # -------------------------------------------------------------------------------------
    # Create canvas and set parameters
    # -------------------------------------------------------------------------------------
    pt.setTDRstyle()
    ROOT.gROOT.SetBatch(ROOT.kTRUE)
    c1                                              = ROOT.TCanvas("c1","c1")
    c1.SetCanvasSize(1200,600)
    pad1                                            = ROOT.TPad("pad1","",0.,0.,1.,1.)
    pad1.Draw()
    titlefont                                       = 4
    if titlesize        is None: titlesize          = 25
    labelfont           = 4;     labelsize          = 25
    axtitlefont                                     = 4
    if axtitlesize      is None: axtitlesize        = 25
    infofont            = 4;     infosize            = 20
    legendfont          = 4;     legendsize         = 20
    if p1bottommargin   is None: p1bottommargin     = 0.15
    if p1topmargin      is None: p1topmargin        = 1.
    if p1leftmargin     is None: p1leftmargin       = 0.1
    if p1rightmargin    is None: p1rightmargin      = 0.15
    if xaxtitleoffset   is None: xaxtitleoffset     = 1.2
    if yaxtitleoffset   is None: yaxtitleoffset     = 1.2
    # extra info box parameters
    if infoleft         is None: infoleft           = p1leftmargin+0.05
    if infotop          is None: infotop            = 1-p1topmargin-0.1

    # -------------------------------------------------------------------------------------
    # Get bins and related properties
    # -------------------------------------------------------------------------------------
    nxbins  = mchistlist[0].GetNbinsX()
    xbins   = mchistlist[0].GetXaxis().GetXbins()
    nybins  = mchistlist[0].GetNbinsY()
    ybins   = mchistlist[0].GetYaxis().GetXbins()

    # -------------------------------------------------------------------------------------
    # Create pad and containers summed histograms
    # -------------------------------------------------------------------------------------
    pad1.cd()
    pad1.SetBottomMargin(p1bottommargin)
    pad1.SetLeftMargin(p1leftmargin)
    pad1.SetTopMargin(p1topmargin)
    pad1.SetRightMargin(p1rightmargin)
    pad1.SetTicks(1,1)
    mchistsum = mchistlist[0].Clone()
    mchistsum.Reset()
    mchistsum.SetStats(False)

    # -------------------------------------------------------------------------------------
    # Add MC histograms
    # -------------------------------------------------------------------------------------
    for i,hist in enumerate(mchistlist):
        mchistsum.Add(hist)

    # -------------------------------------------------------------------------------------
    # Add data histograms
    # -------------------------------------------------------------------------------------
    if(len(datahistlist)>0):
        hist0 = datahistlist[0]
        for i,hist in enumerate(datahistlist[1:]):
            hist0.Add(hist)
    else:
        hist0 = mchistlist[0].Clone()
        hist0.Reset()
    hist0.SetStats(False)
    hist0.SetTitle("")

    # -------------------------------------------------------------------------------------
    # create ratio histogram and get arrays of values and errors
    #   note:   - default error calculation of Divide is simple relative quadratic addition.
    #               this can be modified in the manual calculation below if required.
    # -------------------------------------------------------------------------------------
    histratio = hist0.Clone()
    histratio.SetName('histratio')
    histratio.SetTitle('data to simulation ratio')
    histratio.Divide(mchistsum)
    
    vals    = []
    ers     = []
    for i in range(nxbins):
        vals.append([])
        ers.append([])
        for j in range(nybins):
            # OPTION 1: Take default Divide behaviour
            vals[i].append(histratio.GetBinContent(i+1,j+1))
            ers[i].append(histratio.GetBinError(i+1,j+1))
            
            # OPTION 2: Modify default Divide behaviour
            ndata   = hist0.GetBinContent(i+1,j+1)
            nmc     = mchistsum.GetBinContent(i+1,j+1)
            edata   = hist0.GetBinError(i+1,j+1)
            emc     = mchistsum.GetBinError(i+1,j+1)
            
            if ndata==0 or nmc==0:  
                val = 0
                error = 0 # TODO fix this!!
            else: 
                val = ndata/nmc
                error   = val*np.sqrt((edata/ndata)**2+(emc/nmc)**2)
            
            # printouts for testing
            print('bin {}/{}:'.format(i+1,j+1))
            print('histratio bincontent: {}'.format(histratio.GetBinContent(i+1,j+1)))
            print('histratio binerror: {}'.format(histratio.GetBinError(i+1,j+1)))
            print('manual ratio: {}'.format(val))
            print('manual error: {}'.format(error))


    # -------------------------------------------------------------------------------------
    # Write the output root file if requested:
    #   (do this before further transformations to the ratio histogram for plotting)
    # -------------------------------------------------------------------------------------
    if outrootfile is not None:
        f = ROOT.TFile.Open(outrootfile,'recreate')
        histratio.Write()
        f.Close()

    # -------------------------------------------------------------------------------------
    # Optional: redefine histogram as category histogram
    # -------------------------------------------------------------------------------------
    if binmode=='category':
        xbinsnew    = array('f',range(len(xbins)))
        ybinsnew    = array('f',range(len(ybins)))
        histnew     = ROOT.TH2F("histnew",histratio.GetTitle(),nxbins,xbinsnew,nybins,ybinsnew)
        histnew.SetStats(False)
        xlabelsnew  = []
        ylabelsnew  = []
        for i in range(nxbins):
            xlabelsnew.append('[{0:.1f},{1:.1f}]'.format(xbins[i],xbins[i+1]))
        for i in range(nybins):
            ylabelsnew.append('[{0:.1f},{1:.1f}]'.format(ybins[i],ybins[i+1]))
        for i in range(nxbins):
            for j in range(nybins):
                histnew.Fill(xlabelsnew[i],ylabelsnew[j],vals[i][j])
        if drawbox is not None:
            drawboxnew = [0,0,0,0]
            for i in range(nxbins):
                bincenter = (xbins[i]+xbins[i+1])/2.
                if bincenter>drawbox[0]: 
                    drawboxnew[0] = xbinsnew[i]
                    break
            for j in range(i+1,nxbins):
                bincenter = (xbins[j]+xbins[j+1])/2.
                if bincenter>drawbox[2]:
                    drawboxnew[2] = xbinsnew[j]
                    break
                elif j==nxbins-1: 
                    drawboxnew[2] = xbinsnew[j+1]
                    break
            for i in range(nybins):
                bincenter = (ybins[i]+ybins[i+1])/2.
                if bincenter>drawbox[1]:
                    drawboxnew[1] = ybinsnew[i]
                    break
            for j in range(i+1,nybins):
                bincenter = (ybins[j]+ybins[j+1])/2.
                if bincenter>drawbox[3]:
                    drawboxnew[3] = ybinsnew[j]
                    break
                elif j==nybins-1: 
                    drawboxnew[3] = ybinsnew[j+1]
                    break
            drawbox = drawboxnew
        xbins       = xbinsnew
        ybins       = ybinsnew
        histratio   = histnew

    if binmode=='equal':
        origxax = histratio.GetXaxis()
        origyax = histratio.GetYaxis()
        histratio,xbins,ybins = ht.make_equal_width_2d(histratio)
        if drawbox is not None:
            drawbox[0] = ht.transform_to_equal_width(drawbox[0],origxax)
            drawbox[2] = ht.transform_to_equal_width(drawbox[2],origxax)
            drawbox[1] = ht.transform_to_equal_width(drawbox[1],origyax)
            drawbox[3] = ht.transform_to_equal_width(drawbox[3],origyax)

    # -------------------------------------------------------------------------------------
    # Get min and max
    # -------------------------------------------------------------------------------------
    xlow    = mchistlist[0].GetXaxis().GetXmin()
    xhigh   = mchistlist[0].GetXaxis().GetXmax()
    ylow    = histratio.GetYaxis().GetXmin()
    yhigh   = histratio.GetYaxis().GetXmax()

    # -------------------------------------------------------------------------------------
    # Plotting and layout
    # -------------------------------------------------------------------------------------
    # X-axis layout
    xax = histratio.GetXaxis()
    xax.SetLabelFont(10*labelfont+3)
    xax.SetLabelSize(labelsize)
    if xaxtitle is not None:
        xax.SetTitle(xaxtitle)
        xax.SetTitleFont(10*axtitlefont+3)
        xax.SetTitleSize(axtitlesize)
        xax.SetTitleOffset(xaxtitleoffset)
    # Y-axis layout
    yax = histratio.GetYaxis()
    yax.SetLabelFont(10*labelfont+3)
    yax.SetLabelSize(labelsize)
    if yaxtitle is not None:
        yax.SetTitle(yaxtitle)
        yax.SetTitleFont(10*axtitlefont+3)
        yax.SetTitleSize(axtitlesize)
        yax.SetTitleOffset(yaxtitleoffset)
    # Z-axis layour
    histratio.SetMinimum(0.8)
    histratio.SetMaximum(1.2)
    ROOT.gStyle.SetPalette(ROOT.kBird)
    zax = histratio.GetZaxis()
    zax.SetLabelFont(10*labelfont+3)
    zax.SetLabelSize(labelsize)
    histratio.Draw("COLZ")

    # -------------------------------------------------------------------------------------
    # Draw normalization range if needed
    # -------------------------------------------------------------------------------------
    if drawbox is not None:
        b1 = ROOT.TBox(max(drawbox[0],xlow),max(drawbox[1],ylow),
                        min(drawbox[2],xhigh),min(drawbox[3],yhigh))
        b1.SetLineStyle(0)
        b1.SetLineWidth(3)
        b1.SetLineColor(ROOT.kRed)
        b1.SetFillStyle(0)
        #b1.SetFillStyle(3017)
        #b1.SetFillColorAlpha(ROOT.kRed,0.35)
        b1.Draw()

    # -------------------------------------------------------------------------------------
    # Write title
    # -------------------------------------------------------------------------------------
    if title is not None:
        ttitle = ROOT.TLatex()        
        ttitle.SetTextFont(10*titlefont+3)
        ttitle.SetTextSize(titlesize)
        ttitle.DrawLatexNDC(p1leftmargin,1-p1topmargin+0.02,title)

    # Write values and errors
    if writebincontents:
        tvals = ROOT.TLatex()        
        tvals.SetTextFont(10*infofont+3)
        tvals.SetTextSize(infosize)
        tvals.SetTextAlign(22)
        for i in range(nxbins):
            xcenter = (xbins[i+1]+xbins[i])/2.
            for j in range(nybins):
                ycenter = (ybins[j+1]+ybins[j])/2.
                valstr  = '{0:.2f}'.format(vals[i][j])
                erstr   = '{0:.2f}'.format(ers[i][j])
                tvals.DrawLatex(xcenter,ycenter,'#splitline{'+valstr+'}{'+r'#pm'+erstr+'}')

    # Write extra info
    if extrainfos is not None:
        tinfo = ROOT.TLatex()
        tinfo.SetTextFont(10*infofont+3)
        tinfo.SetTextSize(infosize)
        for i,info in enumerate(extrainfos):
            vspace = 0.07*(float(infosize)/20)
            tinfo.DrawLatexNDC(infoleft,infotop-(i+1)*vspace, info)
                
    # Write luminosity
    pt.drawLumi( 
            pad1, 
            extratext               =extracmstext,
            cms_in_grid             =False,
            cmstext_size_factor     =0.5,
            cmstext_offset          =0.01,
            lumitext                =lumistr,
            lumitext_size_factor    =0.4,
            lumitext_offset         =0.02
    )

    c1.Update()
    c1.SaveAs(outfile)


# -----------------------------------------------------------------------------------------
# Same as plotmcvsdata2d, for histograms with merged bins (TH2Poly, mcvsdata_fill.py --binmerge auto):
#   mergeinfo:      - dict with 'basexbins', 'baseybins' (the fine grid) and 'mergemap'.
#   binmode:        - 'default' (real coordinates) or 'equal' (each fine bin has unit width,
#                     so a merged cell is as wide as the number of fine bins it contains).
# Each cell is drawn once, with its value and error at its centre; merged cells get a thick
# outline, and the fine bin edges they swallow are marked with small ticks.
# -----------------------------------------------------------------------------------------
def plotmcvsdata2d_merged( mchistlist, datahistlist, outfile, mergeinfo,
                    xaxtitle=None, yaxtitle=None, title=None,
                    xaxtitleoffset=None, yaxtitleoffset=None,
                    axtitlesize=None, titlesize=None,
                    p1topmargin=None, p1bottommargin=None,
                    p1leftmargin=None, p1rightmargin=None,
                    lumistr='', extracmstext='',
                    writebincontents=True,
                    binmode='default',
                    outrootfile=None,
                    extrainfos=None, infoleft=None, infotop=None,
                    unmeasurable=None ):
    # unmeasurable: optional dict {(j, ilo, ihi): label}, cells drawn grey with the label instead of
    #               their ratio (see get_unmeasurable)
    if unmeasurable is None: unmeasurable = {}
    # -------------------------------------------------------------------------------------
    # Create canvas and set parameters (same as plotmcvsdata2d)
    # -------------------------------------------------------------------------------------
    pt.setTDRstyle()
    ROOT.gROOT.SetBatch(ROOT.kTRUE)
    c1                                              = ROOT.TCanvas("c1","c1")
    c1.SetCanvasSize(1200,600)
    pad1                                            = ROOT.TPad("pad1","",0.,0.,1.,1.)
    pad1.Draw()
    titlefont                                       = 4
    if titlesize        is None: titlesize          = 25
    labelfont           = 4;     labelsize          = 25
    axtitlefont                                     = 4
    if axtitlesize      is None: axtitlesize        = 25
    infofont            = 4;     infosize            = 20
    if p1bottommargin   is None: p1bottommargin     = 0.15
    if p1topmargin      is None: p1topmargin        = 1.
    if p1leftmargin     is None: p1leftmargin       = 0.1
    if p1rightmargin    is None: p1rightmargin      = 0.15
    if xaxtitleoffset   is None: xaxtitleoffset     = 1.2
    if yaxtitleoffset   is None: yaxtitleoffset     = 1.2
    if infoleft         is None: infoleft           = p1leftmargin+0.05
    if infotop          is None: infotop            = 1-p1topmargin-0.1
    pad1.cd()
    pad1.SetBottomMargin(p1bottommargin)
    pad1.SetLeftMargin(p1leftmargin)
    pad1.SetTopMargin(p1topmargin)
    pad1.SetRightMargin(p1rightmargin)
    pad1.SetTicks(1,1)

    # -------------------------------------------------------------------------------------
    # Get the cells from the poly bin geometry, as fine-bin indices (j, ilo, ihi)
    # -------------------------------------------------------------------------------------
    xbins   = np.array(mergeinfo['basexbins'], dtype=float)
    ybins   = np.array(mergeinfo['baseybins'], dtype=float)
    def index(edges, value):
        idx = np.nonzero(np.isclose(edges, value))[0]
        if len(idx)!=1: raise Exception('ERROR: poly bin edge {} is not on the fine grid {}'.format(value, edges))
        return int(idx[0])
    refhist = mchistlist[0] if len(mchistlist)>0 else datahistlist[0]
    cells   = []
    for b in range(1, refhist.GetNumberOfBins()+1):
        pbin    = refhist.GetBins().At(b-1)
        cells.append((index(ybins, pbin.GetYMin()), index(xbins, pbin.GetXMin()), index(xbins, pbin.GetXMax())-1))
    for hist in mchistlist+datahistlist:
        if hist.GetNumberOfBins()!=len(cells):
            raise Exception('ERROR: histogram {} has a different number of poly bins.'.format(hist.GetName()))
    nmerged = sum([len(v) for v in mergeinfo['mergemap'].values()])
    if nmerged!=len(cells):
        raise Exception('ERROR: mergemap has {} cells, but the histograms have {} poly bins.'.format(nmerged, len(cells)))

    # -------------------------------------------------------------------------------------
    # Sum the histograms and compute the ratio per cell
    #   (same as OPTION 2 in plotmcvsdata2d: relative errors added in quadrature)
    # -------------------------------------------------------------------------------------
    def sumhists(hists):
        vals = np.zeros(len(cells))
        ers2 = np.zeros(len(cells))
        for hist in hists:
            for b in range(1, len(cells)+1):
                vals[b-1] += hist.GetBinContent(b)
                ers2[b-1] += hist.GetBinError(b)**2
        return vals, np.sqrt(ers2)
    nmc, emc        = sumhists(mchistlist)
    ndata, edata    = sumhists(datahistlist)
    vals            = np.zeros(len(cells))
    ers             = np.zeros(len(cells))
    for k in range(len(cells)):
        if ndata[k]==0 or nmc[k]==0: continue
        vals[k] = ndata[k]/nmc[k]
        ers[k]  = vals[k]*np.sqrt((edata[k]/ndata[k])**2+(emc[k]/nmc[k])**2)
        print('cell {} (ybin {}, xbins {}-{}): ratio {} +- {}'.format(k, *cells[k], vals[k], ers[k]))

    # ratio in real coordinates, for the output root file
    def make_poly(name, xedges, yedges):
        poly = ROOT.TH2Poly(name, '', xedges[0], xedges[-1], yedges[0], yedges[-1])
        poly.SetDirectory(0)
        poly.SetStats(False)
        for k, (j, ilo, ihi) in enumerate(cells):
            b = poly.AddBin(xedges[ilo], yedges[j], xedges[ihi+1], yedges[j+1])
            poly.SetBinContent(b, vals[k])
            poly.SetBinError(b, ers[k])
        return poly
    if outrootfile is not None:
        f = ROOT.TFile.Open(outrootfile,'recreate')
        histratio = make_poly('histratio', xbins, ybins)
        histratio.SetTitle('data to simulation ratio')
        histratio.Write()
        f.Close()

    # -------------------------------------------------------------------------------------
    # Display coordinates, frame for the axes and ratio poly
    # -------------------------------------------------------------------------------------
    nxbins, nybins  = len(xbins)-1, len(ybins)-1
    frame           = ROOT.TH2F('frame', '', nxbins, array('d', xbins), nybins, array('d', ybins))
    frame.SetDirectory(0)
    frame.SetStats(False)
    dxbins, dybins  = xbins, ybins
    if binmode=='equal':
        frame, _, _ = ht.make_equal_width_2d(frame)
        dxbins      = np.arange(nxbins+1, dtype=float)
        dybins      = np.arange(nybins+1, dtype=float)
    elif binmode!='default':
        raise Exception('ERROR: binmode {} not supported for merged bins.'.format(binmode))
    polyratio       = make_poly('polyratio', dxbins, dybins)

    # axes layout (on the frame)
    xax = frame.GetXaxis()
    xax.SetLabelFont(10*labelfont+3)
    xax.SetLabelSize(labelsize)
    if xaxtitle is not None:
        xax.SetTitle(xaxtitle)
        xax.SetTitleFont(10*axtitlefont+3)
        xax.SetTitleSize(axtitlesize)
        xax.SetTitleOffset(xaxtitleoffset)
    yax = frame.GetYaxis()
    yax.SetLabelFont(10*labelfont+3)
    yax.SetLabelSize(labelsize)
    if yaxtitle is not None:
        yax.SetTitle(yaxtitle)
        yax.SetTitleFont(10*axtitlefont+3)
        yax.SetTitleSize(axtitlesize)
        yax.SetTitleOffset(yaxtitleoffset)
    # z-axis layout (on the poly, which draws the palette)
    polyratio.SetMinimum(0.8)
    polyratio.SetMaximum(1.2)
    ROOT.gStyle.SetPalette(ROOT.kBird)
    zax = polyratio.GetZaxis()
    zax.SetLabelFont(10*labelfont+3)
    zax.SetLabelSize(labelsize)
    frame.Draw('AXIS')
    polyratio.Draw('COLZ SAME')
    greyboxes = []
    for (j, ilo, ihi) in unmeasurable:
        box = ROOT.TBox(dxbins[ilo], dybins[j], dxbins[ihi+1], dybins[j+1])
        box.SetFillColor(ROOT.kGray)
        box.SetFillStyle(1001)
        box.Draw()
        greyboxes.append(box)

    # -------------------------------------------------------------------------------------
    # Cell outlines (thick for merged cells) and ticks at the swallowed fine bin edges
    # -------------------------------------------------------------------------------------
    keep = []
    for (j, ilo, ihi) in cells:
        box = ROOT.TBox(dxbins[ilo], dybins[j], dxbins[ihi+1], dybins[j+1])
        box.SetFillStyle(0)
        box.SetLineColor(ROOT.kBlack)
        box.SetLineWidth(3 if ihi>ilo else 1)
        box.Draw()
        keep.append(box)
        ticklength = 0.08*(dybins[j+1]-dybins[j])
        for i in range(ilo+1, ihi+1):
            for (y0, y1) in [(dybins[j], dybins[j]+ticklength), (dybins[j+1]-ticklength, dybins[j+1])]:
                line = ROOT.TLine(dxbins[i], y0, dxbins[i], y1)
                line.SetLineWidth(2)
                line.Draw()
                keep.append(line)
    frame.Draw('AXIS SAME')

    # -------------------------------------------------------------------------------------
    # Title, values and errors, extra info and luminosity
    # -------------------------------------------------------------------------------------
    if title is not None:
        ttitle = ROOT.TLatex()
        ttitle.SetTextFont(10*titlefont+3)
        ttitle.SetTextSize(titlesize)
        ttitle.DrawLatexNDC(p1leftmargin,1-p1topmargin+0.02,title)
    if writebincontents:
        tvals = ROOT.TLatex()
        tvals.SetTextFont(10*infofont+3)
        tvals.SetTextSize(infosize)
        tvals.SetTextAlign(22)
        for k, (j, ilo, ihi) in enumerate(cells):
            xcenter = (dxbins[ilo]+dxbins[ihi+1])/2.
            ycenter = (dybins[j]+dybins[j+1])/2.
            if (j, ilo, ihi) in unmeasurable:
                tvals.DrawLatex(xcenter, ycenter, unmeasurable[(j, ilo, ihi)])
                continue
            valstr  = '{0:.2f}'.format(vals[k])
            erstr   = '{0:.2f}'.format(ers[k])
            tvals.DrawLatex(xcenter,ycenter,'#splitline{'+valstr+'}{'+r'#pm'+erstr+'}')
    if extrainfos is not None:
        tinfo = ROOT.TLatex()
        tinfo.SetTextFont(10*infofont+3)
        tinfo.SetTextSize(infosize)
        for i,info in enumerate(extrainfos):
            vspace = 0.07*(float(infosize)/20)
            tinfo.DrawLatexNDC(infoleft,infotop-(i+1)*vspace, info)
    pt.drawLumi(
            pad1,
            extratext               =extracmstext,
            cms_in_grid             =False,
            cmstext_size_factor     =0.5,
            cmstext_offset          =0.01,
            lumitext                =lumistr,
            lumitext_size_factor    =0.4,
            lumitext_offset         =0.02
    )

    c1.Update()
    c1.SaveAs(outfile)


# -----------------------------------------------------------------------------------------
# Cells without a measurable data/simulation ratio (histograms made with --fixedshape in
# mcvsdata_fill.py, since 2026-12-11):
#   a cell is not measurable if its total simulated K0S yield (sum over the simulation samples of the
#   peak counts in the fit records, errors added in quadrature) is less than UNMEASURABLE_Z = 1.96
#   standard deviations above zero: the ratio then has no finite 95% CL interval (Fieller's theorem).
#   With normalization 'rangeperbin', a row whose normalization range holds such a cell has no defined
#   scale factor, so all its cells are flagged.
#   Returns {(j, ilo, ihi): label}; empty if the file has no fixedshape or fitinfo record.
# -----------------------------------------------------------------------------------------
UNMEASURABLE_Z = 1.96

def get_unmeasurable(histfile, mergeinfo, normalization=None, normrange=None):
    f = ROOT.TFile.Open(histfile)
    fs, fi = f.Get('fixedshape'), f.Get('fitinfo')
    if not fs or not fi or json.loads(fs.GetTitle()).get('mode', 'off')=='off':
        f.Close()
        return {}
    records = json.loads(fi.GetTitle())
    f.Close()
    sums = {}
    for r in records:
        if r.get('isdata') or r.get('kind')!='main' or 'npeak' not in r: continue
        key = (int(r['iy']), int(r['ix_lo']), int(r['ix_hi']))
        n, e2 = sums.get(key, (0., 0.))
        sums[key] = (n + r['npeak'], e2 + r['npeak_error']**2)
    out = {}
    for key, (n, e2) in sums.items():
        z = n/np.sqrt(e2) if e2 > 0 else 0.
        if z < UNMEASURABLE_Z:
            out[key] = '#splitline{not}{measurable}'
            print('cell {}: simulated yield {:.4g} +- {:.4g} ({:.2f} sigma) -> not measurable'.format(key, n, np.sqrt(e2), z))
    if normalization=='rangeperbin' and normrange is not None and len(out)>0:
        xbins = np.array(mergeinfo['basexbins'], dtype=float)
        rows  = set(j for (j, ilo, ihi) in out
                    if xbins[ilo] >= normrange[0]-1e-9 and xbins[ihi+1] <= normrange[1]+1e-9)
        for (j, ilo, ihi) in sums:
            if j in rows and (j, ilo, ihi) not in out: out[(j, ilo, ihi)] = '#splitline{no row}{scale}'
    return out


if __name__=='__main__':

    sys.stderr.write('### starting ###\n')

    # -----------------------------------------------------------------------------------------
    # Get Arguments:
    # -----------------------------------------------------------------------------------------
    # read command-line arguments
    parser = argparse.ArgumentParser( description = 'Plot histograms' )
    # general arguments
    parser.add_argument('-i', '--histfile',     required=True, type=os.path.abspath)
    parser.add_argument('-o', '--outputfile',   required=True)
    # arguments for axes formatting
    parser.add_argument('--title',              default=None)
    parser.add_argument('--xaxtitle',           default=None)
    parser.add_argument('--yaxtitle',           default=None)
    # other arguments
    parser.add_argument('--outrootfile',        default=None)
    parser.add_argument('--extralumitext',      default=None)
    parser.add_argument('--extracmstext',       default=None)
    parser.add_argument('--doextrainfos',       default=False, action='store_true')
    parser.add_argument('--extrainfos',         default=None)
    args                = parser.parse_args()

    # -----------------------------------------------------------------------------------------
    # load objects from input file
    # -----------------------------------------------------------------------------------------
    indict              = loadobjects(args.histfile, histdim=2)

    # -----------------------------------------------------------------------------------------
    # configure other parameters based on input
    # -----------------------------------------------------------------------------------------
    xvarname            = indict['xvarname']
    yvarname            = indict['yvarname']
    normvariable        = None
    if indict['normalization'] in ['range', 'rangeperbin']:
        normrange         = indict['normrange']
        normvariable      = indict['normvariable']
        #if varname!=normvariable: normrange = None # disable drawing norm range if variables dont match
    lumistr             = ''
    if indict['lumi'] > 0:
        lumistr         = '{0:.3g}'.format(indict['lumi']/1000.)+' fb^{-1} (13.6 TeV)'
    if args.extralumitext is not None:
        lumistr         += ' ' + args.extralumitext
    extracmstext        = ''
    if args.extracmstext is not None: extracmstext = args.extracmstext

    # -----------------------------------------------------------------------------------------
    # make extra info
    # -----------------------------------------------------------------------------------------
    infoleft            = None
    infotop             = None
    p1rightmargin       = None
    extrainfos          = []
    if args.doextrainfos:
        p1rightmargin     = 0.35
        infoleft          = 0.77
        infotop           = 0.7
        if args.extrainfos is None:
            extrainfos      = []
            if( indict['treename'] is not None ):
                treename = indict['treename']
                if treename=='laurelin':
                    extrainfos.append('K^{0}_{S} candidates')
                elif treename=='telperion':
                    extrainfos.append('#Lambda^{0} candidates')
                else:
                    msg = 'WARNING: unrecognized treename {}'.format(treename)
                    print(msg)
            if( indict['bkgmode'] is not None ):
                bkgmode = indict['bkgmode']
                if bkgmode.lower()=='none':
                    extrainfos.append('Background not subtracted')
                elif bkgmode.lower()=='sideband':
                    extrainfos.append('Background subtracted')
                else:
                    msg = 'WARNING: unrecognized bkgmode {}'.format(bkgmode)
                    print(msg)
            if( indict['normalization'] is not None ):
                norm = indict['normalization']
                if norm.lower()=='none':
                    extrainfos.append('Not normalized')
                elif norm=='lumi':
                    extrainfos.append('Normalized to luminosity')
                elif norm=='yield':
                    extrainfos.append('Normalized to data')
                elif norm=='range':
                    extrainfos.append('Normalized in range')
                elif norm=='rangeperbin':
                    extrainfos.append('Normalized in range per bin')
                elif norm=='eventyield':
                    extrainfos.append('Normalized to data events')
                else:
                    msg = 'WARNING: unrecognized normalization {}'.format(norm)
                    print(msg)
        else:
            extrainfos      = args.extrainfos.split(',')

    # merged bins: TH2Poly histograms, drawn with plotmcvsdata2d_merged
    if 'mergeinfo' in indict:
        unmeasurable = get_unmeasurable(args.histfile, indict['mergeinfo'], normalization=indict['normalization'],
                                        normrange=indict.get('normrange'))
        if args.doextrainfos:
            crit = indict['mergeinfo']['mergecriterion']
            extrainfos.append('Merged bins: rel. unc. #leq {:.0f}%'.format(100*crit['maxrelerr']))
            if len(unmeasurable)>0:
                extrainfos.append('Grey: sim. yield < {:.2f}#sigma'.format(UNMEASURABLE_Z))
        plotmcvsdata2d_merged(
            indict['mchistlist'],
            indict['datahistlist'],
            args.outputfile,
            indict['mergeinfo'],
            xaxtitle        =args.xaxtitle,
            yaxtitle        =args.yaxtitle,
            title           =args.title,
            lumistr         =lumistr,
            extracmstext    =extracmstext,
            binmode         ='equal',
            outrootfile     =args.outrootfile,
            extrainfos      =extrainfos,
            infoleft        =infoleft,
            infotop         =infotop,
            p1rightmargin   =p1rightmargin,
            unmeasurable    =unmeasurable
        )
        sys.stderr.write('### done ###\n')
        sys.exit(0)

    plotmcvsdata2d(
            indict['mchistlist'], 
            indict['datahistlist'], 
            args.outputfile,
            xaxtitle        =args.xaxtitle, 
            yaxtitle        =args.yaxtitle, 
            title           =args.title,
            lumistr         =lumistr,
            extracmstext    =extracmstext, 
            binmode         ='equal', 
            outrootfile     =args.outrootfile,
            extrainfos      =extrainfos, 
            infoleft        =infoleft, 
            infotop         =infotop,
            p1rightmargin   =p1rightmargin 
    )

    sys.stderr.write('### done ###\n')

###########################################################
# python script to make dedicated V0 trees out of ntuples #
###########################################################
# note: will only work on files that have been processed with the custom ntuplizer
#       (e.g. using the V0Analyzer module)
#       and that have been processed with the skimmer in the ../skimming directory!
# note: use with CMSSW_12_X and python3, for the uproot module to be available!


# import external modules
import sys
import os
import argparse
import filecmp
import shutil
import tempfile
import time
import numpy as np
import uproot
import awkward as ak
import vector
# import framework modules
from v0selections import cospointing
from v0selections import selection


def stage_out(src, dst, ntries=3, wait=30):
  ### copy src to dst, read it back and compare; retry up to ntries times.
  # The output is never written in place on /pnfs: uproot seeks back into the file when closing
  # it, which the dCache NFS mount refuses ('PermissionError: Operation not permitted' on close)
  # or hangs on forever (process in state D, wchan wait_on_commit), both seen on 2026-12-05.
  # A plain sequential copy, as in the skim jobs, works.
  for i in range(1, ntries+1):
    try:
      if os.path.exists(dst): os.remove(dst)
      shutil.copyfile(src, dst)
      if filecmp.cmp(src, dst, shallow=False):
        print('Copied {} to {} (attempt {})'.format(src, dst, i))
        return
      sys.stderr.write('WARNING: copy of {} to {} does not match (attempt {})\n'.format(src, dst, i))
    except OSError as e:
      sys.stderr.write('WARNING: copy of {} to {} failed (attempt {}): {}\n'.format(src, dst, i, e))
    time.sleep(wait)
  if os.path.exists(dst): os.remove(dst)
  raise Exception('ERROR: could not copy {} to {}'.format(src, dst))

# optional per-track branches (only in ntuples of the d0-cut test, 2026-12-17), copied if present:
# impact parameter wrt the beam line, its uncertainty, and PackedCandidate::lostInnerHits (-1 = valid hit in BPix layer 1)
TRACKVARS = {'D0BSPos': '_d0Pos', 'D0BSUncPos': '_d0UncPos', 'D0BSNeg': '_d0Neg', 'D0BSUncNeg': '_d0UncNeg',
             'InnerHitsPos': '_innerHitsPos', 'InnerHitsNeg': '_innerHitsNeg'}

def build_chunk(branches, selection_name, isdata, mind0sig=0.):
  ### make the output trees (nimloth, celeborn, laurelin, telperion) for one chunk of events.
  # Everything here is per event, so the result for a file is the concatenation of the chunks.
  # Returns (trees, cutflow), with cutflow an ordered dict {name: count} including
  # 'Before selection', the individual selections and 'all'.
    # switch between older and newer variable naming conventions
    #vnametype = 'old'
    vnametype                 = 'new'
    if vnametype=='new':
      rpvsigkey               = 'RPVSig'
      rbssigkey               = 'RBSSig'
    elif vnametype=='old':
      rpvsigkey               = 'RSigPV'
      rbssigkey               = 'RSigBS'
      branches['_V0NormChi2Pos'] = branches['_V0PtPos']*0.
      branches['_V0NormChi2Neg'] = branches['_V0PtNeg']*0.

    # make masks for V0 types
    ksmask                    = (branches['_V0Type']==1)
    lmask                     = (branches['_V0Type']==2)
    lbarmask                  = (branches['_V0Type']==3)
    lmask                     = (lmask | lbarmask)

    # define extra variables
  
    # pointing angle wrt primary vertex
    cospointingPV             = cospointing(branches, reference='primaryVertex')
  
    # pointing angle wrt beam spot
    cospointingBS             = cospointing(branches, reference='beamSpot')
  
    # sum of track pt
    ptSum                     = branches['_V0PtPos'] + branches['_V0PtNeg']

    # deltaR between tracks
    posp4                     = vector.zip({
                                  'pt':               branches['_V0PtPos'],
                                  'eta':              branches['_V0EtaPos'],
                                  'phi':              branches['_V0PhiPos'],
                                  'mass':             0.
                              })
    negp4                     = vector.zip({
                                  'pt':               branches['_V0PtNeg'],
                                  'eta':              branches['_V0EtaNeg'],
                                  'phi':              branches['_V0PhiNeg'],
                                  'mass':             0.
                              })
    trackdR                   = posp4.deltaR(negp4)

    # make masks for quality selections
    extra                     = {
                                  'cospointingPV':    cospointingPV,
                                  'cospointingBS':    cospointingBS
                              }
    (selmask, allmasks)       = selection(branches, selection_name, extra=extra, cutflow=True)
    # optional cut on d0/sigma(d0) of both tracks (same quantity and sign as in the ntuplizer)
    if mind0sig>0:
      for q in ['Pos', 'Neg']:
        allmasks['d0sig'+q.lower()] = (branches['_V0D0BS'+q]/branches['_V0D0BSUnc'+q] >= mind0sig)
        selmask               = (selmask & allmasks['d0sig'+q.lower()])

    # fill nimloth
    nimloth                   = {}
    nimlothvars               = [
                                  '_nimloth_Mll', 
                                  '_nimloth_nJets',
                                  '_beamSpotX', 
                                  '_beamSpotY', 
                                  '_beamSpotZ',
                                  '_primaryVertexX', 
                                  '_primaryVertexY', 
                                  '_primaryVertexZ'
                              ]
    nimlothvars               += ['_runNb', '_lumiBlock', '_eventNb']
    if not isdata: nimlothvars += ['_weight', '_nTrueInt']
    for var in nimlothvars:   nimloth[var] = branches[var]

    # fill celeborn
    celeborn                  = {}
    celebornvars              = [
                                  '_celeborn_lPt', 
                                  '_celeborn_lEta', 
                                  '_celeborn_lPhi', 
                                  '_celeborn_lCharge'
                              ]
    for var in celebornvars:  celeborn[var] = ak.flatten(branches[var])
    celeborn['_runNb']        = np.repeat(branches['_runNb'], 2)
    celeborn['_lumiBlock']    = np.repeat(branches['_lumiBlock'], 2)
    celeborn['_eventNb']      = np.repeat(branches['_eventNb'], 2)
    if not isdata:
      celeborn['_weight']     = np.repeat(branches['_weight'], 2)
      celeborn['_nTrueInt']   = np.repeat(branches['_nTrueInt'], 2)

    # fill laurelin
    laurelin                  = {}
    laurelinmask              = (ksmask & selmask)
    laurelin['_mass']         = ak.flatten(branches['_V0InvMass'][laurelinmask])
    laurelin['_vertexX']      = ak.flatten(branches['_V0X'][laurelinmask])
    laurelin['_vertexY']      = ak.flatten(branches['_V0Y'][laurelinmask])
    laurelin['_vertexZ']      = ak.flatten(branches['_V0Z'][laurelinmask])
    laurelin['_RPV']          = ak.flatten(branches['_V0RPV'][laurelinmask])
    laurelin['_RBS']          = ak.flatten(branches['_V0RBS'][laurelinmask])
    laurelin['_RPVSig']       = ak.flatten(branches['_V0'+rpvsigkey][laurelinmask])
    laurelin['_RBSSig']       = ak.flatten(branches['_V0'+rbssigkey][laurelinmask])
    laurelin['_pt']           = ak.flatten(branches['_V0Pt'][laurelinmask])
    laurelin['_ptSum']        = ak.flatten(ptSum[laurelinmask])
    laurelin['_eta']          = ak.flatten(branches['_V0Eta'][laurelinmask])
    laurelin['_phi']          = ak.flatten(branches['_V0Phi'][laurelinmask])
    laurelin['_nHitsPos']     = ak.flatten(branches['_V0NHitsPos'][laurelinmask])
    laurelin['_nHitsNeg']     = ak.flatten(branches['_V0NHitsNeg'][laurelinmask])
    laurelin['_ptPos']        = ak.flatten(branches['_V0PtPos'][laurelinmask])
    laurelin['_ptNeg']        = ak.flatten(branches['_V0PtNeg'][laurelinmask])
    laurelin['_normChi2Pos']  = ak.flatten(branches['_V0NormChi2Pos'][laurelinmask])
    laurelin['_normChi2Neg']  = ak.flatten(branches['_V0NormChi2Neg'][laurelinmask])
    laurelin['_trackdR']      = ak.flatten(trackdR[laurelinmask])
    laurelin['_runNb']        = ak.flatten( (branches['_V0Pt'][laurelinmask]>-1.)*branches['_runNb'] )
    laurelin['_lumiBlock']    = ak.flatten( (branches['_V0Pt'][laurelinmask]>-1.)*branches['_lumiBlock'] )
    laurelin['_eventNb']      = ak.flatten( (branches['_V0Pt'][laurelinmask]>-1.)*branches['_eventNb'] )
    #laurelin['_nVertices']   = nVertices
    if not isdata:
      laurelin['_weight']     = ak.flatten( (branches['_V0Pt'][laurelinmask]>-1.)*branches['_weight'] )
      laurelin['_nTrueInt']   = ak.flatten( (branches['_V0Pt'][laurelinmask]>-1.)*branches['_nTrueInt'] )

    # fill telperion
    telperion                 = {}
    telperionmask             = (lmask & selmask)
    telperion['_mass']        = ak.flatten(branches['_V0InvMass'][telperionmask])
    telperion['_vertexX']     = ak.flatten(branches['_V0X'][telperionmask])
    telperion['_vertexY']     = ak.flatten(branches['_V0Y'][telperionmask])
    telperion['_vertexZ']     = ak.flatten(branches['_V0Z'][telperionmask])
    telperion['_RPV']         = ak.flatten(branches['_V0RPV'][telperionmask])
    telperion['_RBS']         = ak.flatten(branches['_V0RBS'][telperionmask])
    telperion['_RPVSig']      = ak.flatten(branches['_V0'+rpvsigkey][telperionmask])
    telperion['_RBSSig']      = ak.flatten(branches['_V0'+rbssigkey][telperionmask])
    telperion['_pt']          = ak.flatten(branches['_V0Pt'][telperionmask])
    telperion['_ptSum']       = ak.flatten(ptSum[telperionmask])
    telperion['_eta']         = ak.flatten(branches['_V0Eta'][telperionmask])
    telperion['_phi']         = ak.flatten(branches['_V0Phi'][telperionmask])
    telperion['_nHitsPos']    = ak.flatten(branches['_V0NHitsPos'][telperionmask])
    telperion['_nHitsNeg']    = ak.flatten(branches['_V0NHitsNeg'][telperionmask])
    telperion['_ptPos']       = ak.flatten(branches['_V0PtPos'][telperionmask])
    telperion['_ptNeg']       = ak.flatten(branches['_V0PtNeg'][telperionmask])
    telperion['_normChi2Pos'] = ak.flatten(branches['_V0NormChi2Pos'][telperionmask])
    telperion['_normChi2Neg'] = ak.flatten(branches['_V0NormChi2Neg'][telperionmask])
    telperion['_trackdR']     = ak.flatten(trackdR[telperionmask])
    telperion['_runNb']       = ak.flatten( (branches['_V0Pt'][telperionmask]>-1.)*branches['_runNb'] )
    telperion['_lumiBlock']   = ak.flatten( (branches['_V0Pt'][telperionmask]>-1.)*branches['_lumiBlock'] )
    telperion['_eventNb']     = ak.flatten( (branches['_V0Pt'][telperionmask]>-1.)*branches['_eventNb'] )
    if not isdata:
      telperion['_weight']    = ak.flatten( (branches['_V0Pt'][telperionmask]>-1.)*branches['_weight'] )
      telperion['_nTrueInt']  = ak.flatten( (branches['_V0Pt'][telperionmask]>-1.)*branches['_nTrueInt'] )


    for key, name in TRACKVARS.items():
      if '_V0'+key not in branches.fields: continue
      laurelin[name]          = ak.flatten(branches['_V0'+key][laurelinmask])
      telperion[name]         = ak.flatten(branches['_V0'+key][telperionmask])

    cutflow                   = {'Before selection': int(ak.count(selmask))}
    for maskname, mask in allmasks.items(): cutflow[maskname] = int(np.sum(mask))
    cutflow['all']            = int(np.sum(selmask))
    return {'nimloth': nimloth, 'celeborn': celeborn, 'laurelin': laurelin, 'telperion': telperion}, cutflow

if __name__=='__main__':

  # write starting tag (for automatic crash checking)
  sys.stderr.write('###starting###\n')

  # read command line arguments
  parser = argparse.ArgumentParser( description = 'Perform V0 candidate selection' )
  parser.add_argument('-i', '--inputfile',  required=True,      type=os.path.abspath)
  parser.add_argument('-o', '--outputfile', required=True,      type=os.path.abspath)
  parser.add_argument('-s', '--selection',  default='legacy')
  parser.add_argument('-n', '--nevents',    default=-1,         type=int)
  parser.add_argument(      '--transfer',   default=False,      action='store_true')
  parser.add_argument(      '--stepsize',   default=10000,      type=int,
                        help='number of entries read and processed at once')
  parser.add_argument(      '--mind0sig',   default=0.,         type=float,
                        help='cut on d0/sigma(d0) wrt the beam line of both tracks (0: off; needs the _V0D0BS* branches)')
  args = parser.parse_args()

  # check selection_name
  allowed_selections        = [
                                'legacy',
                            ]
  if args.selection not in allowed_selections:
    raise Exception('ERROR: selection '+args.selection+' not recognized.')

  # handle case of transfering input file (instead of reading it directly)
  if args.transfer:
    # set temporary directory where to transfer to
    tmpdir                  = '/tmp'
    if 'TMPDIR' in os.environ: tmpdir = os.environ['TMPDIR']
    # set new input file name
    tmpfile                 = args.inputfile.strip('/').replace('/','_')
    tmpfile                 = os.path.join(tmpdir, tmpfile)
    # do the transfer
    cmd                     = 'cp {} {}'.format(args.inputfile, tmpfile)
    print('Transfering input file to {}...'.format(tmpdir))
    print(                  cmd)
    os.system(              cmd)
    print('Done transfering input file.')
    args.inputfile          = tmpfile

  # open input file
  with uproot.open(args.inputfile) as f:
    fkeys                   = [key.split(';')[0] for key in f.keys()]
    tree                    = f["blackJackAndHookers"]["blackJackAndHookersTree"]
    nVertices               = f["blackJackAndHookers"]["nVertices"]

    # read counter histograms
    isdata                  = False
    hcounterkey             = "blackJackAndHookers/hCounter"
    ntrueintkey             = "blackJackAndHookers/nTrueInteractions"
    if( hcounterkey not in fkeys or ntrueintkey not in fkeys ):
        print('No valid hCounter or nTrueInt found in this file, assuming this is data...')
        isdata              = True
    else:
        hcounter            = f[hcounterkey]
        ntrueint            = f[ntrueintkey]
    
    # define branches to read from input file
    branchnames             = [
                                '_runNb', 
                                '_lumiBlock', 
                                '_eventNb',
                                '_nimloth_Mll', 
                                '_nimloth_nJets',
                                '_beamSpotX', 
                                '_beamSpotY', 
                                '_beamSpotZ',
                                '_primaryVertexX', 
                                '_primaryVertexY', 
                                '_primaryVertexZ',
                                '_celeborn_lPt', 
                                '_celeborn_lEta', 
                                '_celeborn_lPhi', 
                                '_celeborn_lCharge'
                            ]
    if not isdata:          branchnames += ['_weight', '_nTrueInt']
    for b in tree.keys():
        if b.startswith('_V0'): branchnames.append(b)

    # read and process the data in chunks of events (reading all V0 branches of a large file at
    # once needs ~20 kB per event, e.g. > 7 GB for the 2024 DYto2Mu skims of ~0.5M events;
    # with 10k entries per chunk the peak is ~0.85 GB for any file size)
    entry_stop              = tree.num_entries
    if( args.nevents>0 and args.nevents<tree.num_entries ): entry_stop = args.nevents
    msg                     = 'Tree is found to have {} entries'.format(tree.num_entries)
    msg                     += ' of which {} will be read'.format(entry_stop)
    msg                     += ' in chunks of {} entries'.format(args.stepsize)
    print(                  msg)
    sys.stdout.flush()
    sys.stderr.flush()
    chunks                  = []
    cutflow                 = None
    for branches in tree.iterate(branchnames, step_size=args.stepsize, entry_stop=entry_stop):
        print('Processing chunk {}: {} entries'.format(len(chunks), len(branches)))
        sys.stdout.flush()
        trees, chunkcutflow = build_chunk(branches, args.selection, isdata, mind0sig=args.mind0sig)
        chunks.append(trees)
        if cutflow is None: cutflow = dict(chunkcutflow)
        else:
            for k in cutflow: cutflow[k] += chunkcutflow[k]
        del branches

  # merge the chunks
  if len(chunks)==0: raise Exception('ERROR: no entries read from {}'.format(args.inputfile))
  output                    = {}
  for treename in ['nimloth', 'celeborn', 'laurelin', 'telperion']:
    output[treename]        = {var: (chunks[0][treename][var] if len(chunks)==1
                                     else ak.concatenate([c[treename][var] for c in chunks]))
                                for var in chunks[0][treename]}
  nimloth, celeborn, laurelin, telperion = (output['nimloth'], output['celeborn'],
                                            output['laurelin'], output['telperion'])
  print('Selection summary:')
  print('  Before selection: {} candidates'.format(cutflow['Before selection']))
  for maskname in cutflow:
    if maskname in ['Before selection', 'all']: continue
    print('  - {}: {}'.format(maskname, cutflow[maskname]))
  print('  -> Candidates passing all selections: {}'.format(cutflow['all']))
  print('Found {} K0s candidates'.format(len(laurelin['_mass'])))
  print('Found {} Lambda candidates'.format(len(telperion['_mass'])))


  # write output trees to a file on local disk, then copy it to the destination (see stage_out)
  localdir                  = tempfile.mkdtemp(prefix='v0builder_',
                                dir=os.environ.get('_CONDOR_SCRATCH_DIR', os.environ.get('TMPDIR', '/tmp')))
  localoutput               = os.path.join(localdir, os.path.basename(args.outputfile))
  print('Writing trees to local output file {}'.format(localoutput))
  sys.stdout.flush()
  with uproot.recreate(localoutput) as f:
    f['nimloth']            = nimloth
    f['celeborn']           = celeborn
    f['laurelin']           = laurelin
    f['telperion']          = telperion
    f['nVertices']          = nVertices
    if not isdata:
        f['hCounter']       = hcounter
        f['nTrueInteractions'] = ntrueint

  # copy the output to its destination
  stage_out(localoutput, args.outputfile)
  shutil.rmtree(localdir)

  # handle case of transfering input file
  if args.transfer:
    # remove temporary file
    cmd = 'rm {}'.format(tmpfile)
    print('Removing temporary file {}'.format(tmpfile))
    os.system(cmd)

  # write closing tag (for automatic crash checkiing)
  sys.stderr.write('###done###\n')

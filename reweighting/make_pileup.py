#!/usr/bin/env python
from __future__ import print_function
import os
import sys
import glob
import uproot
import uproot3
from uproot3_methods.classes import TH1
import numpy as np
import argparse

# Get BaseDir
baseDir     = '/user/jbierken/CMSSW_15_0_17/src/K0sAnalysis/reweighting'

def get_args():
    # get arguments
    parser = argparse.ArgumentParser()
    parser.add_argument('-e', '--era',          required=True)
    parser.add_argument('-m', '--makeMC',       default=False,      action = 'store_true')
    
    return parser.parse_args()

# -------------------------------------------------------------------------
# Eras whose MC profile is taken from the simulation sample itself (sum of the ntuplizer's
# 'nTrueInteractions' histograms over all files) instead of from a mixing config.
# 2024-2026 all use (a split of) the inclusive Winter24 DY sample, which was generated with a much
# higher pileup (<nTrueInt> ~ 62) than the Summer24 mix config (~ 45), and CMSSW has no 13.6 TeV
# Winter24 mix config.
# Since 2026-11-30 the 2022 and 2023 eras do the same: the mix configs used before did not match the
# samples (2023preBPix: RunIII2023Summer24 mix <PU> 43.5 vs 50.9 in the Summer23 sample, giving
# <w> = 1.38 and n_eff/N = 0.02; 2022: RunIII2022Summer24 mix 39.1 vs 37.5 in Summer22(EE)).
# The combined '2022'/'2023' entries use the pre-EE/pre-BPix sample, like mcdirdict['2022combined'/'2023combined'].
NTUPLEDIR = '/pnfs/iihe/cms/store/user/jbierken/K0sAnalysis/NTuples/MINIAOD/sim/'
DY        = 'DYto2L-2Jets_MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/'
mcSamples = {
        '2022preEE':    NTUPLEDIR + 'v1/' + DY + 'Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v5',
        '2022postEE':   NTUPLEDIR + 'v1/' + DY + 'Run3Summer22EEMiniAODv4-130X_mcRun3_2022_realistic_postEE_v6-v5',
        '2022':         NTUPLEDIR + 'v1/' + DY + 'Run3Summer22MiniAODv4-130X_mcRun3_2022_realistic_v5-v5',
        '2023preBPix':  NTUPLEDIR + 'v1/' + DY + 'Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v14-v2',
        '2023postBPix': NTUPLEDIR + 'v1/' + DY + 'Run3Summer23BPixMiniAODv4-130X_mcRun3_2023_realistic_postBPix_v2-v4',
        '2023':         NTUPLEDIR + 'v1/' + DY + 'Run3Summer23MiniAODv4-130X_mcRun3_2023_realistic_v14-v2',
        '2024':     NTUPLEDIR + 'v2/DYto2L-2Jets_MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/Run3Winter24MiniAOD-133X_mcRun3_2024_realistic_v10-v2',
        '2025':     NTUPLEDIR + 'v2/DYto2L-2Jets_MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/Run3Winter24MiniAOD-133X_mcRun3_2024_realistic_v10-v2',
        '2026':     NTUPLEDIR + 'v2/DYto2L-2Jets_MLL-50_TuneCP5_13p6TeV_amcatnloFXFX-pythia8/Run3Winter24MiniAOD-133X_mcRun3_2024_realistic_v10-v2',
        }

def mix_profile(mixname):
    # pileup profile (probabilities per integer number of interactions) of a SimGeneral mixing config
    import importlib
    mix     = importlib.import_module('SimGeneral.MixingModule.' + mixname).mix
    values  = np.array([float(x) for x in mix.input.nbPileupEvents.probValue])
    return values, np.arange(len(values)+1)

def sample_profile(sampledir, histname='blackJackAndHookers/nTrueInteractions'):
    # sum of the nTrueInteractions histograms of all ntuple files of a simulation sample
    files   = sorted(glob.glob(os.path.join(sampledir, '**', '*.root'), recursive=True))
    if len(files)==0: raise Exception('ERROR: no root files found in {}'.format(sampledir))
    values, edges = None, None
    for fname in files:
        with uproot.open(fname) as f:
            h = f[histname]
            if values is None: values, edges = np.array(h.values(), dtype=np.float64), h.axis().edges()
            else:              values += h.values()
    print('Summed {} from {} files in {}: <nTrueInt> = {:.2f}'.format(histname, len(files), sampledir,
          np.sum(0.5*(edges[1:]+edges[:-1])*values)/np.sum(values)))
    return values, edges

# -------------------------------------------------------------------------
def make_pileup_mc(era,  base_dir=baseDir):
    # MC profile taken from the simulation sample itself
    if era in mcSamples:
        values, edges = sample_profile(mcSamples[era])
        hist    = TH1.from_numpy((values, edges))
        path    = '{dir}/pileup/{era}/'.format(dir=base_dir, era=era)
        os.system('mkdir -p {path}'.format(path=path))
        with uproot3.recreate('{path}/mcPileup.root'.format(path=path)) as f:
            f['pileup'] = hist
        return

    # Get correct setup for each era
    # Run-2 UL
    if era == 'UL2016':
        from SimGeneral\
                .MixingModule\
                .mix_2016_25ns_UltraLegacy_PoissonOOTPU_cfi import mix
    elif era == 'UL2017':
        from SimGeneral\
                .MixingModule\
                .mix_2017_25ns_UltraLegacy_PoissonOOTPU_cfi import mix
    elif era == 'UL2018':
        from SimGeneral\
                .MixingModule\
                .mix_2018_25ns_UltraLegacy_PoissonOOTPU_cfi import mix
    # Run-2
    elif era == '2016':
        from SimGeneral\
                .MixingModule\
                .mix_2016_25ns_Moriond17MC_PoissonOOTPU_cfi import mix
    elif era == '2017':
        from SimGeneral\
                .MixingModule\
                .mix_2017_25ns_WinterMC_PUScenarioV1_PoissonOOTPU_cfi import mix
    elif era == '2018':
        from SimGeneral\
                .MixingModule\
                .mix_2018_25ns_JuneProjectionFull18_PoissonOOTPU_cfi import mix
    # Run-3:    --> https://github.com/cms-sw/cmssw/tree/master/SimGeneral/MixingModule/python
    elif era == '2022preEE':
        from SimGeneral\
                .MixingModule\
                .mix_2022_25ns_RunIII2022Summer24_PoissonOOTPU_cfi import mix
    elif era == '2022postEE':
        from SimGeneral\
                .MixingModule\
                .mix_2022_25ns_RunIII2022Summer24_PoissonOOTPU_cfi import mix
    elif era == '2022':
        from SimGeneral\
                .MixingModule\
                .mix_2022_25ns_RunIII2022Summer24_PoissonOOTPU_cfi import mix
    elif era == '2023preBPix':
        from SimGeneral\
                .MixingModule\
                .mix_2023_25ns_RunIII2023Summer24_PoissonOOTPU_cfi import mix
    elif era == '2023postBPix':
        from SimGeneral\
                .MixingModule\
                .mix_2023_25ns_EraD_PoissonOOTPU_cfi import mix
    elif era == '2023':
        from SimGeneral\
                .MixingModule\
                .mix_2023_25ns_RunIII2023Summer24_PoissonOOTPU_cfi import mix
    # 2024-2026: see mcSamples above (the Summer24 mix config no longer matches the MC sample)
    else:
        print('Unrecognized era', args.era)
        sys.exit(0)

    # Calculate pileup for MC
    values  = np.array([float(x) for x in mix.input.nbPileupEvents.probValue])
    edges   = np.arange(len(values)+1)
    hist    = TH1.from_numpy((values, edges))

    # Write pileup to ROOT file
    path = '{dir}/pileup/{era}/'.format(dir=baseDir, era=args.era)
    os.system('mkdir -p {path}'.format(path=path))
    with uproot3.recreate('{path}/mcPileup.root'.format(path=path)) as f:
         f['pileup'] = hist

# -------------------------------------------------------------------------
def get_pileup(era, base_dir=baseDir): # code below taken from spark tnp

    '''
    Get the pileup distribution scalefactors to apply to simulation
    for a given era.
    --> More info: https://twiki.cern.ch/twiki/bin/viewauth/CMS/PileupJSONFileforData
    '''

    # get the pileup
    dataPileup = {
            # Run-2
            'UL2016_APV':   base_dir + '/pileup/UL2016/dataPileup_nominal.root',
            'UL2016':       base_dir + '/pileup/UL2016/dataPileup_nominal.root',
            'UL2017':       base_dir + '/pileup/UL2017/dataPileup_nominal.root',
            'UL2018':       base_dir + '/pileup/UL2018/dataPileup_nominal.root',
            # Run-3: data profiles for a min-bias cross-section of 69.2 mb (since 2026-11-27; 66 mb before).
            # Note: the old 2024 file named '...-66000ub-99bins.root' is in fact a 69.2 mb profile
            #       (<PU> = 50.02, recomputed from the 2024 Golden + pileup JSONs).
            '2022preEE':    base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2022_355100_357900_eraBCD_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2022postEE':   base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2022_359022_362760_eraEFG_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2022':         base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2022_355100_362760_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2023preBPix':  base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2023_366403_369802_eraBC_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2023postBPix': base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2023_369803_370790_eraD_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2023':         base_dir + '/pileup/data/run3/pileupHistogram-Cert_Collisions2023_366442_370790_GoldenJson-13p6TeV-69200ub-99bins.root',
            '2024':         base_dir + '/pileup/data/run3/dataPileupHistogram-2024CDEFGHI_Golden-69200ub.root',
            '2025':         base_dir + '/pileup/data/run3/dataPileupHistogram-2025pp_Golden-69200ub.root',
            }
    # Eras for which BRIL provides data/MC weights instead of a data profile: (weights file, mix config
    # of the MC profile the weights were made against). The data profile is recovered as
    # weights x reference MC profile (closure sum(w*mc_ref) = 1 is checked), and the ratio is then
    # computed against the MC profile actually used (mcPileup[era]), like for the other eras.
    # 'PU' is nominal (69.2 mb), 'PUup'/'PUdown' are the +-4.6% min-bias cross-section variations.
    puWeights = {
            '2026':         (base_dir + '/pileup/data/run3/puWeights_2026pp_Golden_Summer24_25ns_69200ub_bril.histo.root',
                             'mix_2024_25ns_RunIII2024Summer24_PoissonOOTPU_cfi'),
            }
    mcPileup = {
            # Run-2
            'UL2016_APV':   base_dir + '/pileup/UL2016/mcPileup.root',
            'UL2016':       base_dir + '/pileup/UL2016/mcPileup.root',
            'UL2017':       base_dir + '/pileup/UL2017/mcPileup.root',
            'UL2018':       base_dir + '/pileup/UL2018/mcPileup.root',
            # Run-3
            '2022preEE':    base_dir + '/pileup/2022preEE/mcPileup.root',
            '2022postEE':   base_dir + '/pileup/2022postEE/mcPileup.root',
            '2022':         base_dir + '/pileup/2022/mcPileup.root',
            '2023preBPix':  base_dir + '/pileup/2023preBPix/mcPileup.root',
            '2023postBPix': base_dir + '/pileup/2023postBPix/mcPileup.root',
            '2023':         base_dir + '/pileup/2023/mcPileup.root',
            '2024':         base_dir + '/pileup/2024/mcPileup.root',
            '2025':         base_dir + '/pileup/2025/mcPileup.root',
            '2026':         base_dir + '/pileup/2026/mcPileup.root',
            }
    
    with uproot.open(mcPileup[era]) as f:
        mc_edges    = f['pileup'].axis(0).edges()
        mc_pileup   = f['pileup'].values()
        mc_pileup   /= sum(mc_pileup)

    if era in puWeights:
        wfile, refmix   = puWeights[era]
        with uproot.open(wfile) as f:
            data_edges  = f['PU'].axis(0).edges()
            weights     = np.array(f['PU'].values(), dtype=np.float64)
        ref, _          = mix_profile(refmix)
        ref             = ref / np.sum(ref)
        n               = min(len(weights), len(ref))
        # closure: weights made against this reference MC profile satisfy sum(w * mc_ref) = 1
        closure         = np.sum(weights[:n] * ref[:n])
        print('Closure of {} weights with {}: sum(w*mc) = {:.4f}'.format(era, refmix, closure))
        if abs(closure - 1.) > 0.01:
            raise Exception('ERROR: pileup weights for {} do not match the reference MC profile (closure {:.4f})'.format(era, closure))
        data_pileup     = np.zeros(len(data_edges)-1)
        data_pileup[:n] = weights[:n] * ref[:n]
        data_pileup    /= np.sum(data_pileup)
    else:
        with uproot.open(dataPileup[era]) as f:
            data_edges  = f['pileup'].axis(0).edges()
            data_pileup = f['pileup'].values()
            data_pileup /= sum(data_pileup)

    pileup_edges    = data_edges if len(data_edges) < len(mc_edges) else mc_edges
    pileup_ratio    = [d/m if m else 1.0 for d, m in zip(
                        data_pileup[:len(pileup_edges)-1], mc_pileup[:len(pileup_edges)-1])]
    print('{}: data <PU> = {:.2f}, MC <PU> = {:.2f}'.format(era,
          np.sum((np.arange(len(data_pileup))+0.5)*data_pileup), np.sum((np.arange(len(mc_pileup))+0.5)*mc_pileup)))

    hist    = TH1.from_numpy((np.array(pileup_ratio), np.array(pileup_edges)))

    # Write pileup to ROOT file
    path = '{dir}/pileup/{era}/'.format(dir=base_dir, era=args.era)
    os.system('mkdir -p {path}'.format(path=path))
    with uproot3.recreate('{path}/Pileup_ratio.root'.format(path=path)) as f:
     f['pileup'] = hist


    #return pileup_ratio, pileup_edges

# -------------------------------------------------------------------------
if __name__ == "__main__":

    # get arguments
    args            = get_args()

    sys.stderr.write('###starting###\n')
    
    # make MC pileup histogram
    if args.makeMC: make_pileup_mc(era=args.era)

    # Make pileup ratio histogram
    get_pileup(era=args.era)
    
    sys.stderr.write('###done###\n')

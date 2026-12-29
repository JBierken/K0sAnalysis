#########################
# Merge eras into years #
#########################
# WARNING: lots of hard-coding, might need to adapt if running of different eras 
# or with different naming conventions.

import sys
import os
import glob
import shutil
import filecmp
import tempfile
import argparse
import subprocess
import dedupv0


if __name__=='__main__':
    
    # command line arguments
    parser = argparse.ArgumentParser( description = 'Merge V0 files' )
    parser.add_argument('-i', '--filedir',      required=True,      type=os.path.abspath)
    parser.add_argument('-o', '--outputfile',   default='selected.root')
    parser.add_argument('-v', '--version',      default='run2ul')
    parser.add_argument('-f', '--force',        default=False,      action='store_true')
    parser.add_argument('--nodedup',            default=False,      action='store_true',
                        help='do not remove duplicate events from the inputs before merging')
    args = parser.parse_args()

    # Define years to be merged together. --> Hardcoded for now, should be improved
    if args.version == 'run2preul':
        yeardict = ({
            'DoubleMuon_Run2016': [
                'DoubleMuon_crab_Run2016B-17Jul2018_ver2-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016C-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016D-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016E-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016F-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016G-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016H-17Jul2018-v1_data_Run2016_DoubleMuon'
            ],
            'DoubleMuon_Run2016BtoF': [
                'DoubleMuon_crab_Run2016B-17Jul2018_ver2-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016C-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016D-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016E-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016F-17Jul2018-v1_data_Run2016_DoubleMuon',
            ],
            'DoubleMuon_Run2016GtoH': [
                'DoubleMuon_crab_Run2016G-17Jul2018-v1_data_Run2016_DoubleMuon',
                'DoubleMuon_crab_Run2016H-17Jul2018-v1_data_Run2016_DoubleMuon'
            ],
            'DoubleMuon_Run2017': [
                'DoubleMuon_crab_Run2017B-31Mar2018-v1_data_Run2017_DoubleMuon',
                'DoubleMuon_crab_Run2017C-31Mar2018-v1_data_Run2017_DoubleMuon',
                'DoubleMuon_crab_Run2017D-31Mar2018-v1_data_Run2017_DoubleMuon',
                'DoubleMuon_crab_Run2017E-31Mar2018-v1_data_Run2017_DoubleMuon',
                'DoubleMuon_crab_Run2017F-31Mar2018-v1_data_Run2017_DoubleMuon'
            ],
            'DoubleMuon_Run2018': [
                'DoubleMuon_crab_Run2018A-17Sep2018-v2_data_Run2018_DoubleMuon',
                'DoubleMuon_crab_Run2018B-17Sep2018-v1_data_Run2018_DoubleMuon',
                'DoubleMuon_crab_Run2018C-17Sep2018-v1_data_Run2018_DoubleMuon',
                'DoubleMuon_crab_Run2018D-PromptReco-v2_data_Run2018_DoubleMuon'
            ]
        })
    elif args.version == 'run2ul':
        yeardict = ({
            'DoubleMuon_Run2016PreVFP': [
                'DoubleMuon_crab_Run2016B-ver2_HIPM_UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016C-HIPM_UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016D-HIPM_UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016E-HIPM_UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016F-HIPM_UL2016_MiniAODv2-v1'
            ],
            'DoubleMuon_Run2016PostVFP': [
                'DoubleMuon_crab_Run2016F-UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016G-UL2016_MiniAODv2-v1',
                'DoubleMuon_crab_Run2016H-UL2016_MiniAODv2-v2'
            ],
            'DoubleMuon_Run2017': [
                'DoubleMuon_crab_Run2017B-UL2017_MiniAODv2-v1',
                'DoubleMuon_crab_Run2017C-UL2017_MiniAODv2-v1',
                'DoubleMuon_crab_Run2017D-UL2017_MiniAODv2-v1',
                'DoubleMuon_crab_Run2017E-UL2017_MiniAODv2-v2',
                'DoubleMuon_crab_Run2017F-UL2017_MiniAODv2-v1'
            ],
            'DoubleMuon_Run2018': [
                'DoubleMuon_crab_Run2018A-UL2018_MiniAODv2-v1_data_doublemuon',
                'DoubleMuon_crab_Run2018B-UL2018_MiniAODv2-v1_data_doublemuon',
                'DoubleMuon_crab_Run2018C-UL2018_MiniAODv2-v1_data_doublemuon',
                'DoubleMuon_crab_Run2018D-UL2018_MiniAODv2-v1_data_doublemuon'
            ]
        })
    elif args.version=='run3':
        yeardict = ({
            'Run2022preEE': [
                'DoubleMuon_Run2022B-22Sep2023-v1',
                'DoubleMuon_Run2022C-22Sep2023-v1',
                'Muon_Run2022C-22Sep2023-v1',
                'Muon_Run2022D-22Sep2023-v1'
            ],
            'Run2022postEE': [
                '*_Run2022E-22Sep2023-v1',
                '*_Run2022F-22Sep2023-v2',
                '*_Run2022G-22Sep2023-v1'
            ],
            'Run2022combined': [
                'DoubleMuon_Run2022B-22Sep2023-v1',
                'DoubleMuon_Run2022C-22Sep2023-v1',
                'Muon_Run2022C-22Sep2023-v1',
                'Muon_Run2022D-22Sep2023-v1',
                '*_Run2022E-22Sep2023-v1',
                '*_Run2022F-22Sep2023-v2',
                '*_Run2022G-22Sep2023-v1'
            ],
            'Run2023preBPix': [
                'Muon0_Run2023B-22Sep2023-v1',
                'Muon0_Run2023C-22Sep2023_v1-v1',
                'Muon0_Run2023C-22Sep2023_v2-v1',
                'Muon0_Run2023C-22Sep2023_v3-v1',
                'Muon0_Run2023C-22Sep2023_v4-v1',
                'Muon1_Run2023B-22Sep2023-v1',
                'Muon1_Run2023C-22Sep2023_v1-v1',
                'Muon1_Run2023C-22Sep2023_v2-v1',
                'Muon1_Run2023C-22Sep2023_v3-v1',
                'Muon1_Run2023C-22Sep2023_v4-v2'
            ],
            'Run2023postBPix': [
                'Muon0_Run2023D-22Sep2023_v1-v1',
                'Muon0_Run2023D-22Sep2023_v2-v1',
                'Muon1_Run2023D-22Sep2023_v1-v1',
                'Muon1_Run2023D-22Sep2023_v2-v1'
            ],
            'Run2023combined': [
                'Muon0_Run2023B-22Sep2023-v1',
                'Muon0_Run2023C-22Sep2023_v1-v1',
                'Muon0_Run2023C-22Sep2023_v2-v1',
                'Muon0_Run2023C-22Sep2023_v3-v1',
                'Muon0_Run2023C-22Sep2023_v4-v1',
                'Muon1_Run2023B-22Sep2023-v1',
                'Muon1_Run2023C-22Sep2023_v1-v1',
                'Muon1_Run2023C-22Sep2023_v2-v1',
                'Muon1_Run2023C-22Sep2023_v3-v1',
                'Muon1_Run2023C-22Sep2023_v4-v2',
                'Muon0_Run2023D-22Sep2023_v1-v1',
                'Muon0_Run2023D-22Sep2023_v2-v1',
                'Muon1_Run2023D-22Sep2023_v1-v1',
                'Muon1_Run2023D-22Sep2023_v2-v1'
            ],
            # per-era merges (names as in mcvsdata_getfiles.py::datadirdict)
            'Run2022C-22Sep2023-v1': [
                'DoubleMuon_Run2022C-22Sep2023-v1',
                'Muon_Run2022C-22Sep2023-v1',
            ],
            'Run2023B-22Sep2023-v1': [
                'Muon0_Run2023B-22Sep2023-v1',
                'Muon1_Run2023B-22Sep2023-v1',
            ],
            'Run2023C-22Sep2023-v1': [
                'Muon0_Run2023C-22Sep2023_v1-v1',
                'Muon0_Run2023C-22Sep2023_v2-v1',
                'Muon0_Run2023C-22Sep2023_v3-v1',
                'Muon0_Run2023C-22Sep2023_v4-v1',
                'Muon1_Run2023C-22Sep2023_v1-v1',
                'Muon1_Run2023C-22Sep2023_v2-v1',
                'Muon1_Run2023C-22Sep2023_v3-v1',
                'Muon1_Run2023C-22Sep2023_v4-v2',
            ],
            'Run2023D-22Sep2023-v1': [
                'Muon0_Run2023D-22Sep2023_v1-v1',
                'Muon0_Run2023D-22Sep2023_v2-v1',
                'Muon1_Run2023D-22Sep2023_v1-v1',
                'Muon1_Run2023D-22Sep2023_v2-v1',
            ],
            'Run2024': [
                'Muon0_Run2024C-MINIv6NANOv15-v1',
                'Muon0_Run2024D-MINIv6NANOv15-v1',
                'Muon0_Run2024E-MINIv6NANOv15-v1',
                'Muon0_Run2024F-MINIv6NANOv15-v1',
                'Muon0_Run2024G-MINIv6NANOv15-v1',
                'Muon0_Run2024H-MINIv6NANOv15-v1',
                'Muon0_Run2024I-MINIv6NANOv15-v1',
                'Muon0_Run2024I-MINIv6NANOv15_v2-v1',
                'Muon1_Run2024C-MINIv6NANOv15-v1',
                'Muon1_Run2024D-MINIv6NANOv15-v1',
                'Muon1_Run2024E-MINIv6NANOv15-v1',
                'Muon1_Run2024F-MINIv6NANOv15-v1',
                'Muon1_Run2024G-MINIv6NANOv15-v2',
                'Muon1_Run2024H-MINIv6NANOv15-v2',
                'Muon1_Run2024I-MINIv6NANOv15-v1',
                'Muon1_Run2024I-MINIv6NANOv15_v2-v1',
            ],
            'Run2024C-MINIv6NANOv15': [
                'Muon0_Run2024C-MINIv6NANOv15-v1',
                'Muon1_Run2024C-MINIv6NANOv15-v1',
            ],
            'Run2024D-MINIv6NANOv15': [
                'Muon0_Run2024D-MINIv6NANOv15-v1',
                'Muon1_Run2024D-MINIv6NANOv15-v1',
            ],
            'Run2024E-MINIv6NANOv15': [
                'Muon0_Run2024E-MINIv6NANOv15-v1',
                'Muon1_Run2024E-MINIv6NANOv15-v1',
            ],
            'Run2024F-MINIv6NANOv15': [
                'Muon0_Run2024F-MINIv6NANOv15-v1',
                'Muon1_Run2024F-MINIv6NANOv15-v1',
            ],
            'Run2024G-MINIv6NANOv15': [
                'Muon0_Run2024G-MINIv6NANOv15-v1',
                'Muon1_Run2024G-MINIv6NANOv15-v2',
            ],
            'Run2024H-MINIv6NANOv15': [
                'Muon0_Run2024H-MINIv6NANOv15-v1',
                'Muon1_Run2024H-MINIv6NANOv15-v2',
            ],
            'Run2024I-MINIv6NANOv15': [
                'Muon0_Run2024I-MINIv6NANOv15-v1',
                'Muon0_Run2024I-MINIv6NANOv15_v2-v1',
                'Muon1_Run2024I-MINIv6NANOv15-v1',
                'Muon1_Run2024I-MINIv6NANOv15_v2-v1',
            ],
            'Run2025': [
                'Muon0_Run2025B-PromptReco-v1',
                'Muon0_Run2025C-PromptReco-v2',
                'Muon0_Run2025C-PromptReco-v1',
                'Muon0_Run2025D-PromptReco-v1',
                'Muon0_Run2025E-PromptReco-v1',
                'Muon0_Run2025F-PromptReco-v1',
                'Muon0_Run2025F-PromptReco-v2',
                'Muon0_Run2025G-PromptReco-v1',
                'Muon1_Run2025B-PromptReco-v1',
                'Muon1_Run2025C-PromptReco-v2',
                'Muon1_Run2025C-PromptReco-v1',
                'Muon1_Run2025D-PromptReco-v1',
                'Muon1_Run2025E-PromptReco-v1',
                'Muon1_Run2025F-PromptReco-v1',
                'Muon1_Run2025F-PromptReco-v2',
                'Muon1_Run2025G-PromptReco-v1',
            
            ],
            'Run2025B-PromptReco': [
                'Muon0_Run2025B-PromptReco-v1',
                'Muon1_Run2025B-PromptReco-v1',
            
            ],
            'Run2025C-PromptReco': [
                'Muon0_Run2025C-PromptReco-v2',
                'Muon0_Run2025C-PromptReco-v1',
                'Muon1_Run2025C-PromptReco-v2',
                'Muon1_Run2025C-PromptReco-v1',
            
            ],
            'Run2025D-PromptReco': [
                'Muon0_Run2025D-PromptReco-v1',
                'Muon1_Run2025D-PromptReco-v1',
            
            ],
            'Run2025E-PromptReco': [
                'Muon0_Run2025E-PromptReco-v1',
                'Muon1_Run2025E-PromptReco-v1',
            
            ],
            'Run2025F-PromptReco': [
                'Muon0_Run2025F-PromptReco-v1',
                'Muon0_Run2025F-PromptReco-v2',
                'Muon1_Run2025F-PromptReco-v1',
                'Muon1_Run2025F-PromptReco-v2',
            
            ],
            'Run2025G-PromptReco': [
                'Muon0_Run2025G-PromptReco-v1',
                'Muon1_Run2025G-PromptReco-v1',
            
            ],
            'Run2026': [
                'Muon0_Run2026A-PromptReco-v1',
                'Muon0_Run2026B-PromptReco-v1',
                'Muon0_Run2026D-PromptReco-v1',
                'Muon1_Run2026A-PromptReco-v1',
                'Muon1_Run2026B-PromptReco-v1',
                'Muon1_Run2026D-PromptReco-v1',
                'Muon2_Run2026A-PromptReco-v1',
                'Muon2_Run2026B-PromptReco-v1',
                'Muon2_Run2026D-PromptReco-v1',
                'Muon3_Run2026A-PromptReco-v1',
                'Muon3_Run2026B-PromptReco-v1',
                'Muon3_Run2026D-PromptReco-v1',
            ],
            'Run2026A-PromptReco': [
                'Muon0_Run2026A-PromptReco-v1',
                'Muon1_Run2026A-PromptReco-v1',
                'Muon2_Run2026A-PromptReco-v1',
                'Muon3_Run2026A-PromptReco-v1',
            ],
            'Run2026B-PromptReco': [
                'Muon0_Run2026B-PromptReco-v1',
                'Muon1_Run2026B-PromptReco-v1',
                'Muon2_Run2026B-PromptReco-v1',
                'Muon3_Run2026B-PromptReco-v1',
            ],
            'Run2026D-PromptReco': [
                'Muon0_Run2026D-PromptReco-v1',
                'Muon1_Run2026D-PromptReco-v1',
                'Muon2_Run2026D-PromptReco-v1',
                'Muon3_Run2026D-PromptReco-v1',
            ],
        })


    # Merge in a temporary directory on local disk, then copy the result to the output directory
    # and verify the copy (hadd writing straight onto /pnfs occasionally gave corrupt files, see CLAUDE.md).
    # Unless --nodedup is given, every input file is first copied without duplicate events
    # (dedupv0.py; CRAB 'rescheduled' jobs left duplicated events in some datasets). Duplicates come
    # from a single CRAB task, so they are always within one per-PD input file.
    workdir = tempfile.mkdtemp(prefix='mergeeras_', dir=os.environ.get('TMPDIR'))
    deduped = {}        # input file -> deduplicated copy (inputs are shared between merge targets)
    try:
        for yeardir, eradirs in yeardict.items():
            yeardir     = os.path.join(args.filedir, yeardir)
            outputfile  = os.path.join(yeardir, args.outputfile)
            if os.path.exists(outputfile) and not args.force:
                print('WARNING: {} exists, skipping it (use -f to overwrite).'.format(outputfile))
                continue
            # find input files (same glob as before: '<eradir>*/*.root')
            inputfiles  = []
            missing     = []
            for eradir in eradirs:
                files   = sorted(glob.glob('{}*/*.root'.format(os.path.join(args.filedir, eradir))))
                if len(files)==0: missing.append(eradir)
                inputfiles += files
            if len(missing)>0:
                print('ERROR: no input files for {} (in {}); not merging {}.'.format(missing, args.filedir, outputfile))
                continue
            # remove duplicate events (files without duplicates are used as they are)
            if not args.nodedup:
                for f in inputfiles:
                    if f in deduped: continue
                    ndup = dedupv0.count_duplicates(f)
                    if ndup is None:
                        raise Exception('ERROR: no nimloth tree in {}, cannot check for duplicates'.format(f))
                    if ndup==0:
                        deduped[f] = f
                        print('dedup {}: no duplicate events'.format(f))
                    else:
                        deduped[f] = os.path.join(workdir, 'dedup_{}.root'.format(len(deduped)))
                        dedupv0.dedup_file(f, deduped[f])
                inputfiles = [deduped[f] for f in inputfiles]
            # merge locally, then copy and verify
            merged      = os.path.join(workdir, 'merged.root')
            cmd         = ['hadd', '-f', merged] + inputfiles
            if subprocess.call(cmd)!=0:
                raise Exception('ERROR: hadd failed for {}'.format(outputfile))
            if not os.path.exists(yeardir): os.makedirs(yeardir)
            for attempt in range(3):
                # /pnfs (dCache) files cannot be overwritten in place: remove the old one first
                # (only reached with -f or on a retry, see the check above)
                if os.path.exists(outputfile): os.remove(outputfile)
                shutil.copyfile(merged, outputfile)
                if filecmp.cmp(merged, outputfile, shallow=False): break
                print('WARNING: copy of {} does not match (attempt {}), retrying.'.format(outputfile, attempt+1))
            else:
                os.remove(outputfile)
                raise Exception('ERROR: could not copy merged file to {}'.format(outputfile))
            os.remove(merged)
            print('Merged {} input files into {}'.format(len(inputfiles), outputfile))
    finally:
        shutil.rmtree(workdir, ignore_errors=True)

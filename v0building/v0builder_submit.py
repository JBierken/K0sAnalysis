########################################################
# Python script to prepare and submit V0 building jobs #
########################################################
# note: the entire folder structure in inputdir will be copied to output dir.


# import external modules
import os
import sys
import argparse
from six.moves import input
# import framework modules
sys.path.append('../tools')
import condortools as ct
CMSSW = '/user/jbierken/CMSSW_15_0_17'
import listtools as lt
import sampletools as st


# read command line arguments
parser = argparse.ArgumentParser( description = 'Perform V0 candidate selection' )
parser.add_argument(    '-i',   '--inputdir',                       required=True, type=os.path.abspath)
parser.add_argument(    '-o',   '--outputdir',                      required=True, type=os.path.abspath)
parser.add_argument(    '-s',   '--selection',  default='legacy')
parser.add_argument(            '--transfer',   default=False,      action='store_true')
parser.add_argument(            '--runmode',    default='condor',   choices=['local', 'condor'])
parser.add_argument(            '--samples',    default=None,       nargs='+',
                        help='only process input subdirectories whose relative path contains one of these strings'
                            +' (output subdirectories of other samples are then left untouched)')
parser.add_argument(            '--mind0sig',   default=0.,         type=float,
                        help='passed to v0builder.py: minimum d0/sigma(d0) of both tracks (0 = no cut);'
                            +' needs ntuples with the _V0D0BS* branches')
args = parser.parse_args()

# check selection name
allowed_selections  = [
                        'legacy',
                    ]
if args.selection not in allowed_selections:
    raise Exception('ERROR: selection '+args.selection+' not recognized.')

# check if input directory exists
if not os.path.exists(args.inputdir):
    print('### ERROR ###: input directory '+args.inputdir+' does not seem to exist')
    sys.exit()

# gather input files
inputfiles          = {}
ninputfiles         = 0
# loop over input directory
for root,dirs,files in os.walk(args.inputdir):
    for dirname in dirs:
        dirname     = os.path.join(root,dirname)
        flist       = [f for f in os.listdir(dirname) if f[-5:]=='.root']
        reldir      = os.path.relpath(dirname,args.inputdir)
        if args.samples is not None and not any(x in reldir for x in args.samples): continue
        if len(flist)>0: 
            inputfiles[reldir] = sorted(flist)
            ninputfiles += len(flist)

# print input files and ask for confirmation
print('found following input files:')
for dirname in sorted(inputfiles.keys()):
    print('    '+dirname)
    for f in inputfiles[dirname]:
        print('        '+f)
print('total number of files: {}'.format(ninputfiles))
print('Continue (y/n)?')
go                  = input()
if not go=='y':
    sys.exit()

workdir             = os.getcwd()
cmds                = []
# loop over input directories
for indirname in sorted(inputfiles.keys()):
    outdirname      = os.path.join(args.outputdir, indirname)
    # clean outputdir if it exists, else create it
    if os.path.exists(outdirname):
        os.system('rm -r '+outdirname)
    os.makedirs(outdirname)
    # loop over input files
    for inputfile in inputfiles[indirname]:
        outputfile  = os.path.join(outdirname,inputfile.replace('.root','_selected.root'))
        inputfile   = os.path.join(args.inputdir,indirname,inputfile)
        # make command
        cmd = 'python3 v0builder.py'
        cmd += ' -i {}'.format(inputfile)
        cmd += ' -o {}'.format(outputfile)
        cmd += ' -s {}'.format(args.selection)
        if args.transfer: cmd += ' --transfer'
        if args.mind0sig>0: cmd += ' --mind0sig {}'.format(args.mind0sig)
        cmds.append(cmd)

# submit jobs
if args.runmode=='local':
    for cmd in cmds:
        print(      cmd)
        os.system(  cmd)
elif args.runmode=='condor':
    store_dir = CMSSW + '/src/K0sAnalysis/log_automatic_jobs/'
    # 2 GB: the chunked v0builder peaks at ~0.85 GB (10k-entry chunks), leave headroom.
    # A job normally takes a few minutes; hold it if it hangs (e.g. on /pnfs I/O) for an hour.
    ct.submitCommandsAsCondorCluster(store_dir + 'cjob_v0builder', cmds, cmssw_version=CMSSW, mem=2048,
                                     extra=ct.stallHoldLines(hours=1))

##############################################################################################
# Subset of config_ksvars.py and config_ks2dvars.py for the legacy vs adaptive fit comparison #
##############################################################################################
# (analysis/compare_fitstrategies.py, metrics M1-M4). Only what the comparison needs:
#   - variables: Delta_2D (1D) and Delta_2D vs pT, eta, phi (2D), all binnings of the originals;
#   - background mode: sideband only (bkgdefault does no mass fit, so both strategies are equal);
#   - normalization: range only (the mass fits do not depend on the normalization mode).
# Taken from the original configs at import, so binnings stay in sync with them.
# Run once per strategy, into separate output directories, e.g.
#   python3 mcvsdata_submit.py -i <filedir> -v run3 -c config_fitcompare.py -o <base>/legacyFit/fitcompare \
#       --fitstrategy legacy --runmode condor -e <periods>
import copy
from config_ksvars import config as config_ksvars
from config_ks2dvars import config as config_ks2dvars

VARIABLES = [(config_ksvars, 'rpv'),
             (config_ks2dvars, 'rpv_vs_pt'),
             (config_ks2dvars, 'rpv_vs_eta'),
             (config_ks2dvars, 'rpv_vs_phi')]

config = {}
for source, name in VARIABLES:
    var = copy.deepcopy(source[name])
    var['bkgmodes'] = {k: v for k, v in var['bkgmodes'].items() if k == 'bkgsideband'}
    var['normalization'] = {k: v for k, v in var['normalization'].items() if k == 'normrange'}
    config[name] = var

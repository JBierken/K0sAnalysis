###################################################
# Remove duplicate events from a V0 (selected.root) file #
###################################################
# Some CRAB tasks with Automatic splitting left the output of 'rescheduled' jobs on disk while
# their lumis were also processed by tail jobs, so the same events appear twice in the ntuples
# (and therefore in the skims and V0 files). See CLAUDE.md.
#
# This copies a V0 file and drops repeated events from every tree. An event is identified by
# (_runNb, _eventNb). Trees can have several entries per event (celeborn: muons, laurelin/telperion:
# V0s); the entries of one copy of an event are contiguous, so an entry is kept if its event was
# not seen before, or if it continues the block of entries that is currently being kept.
# Histograms and other non-tree objects are copied unchanged (note: e.g. nVertices in data still
# counts the duplicated events; it is not used for the analysis).
#
# Usage: python3 dedupv0.py <input.root> <output.root>

import sys
import ROOT

ROOT.gROOT.SetBatch(True)

_DECLARED = False
def _declare():
    global _DECLARED
    if _DECLARED: return
    ROOT.gInterpreter.Declare('''
    #include <unordered_set>
    #include <vector>
    #include <stdexcept>
    namespace dedupv0 {
      struct Filter {
        std::unordered_set<ULong64_t> seen;
        ULong64_t last = 0;
        bool haslast = false, lastkept = false;
        ULong64_t nkept = 0, ndropped = 0;
        bool operator()(ULong64_t run, ULong64_t evt) {
          if (run >= (1ULL<<20) || evt >= (1ULL<<44)) throw std::runtime_error("dedupv0: run or event number out of range for the event key");
          const ULong64_t key = (run << 44) | evt;
          if (!(haslast && key == last)) {
            haslast  = true;
            last     = key;
            lastkept = seen.insert(key).second;
          }
          if (lastkept) ++nkept; else ++ndropped;
          return lastkept;
        }
      };
      std::vector<Filter> filters;
      int newFilter() { filters.emplace_back(); return filters.size()-1; }
    }
    ''')
    _DECLARED = True


def count_duplicates(infile, treename='nimloth'):
    ### number of repeated events in the event-level tree (one entry per copy of an event).
    # Fast check, so that files without duplicates can be used as they are.
    import numpy as np
    import uproot
    with uproot.open(infile) as f:
        if treename not in f: return None
        a   = f[treename].arrays(['_runNb', '_eventNb'], library='np')
    key     = (a['_runNb'].astype(np.uint64) << np.uint64(44)) | a['_eventNb'].astype(np.uint64)
    return int(len(key) - len(np.unique(key)))


def dedup_file(infile, outfile, verbose=True):
    ### copy infile to outfile without duplicate events; returns {treename: (kept, dropped)}
    _declare()
    # entries must be processed in order (block logic), so no implicit multi-threading
    if ROOT.IsImplicitMTEnabled(): ROOT.DisableImplicitMT()
    fin     = ROOT.TFile.Open(infile)
    if not fin or fin.IsZombie(): raise Exception('ERROR: cannot open {}'.format(infile))
    # GetListOfKeys lists every cycle of an object (e.g. 'telperion;1' and 'telperion;2');
    # use each name once, fin.Get(name) returns the latest cycle
    keys    = []
    for k in fin.GetListOfKeys():
        if (k.GetName(), k.GetClassName()) not in keys: keys.append((k.GetName(), k.GetClassName()))
    trees   = [n for n,c in keys if c=='TTree']
    others  = [n for n,c in keys if c!='TTree']
    result  = {}
    mode    = 'RECREATE'
    for t in trees:
        tree    = fin.Get(t)
        branches = [b.GetName() for b in tree.GetListOfBranches()]
        if tree.GetEntries()==0 or not ('_runNb' in branches and '_eventNb' in branches):
            # nothing to deduplicate: copy the tree as is
            fout    = ROOT.TFile.Open(outfile, mode)
            fout.cd(); copy = tree.CloneTree(-1, 'fast'); copy.Write(); fout.Close()
            result[t] = (int(tree.GetEntries()), 0)
        else:
            i       = ROOT.dedupv0.newFilter()
            df      = ROOT.RDataFrame(t, infile)
            opts    = ROOT.RDF.RSnapshotOptions(); opts.fMode = mode
            df.Filter('dedupv0::filters[{}](_runNb, _eventNb)'.format(i)).Snapshot(t, outfile, branches, opts)
            f       = ROOT.dedupv0.filters[i]
            result[t] = (int(f.nkept), int(f.ndropped))
            if result[t][0]+result[t][1] != tree.GetEntries():
                raise Exception('ERROR: dedup of tree {} in {} processed {} of {} entries'.format(
                    t, infile, result[t][0]+result[t][1], tree.GetEntries()))
            f.seen.clear()
        mode    = 'UPDATE'
    # copy histograms and other objects
    fout    = ROOT.TFile.Open(outfile, mode)
    for n in others:
        obj = fin.Get(n); fout.cd(); obj.Write(n)
    fout.Close(); fin.Close()
    if verbose:
        msg = ', '.join('{} {}/{}'.format(t, d, k+d) for t,(k,d) in result.items())
        print('dedup {}: dropped (duplicates/entries) {}'.format(infile, msg))
    return result


if __name__=='__main__':
    if len(sys.argv)!=3:
        print('Usage: python3 dedupv0.py <input.root> <output.root>'); sys.exit(1)
    dedup_file(sys.argv[1], sys.argv[2])

# Tree key

Numeric prefixes 1–5 denote ATP, EF, Leu/Val, SRP, Tyr/Trp. Each tip ends in its copy number. LG and LG+C20 are the new fixed-topology analyses. Occupied masks retain at least four fifths of both copies per column. Pairs prunes to taxa with both copies. NNI labels indicate local-search output from an initial topology. See S21.

Unprefixed names denote recovered elongation-factor fits. The file fixed is the archived tree used for the major mixture series. Newick lengths are expected amino acid substitutions per site. Starting trees can be supplied without branch lengths. Scoring extracts a copy edge by membership, so the printed leftmost taxon has no special status. The two means are ordered by copy suffix. Structural mask aliases are the subset field in S4. Each fitted tree can be parsed using Bio.Phylo.

Use S34 for the unambiguous mapping of each training or full fit to its stored Newick. The profile and fold subfolders contain the additional full trees and the 75 training trees respectively. S44 checks the four domain-by-copy splits against these trees.

## EF robustness bundle

EF_robustness.nwk contains 48 additional unique EF trees. S50 gives their one-based line numbers and SHA-256 digests. Read a single line as an unrooted tree. Ascertain the copy bipartition and four groups before interpreting the edge. An unconstrained search tree does not supply a new historical rooting. Run python ef_robustness.py check from the root for the portable test.

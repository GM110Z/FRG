| Script | What it does |
|---|---|
| `FRGitect.py` | Scans proteins against Pfam-A, groups FRG homologues by domain architecture, selects one representative per group and draws domain box plots. |
| `icarus.py` | Runs cblaster to search RefSeq assemblies for recurring FRG gene neighbourhoods. |
| `frg_tree_current.R` | Midpoint-roots the expanded 9,434-tip IQ-TREE tree and plots it with stars marking the historical candidates and EfaFRG reference. |
| `plot_stephen_synthesized_subtree.R` | Plots a scaled subtree containing EfaFRG and the six homologues selected for synthesis, excluding LRS4. |
| `frg_extended_region_analysis.py` | Recreates the EfaFRG coverage and conservation figure, including the tree-ordered heatmap and candidate panel. |
| `plot_all_architectures.R` | Plots Pfam domain architectures as a ring around the full tree or a specified subtree. |

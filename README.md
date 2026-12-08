# Chromatin regulators as transcriptional modifiers across biological kingdoms: analysis code

Analysis code for the human-cell screens, the antibody-staining experiments, the essential-gene screen and the H3K27ac ChIP-seq experiments.
The code for the *N. benthamiana* and *S. cerevisiae* experiments is in https://github.com/shih-lab/plants-yeast_chromatin-regulator_analysis

| Folder | Analysis | Figures |
|---|---|---|
| `human-screen/` | Arrayed screen in HEK293T reporter cells | Fig. 3D-F, Fig. 4A,B,D-G, Supp. Fig. 1 |
| `antibody-staining/` | Single-cell CD55 and CD81 antibody staining and heatmap | Fig. 4H,I, Supp. Fig. 2 |
| `essential-gene-screen/` | Pooled CRISPR essential-gene screen in K-562 cells | Fig. 5E,G-J, Supp. Figs. 3,4 |
| `chip-seq/` | H3K27ac ChIP-seq pipeline and plots (see `chip-seq/README.md`) | Fig. 5M, Supp. Fig. 6 |

`human-screen/` and `antibody-staining/` read the function of each CR and the construct names used in the data files from Supplementary Table 1 (columns "Function" and "Construct name(s) used in the data files"); save it as `Supplementary Table 1. CR sequences.xlsx` next to those notebooks.

Each notebook lists its input files in the "Parameters" cell and ends with a cell that checks its results against the numbers reported in the paper.
To run a notebook, install Python 3.10 or newer with `pandas`, `numpy`, `matplotlib`, `seaborn`, `scipy`, `openpyxl` and `jupyter` (plus `matplotlib-venn` for the essential-gene screen),
put the input files next to the notebook, and run it from top to bottom.

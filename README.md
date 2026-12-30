# DIDO3 chromatin analysis

Analysis code for the genome-wide and 3D-genome parts of

> Pons T\*, Serra F\*, Fütterer A, van Wely KHM, Pazos F, Pacios C, Cayuela López A, Sorzano COS, Valencia A, Martínez-A C.
> *Genome-wide analysis shows DIDO3 binding at active chromatin and topological boundaries in mouse stem cells.*
> bioRxiv 10.1101/2021.09.27.462041 (\* equal contribution)

![Graphical abstract](figures/graphical_abstract.png)

The code was written by François Serra between 2019 and 2021 at the Barcelona Supercomputing Center. It is published here as it was run, with its original outputs embedded in the notebooks. It was recovered from a backup in December 2026; part of the intermediate data could not be recovered (see "What can be re-run").

## Contents

| Path | What it does | Manuscript item |
|---|---|---|
| `notebooks/01_gene_table_and_TSS_profiles.ipynb` | Builds the gene table (expression change in DIDO3ΔE16, distance to each ChIP-seq mark) and plots mark density around TSSs against a random expectation | Supplementary Figure S4 |
| `notebooks/02_aggregate_peak_analysis.ipynb` | Builds coordinate pairs and analyses aggregate peak analysis (APA) outputs: centre versus periphery test | Figure 4D |
| `notebooks/03a_mark_overlaps_binned.ipynb` | Multi-way overlaps between DIDO3, RNAPII, CTCF, PRC2 and histone marks in 1 kb bins, against randomised bins | Not shown (alternative to Figure 2A) |
| `notebooks/03b_mark_overlaps_pairwise_distance.ipynb` | Pairwise overlaps: peaks within 1 kb of each other, against randomised positions | Not shown (alternative to Figure 2A) |
| `notebooks/03c_mark_overlaps_pairwise_peak_overlap.ipynb` | Pairwise overlaps using real peak widths, against randomised positions | Overlap counts quoted in Results with Figure 2A (e.g. 2,269 of 2,888 DIDO3 peaks overlap RPB1) |
| `notebooks/03d_mark_overlaps_promoters_intergenic.ipynb` | Same overlaps split into promoters and intergenic regions | Figure 2A, networks (all, promoter and intergenic marks) |
| `notebooks/04_compartments_loops_TADs.ipynb` | A/B compartments, loop classes and mark position around loop anchors and TAD borders, with randomised controls | Figure 3A–B (loops), 3C (TAD borders), 3D–E (compartments) |
| `scripts/randomize_overlaps_*.py` | The randomisations behind notebooks 03a to 03d, one script per notebook (plus an earlier 10 kb version). Each takes a seed as its argument. | Figure 2A (significance of the network edges) |
| `scripts/split_genomic_matrix.py` | Helper to split a TADbit genomic matrix | None (helper) |
| `data/input/` | Peak files, annotation and expression tables used as input | Supplementary File 1 (`expression/`), Supplementary File 2 (`chipseq/DIDO3_peaks_ChIPseeker_annotation.tsv`) |
| `data/processed/` | Tables produced by notebook 01 and read by the others | Intermediate; feeds Figures 2A, 3, 4D and Supplementary Figure S4 |
| `data/apa/output/` | APA matrices (text) for 48 comparisons in mESC and MEF, read by notebook 02 | Figure 4C (`mESC_all_VS_H3K36me3.txt`) and 4D |
| `results/randomizations/` | Outputs of the randomisation scripts, one archive per script | Figure 2A (`promoters_intergenic.tar.gz`) |
| `hic_processing/` | TADbit job histories (every command parameter) and the compartment tables for the three Hi-C datasets | Appendix 1 (Hi-C data processing); the Hi-C processing behind Figures 3 and 4B–D |
| `figures/` | Plots as produced in 2021 | Unassembled panels of Figures 3A–B and 4D; graphical abstract |
| `exploratory/`, `legacy/` | Analyses that are not in the manuscript, and earlier versions kept for the record | None |

Figure and table numbers follow the eLife submission. Three manuscript items that rest on these data have no code here: the percentages table in Figure 2A and Supplementary Table S2 come from ChIPseeker (run by T. Pons); the polar plot in Figure 4C was drawn with `meta_waffle`; the code for the bar chart in Figure 4B (peaks per A/B compartment at 50 kb) is not in this repository.

Notebooks and scripts use paths relative to their own folder, so run them from `notebooks/` or `scripts/`.

## Data sources

| Data | Accession |
|---|---|
| HA-DIDO3 ChIP-seq peaks | GSE85028 (SubSeries of GSE85029; Fütterer et al. 2017) |
| RNAPII (Rpb1), H3K36me3, H3K4me3, H3K27ac, H3K27me3, CTCF, Ring1B, Suz12 peaks | GSM2645517, GSM2645511, GSM2645495, GSM2645513, GSM2645497, GSM2645515, GSM2645509, GSM2645507 (lifted to mm10) |
| PRC2 ChIA-PET | GSE120393 |
| RNA-seq, DIDO3 vs DIDO3ΔE16 ESC | GSE152346 |
| Hi-C mESC | GSE99530 |
| Hi-C MEF | GSE121087, GSE115983 |

## What can be re-run

| Analysis | Status |
|---|---|
| Gene table and binding around TSS (notebook 01) | All inputs included. |
| Mark overlaps (notebooks 03a to 03d) | Inputs and the randomisation outputs are included (extract the archives in `results/randomizations/`). Re-running the randomisations needs the mouse genome FASTA, see `data/genome/`. |
| APA analysis (notebook 02) | APA matrices included. Recomputing them needs the Hi-C data reprocessed and `meta_waffle` (see Software). |
| Compartments (notebook 04) | Compartment tables included for mESC, MEF and iPS. |
| Loops and TAD borders (notebook 04) | Not re-runnable from this repository. The loop calls and most TAD calls were not recovered. They must be regenerated from the Hi-C reads with the parameters in `hic_processing/`. |
| Hi-C mapping, filtering, normalisation | Not included (large files, not recovered). Parameters are in `hic_processing/tadbit_jobs_*.tsv`. |

No analysis has been re-executed since 2021. Nothing here has been tested against current versions of the dependencies.

## Known limitations

- Files were renamed and paths made relative when the repository was assembled in 2026. The code was otherwise left as written. The paths were checked to resolve, but the notebooks were not re-executed after the change.
- The outputs embedded in the notebooks date from 2021. Some warnings in them show paths from the original machine.
- Software versions were not recorded. The notebooks ran on Python 3.7; `environment.yml` lists the packages imported, without version pins.
- The versions of prognosTF, TADbit and Mustache that were used were not recorded.
- Notebooks in `legacy/` and `exploratory/` refer to files that are not in this repository.

## Software

| Tool | Used for | Repository |
|---|---|---|
| meta_waffle (part of prognosTF) | Stacked Hi-C sub-matrices and aggregate peak analysis; `waffle-peaks.py` produced the files in `data/apa/output/` | https://github.com/fransua/prognosTF |
| TADbit | Hi-C mapping, filtering, normalisation, compartments and TADs | https://github.com/3DGenomes/TADbit |
| Mustache | Loop calling at 10 kb | https://github.com/ay-lab/mustache |
| PyRanges | Genomic interval operations in all notebooks | https://github.com/pyranges/pyranges |
| UpSetPlot | Overlap plots in notebooks 03a to 03d | https://github.com/jnothman/UpSetPlot |
| ChIPseeker | Peak annotation and overlap enrichment (run by T. Pons, outputs in `data/input/chipseq/`) | https://github.com/YuLab-SMU/ChIPseeker |
| SerUtils | Plot helpers, one legacy notebook only | https://github.com/fransua/SerUtils |

The remaining Python packages are listed in `environment.yml`.

## Licence

The code is released under the GNU General Public License v3.0 (see `LICENSE`). The data files in `data/input/` derive from the public datasets listed above and remain subject to the terms of their sources.

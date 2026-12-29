# Hi-C processing records

`tadbit_jobs_<dataset>.tsv`: every TADbit job run in the working directory (merge, normalise, segment, bin), with all parameters, exported from the TADbit `trace.db`. Mapping and filtering were run per replicate in other directories and are not in these histories.

`<sample>/<dataset>/06_segmentation/compartments_*kb/`: compartment tables (`chrN_<hash>.tsv`; start and end are bin indexes, multiply by the resolution) and eigenvectors. For MEF, TAD tables exist for three chromosomes only.

Datasets: `mESC/DiCroce_2018_mESC` (two WT replicates merged), `mEF/Gdula_2019_MEF` (four replicates merged), `iPS/Stadhouders_2018_iPS` (earlier processing with Vanilla normalisation).

Storage paths in the job histories were shortened to `/path/to/scratch/`.

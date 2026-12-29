# Data

## input/

| Path | Content | Source |
|---|---|---|
| `chipseq/DIDO3_peaks_mm10.bed` | 2,888 HA-DIDO3 ChIP-seq peaks, mm10 | GSE85028 (Fütterer et al. 2017), remapped by T. Pons |
| `chipseq/DIDO3_peaks_ChIPseeker_annotation.tsv` | ChIPseeker annotation of the DIDO3 peaks | T. Pons |
| `chipseq/<mark>_peaks_mm10_<GSM>.bed` | Public peak sets lifted to mm10 | GEO sample in the file name |
| `chipseq/PRC2_peaks_mm10_GSE120393_ChIA-PET.bed` | PRC2 ChIA-PET peaks | GSE120393 |
| `chipseq/overlaps/DIDO3_x_<mark>_overlap.bed` | DIDO3 peaks overlapping each mark, ChIPseeker-based | T. Pons |
| `expression/DIDO3dE16_vs_WT_expression_<mESC or mEF>.tsv` | Expression change in DIDO3ΔE16 versus wild type | T. Pons |
| `expression/mESC_stringtie_edgeR_differential_expression.tsv` | Differential expression in ESC (stringtie + edgeR) | T. Pons |
| `annotation/GRCm38_NCBI_genes.tsv` | Mouse gene table | NCBI |
| `annotation/mm10_knownGene_*.tsv` | Genes, promoters and transcripts | TxDb UCSC mm10 knownGene |

## processed/

Outputs of notebook 01: `peaks_<mark>.csv` (one per mark), `genes_expression_and_marks_cutoff-20kb.csv` (one row per gene, with expression change and distance to each mark) and `<mark>_pyranges_table.csv` summary tables.

## apa/output/

`<sample>_<DIDO3 subset>_VS_<mark>.txt`: stacked Hi-C sub-matrices at 5 kb, 21 x 21 bins, as written by `meta_waffle`.

## genome/

Empty. See its README.

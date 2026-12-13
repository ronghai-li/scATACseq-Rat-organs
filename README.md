# scATACseq-Rat-organs
Code and pipelines for reproducibility of 'Single-nucleus multiple-organ chromatin accessibility landscape in the adult rat' study

The code includes preprocessing, quality control, integration of scATAC-seq and scRNA-seq data, visualization, and downstream analyses such as motif enrichment, differential accessibility and across species analysis.

# Repository Structure
| File                          | Description                                           |
|-------------------------------|-------------------------------------------------------|
| **01_Functions.R**            | Custom R functions for preprocessing & QC             |
| **02_Preprocessing.R**        | Initial data preprocessing (ArchR input, filtering)   |
| **03_Annotation.R**           | Cell type annotation pipeline                         |
| **0401_Data_Convert.R**       | Data format conversion scripts                        |
| **0402_Plotting.py**          | Python plotting scripts                               |
| **05_Peak_Calling.R**         | Peak calling pipeline                                 |
| **0601_across_organs_analysis.R** | Comparative analysis across rat organs            |
| **0602_Plotting.py**          | Visualization of cross-organ results                  |
| **07_across_species_analysis.R** | Comparative analysis across species                |
| **metadata_AR.tsv**           | Metadata file (sample info, organ)                    |
| **LICENSE**                   | Open-source license (MIT)                             |
| **README.md**                 | Project documentation (this file)                     |
| **.gitignore**                | Ignore unnecessary files                              |

# Requirements

## R Environment
- **R version**: ≥ 4.3.0  

| Package         | Source        |
|-----------------|---------------|
| ArchR           | Bioconductor  |
| patchwork       | CRAN          |
| ggplot2         | CRAN          |
| dplyr           | CRAN          |
| ggrepel         | CRAN          |
| BiocGenerics    | Bioconductor  |
| Seurat          | CRAN/Bioconductor |
| ggpubr          | CRAN          |
| cowplot         | CRAN          |
| tidyr           | CRAN          |
| mclust          | CRAN          |
| gtools          | CRAN          |
| magrittr        | CRAN          |
| tidyverse       | CRAN          |
| magick          | CRAN          |
| circlize        | Bioconductor  |

---

## Python Environment
- **Python version**: ≥ 3.10  

| Package     | Install via |
|-------------|-------------|
| numpy       | pip/conda   |
| pandas      | pip/conda   |
| scanpy      | pip/conda   |
| matplotlib  | pip/conda   |
| seaborn     | pip/conda   |
| plotly      | pip/conda   |
| anndata     | pip/conda   |

# Setup

## R dependencies (install from CRAN/Bioconductor)
```r
install.packages(c("patchwork","ggplot2","dplyr","ggrepel","ggpubr",
                   "cowplot","tidyr","mclust","gtools","magrittr",
                   "tidyverse","magick"))
BiocManager::install(c("ArchR","Seurat","BiocGenerics","circlize"))
```

## Python dependencies (pip or conda)
```bash
pip install numpy pandas scanpy matplotlib seaborn plotly anndata
```

# Input / Output format
Input: raw fragments (tsv.gz), metadata (metadata_AR.tsv)

Output: ArchRProject objects, peak matrices, UMAP/TSNE plots, PDF figures

## Macrophage Chromatin Accessibility Resources

## Overview

This supplement to the adult rat snATAC-seq atlas covers 4,176 macrophage nuclei from liver (1,304), spleen (1,092), ovary (557), lung (516), heart (440) and kidney (267). All genomic coordinates refer to the rat rn6 / Rnor_6.0 assembly.

For a quick look at Csf1r, open the browser track PDFs in the locus archive. For an interactive view of this or any other locus, download the BigWig tracks.

## Downloads

Each archive includes a README and SHA-256 checksums. The matrix archives also include short R examples. You can read the exported matrices without the original ArchR project or Arrow files.

| Download | Size | Contents |
|---|---:|---|
| [Csf1r locus](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/Rat_Macrophages_Csf1r_Locus_rn6.tar.gz) | 0.20 MiB | Browser plots, heatmaps, accessibility and motif tables, and RefSeq BED files |
| [Genome-wide BigWig tracks](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/Rat_Macrophages_BigWig_rn6_10bp.tar.gz) | 367.05 MiB | One 10 bp track per organ and track metadata |
| [Peak accessibility](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/Rat_Macrophages_PeakMatrix_rn6.tar.gz) | 63.58 MiB | Sparse count matrix, consensus peaks, annotations, nucleus metadata and UMAP |
| [Motifs](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/Rat_Macrophages_Motif_JASPAR2024.tar.gz) | 34.74 MiB | chromVAR deviations, Z-scores, peak–motif matches and JASPAR 2024 profiles |

Use [MANIFEST.tsv](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/MANIFEST.tsv) to locate individual files and [SHA256SUMS.txt](https://github.com/ronghai-li/scATACseq-Rat-organs/releases/download/macrophage-atlas-v1.0.0/SHA256SUMS.txt) to verify the archives and manifest.

## Data description

The `PeakMatrix` assay contains 285,207 consensus peaks × 4,176 nuclei. ArchR 1.0.3 capped counts at four per peak per nucleus and retained them without binarization or normalization. Use `cell_id` and `peak_id` to join files. The `Clusters` column identifies the ten published macrophage subclusters. `Clusters_new` holds a separate assignment.

BED intervals are zero-based and half-open. R ranges, TSV coordinates and peak IDs are one-based and inclusive. The `source_group` field identifies the group that contributed the representative peak. Other organs may also show accessibility at that site.

The `deviations` and `z` assays contain chromVAR scores for 224 motifs across 4,176 nuclei. The logical `matches` assay records 5,632,698 predicted peak–motif pairs. Use versioned `motif_id` values to join motif annotations.

For each 10 bp BigWig tile, ArchR capped fragment-end counts at four per nucleus, pooled them by organ and scaled the total per 10,000 reads in transcription start site regions (`ReadsInTSS`). The Csf1r tables report the percentage of nuclei with detectable accessibility, mean and total capped counts, and `NormalizedCounts`. This last measure divides total capped peak counts by the organ’s summed `nFrags` and multiplies by one million.

## View Csf1r in IGV

1. Select rat rn6 and load the six extracted `.bw` files. Optionally overlay `Macrophages_ConsensusPeaks.bed.gz` from the peak archive and the exon, intron and TSS annotations from the locus archive.
2. Paste either interval below into the IGV search box. Each spans the full Csf1r gene body (RefSeq NM_001029901) plus the indicated distance on both sides.
3. For comparisons, disable per-track autoscaling and apply the same vertical range and windowing function to all six tracks.

| Flank on each side | IGV interval | Overlapping peaks |
|---|---|---:|
| 20 kb | `chr18:56,411,891-56,478,300` | 64 |
| 100 kb | `chr18:56,331,891-56,558,300` | 138 |

## Interpretation

All 16 libraries came from one adult female rat. Organ comparisons are descriptive. Neither nuclei nor libraries provide independent biological replicates for population-level inference.

A motif match indicates that a DNA sequence resembles a binding profile. It does not establish transcription factor binding. chromVAR scores measure variation in accessibility at motif sites and do not quantify transcription factor expression. These data alone cannot establish enhancer function. The precise FIRE sequence and deletion boundaries remain unverified here. No peak is designated as FIRE or as a compensatory enhancer.

## Citation and licensing

We release the study-generated macrophage data under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). We encourage users to cite Li et al. (2026), [Single-nucleus multiple-organ chromatin accessibility landscape in the adult rat](https://doi.org/10.1093/gigascience/giag013), GigaScience 15, giag013, and the [original GigaDB dataset](https://doi.org/10.5524/102800).

The repository’s MIT license covers code.

The third-party [JASPAR 2024](https://jaspar2024.elixir.no/) reference profiles are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected mouse-associated profiles and converted them to position weight matrices for scanning rat rn6. Please credit [Rauluseviciute et al. (2024)](https://doi.org/10.1093/nar/gkad1059) when using these profiles. For questions about data reuse, open a [repository issue](https://github.com/ronghai-li/scATACseq-Rat-organs/issues).

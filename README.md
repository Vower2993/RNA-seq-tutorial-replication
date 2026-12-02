# RNA-Seq Differential Expression & Functional Enrichment Replication

A structured replication of a bulk RNA-seq differential gene expression (DGE) and functional enrichment workflow in R, covering quality control, batch effect correction (`ComBat-seq`), differential expression (`DESeq2` / `edgeR`), visualization, and pathway enrichment (`clusterProfiler` / `ReactomePA`).

## Repository Structure

```text
.
├── data/
│   ├── RawCount_input.csv                      # Raw gene count matrix (12 samples)
│   └── Annotation_of_samples_12_Samples_ALL.csv # Sample metadata (Sample, Condition, Batch, Sex)
├── scripts/
│   ├── New_DEseq2_emrichment_analysis.R        # Main workflow: QC, ComBat-seq, DESeq2, ORA/GSEA
│   └── OLDE_DESEQ2_and_edgeR_DGE.R             # Reference script comparing DESeq2 and edgeR
├── docs/
│   ├── RNA-Seq-DGE.pdf                         # Rendered tutorial report
│   └── RNAseq.pdf                              # Reference slides/notes
├── results/                                    # Generated DGE result tables
├── .gitignore
└── README.md
```

## Workflow Overview

1. **Data Loading & Filtering** (`scripts/New_DEseq2_emrichment_analysis.R`)
   - Reads raw count matrix and sample metadata from `data/`.
   - Rounds counts, replaces `NA` values with `0`, and filters out lowly expressed genes (retained if expressed in >= 20% of samples).
2. **Pre-DE Quality Control & Batch Correction**
   - Generates `log2(counts + 1)` PCA plots (biplot, screeplot, pairsplot) using `PCAtools` on the top 1,000 most variable genes.
   - Applies `sva::ComBat_seq()` to adjust for batch effects while preserving `Condition` signal, and removes outlier samples (`sample_7`, `sample_8`) before re-running batch adjustment.
3. **Differential Expression Analysis (`DESeq2`)**
   - Builds `DESeqDataSetFromMatrix` with `~ Condition` on batch-adjusted counts.
   - Applies Variance Stabilizing Transformation (`vst`), inspects dispersion estimates (`plotDispEsts`), and extracts pairwise contrast results (`Condition_A` vs `Condition_B`).
   - Visualizes results with volcano plots (`EnhancedVolcano`), normalized count plots, and heatmaps (`pheatmap`), and exports results to `results/`.
4. **Functional Enrichment Analysis**
   - Performs Over-Representation Analysis (ORA) and Gene Set Enrichment Analysis (GSEA) for GO/KEGG/Reactome pathways (`clusterProfiler`, `ReactomePA`, `pathview`).

## Requirements

- **R** (>= 4.1 recommended)
- **CRAN packages**: `tidyverse`, `dplyr`, `ggplot2`, `matrixStats`, `pheatmap`, `RColorBrewer`
- **Bioconductor packages**: `DESeq2`, `edgeR`, `sva`, `PCAtools`, `EnhancedVolcano`, `biomaRt`, `clusterProfiler`, `ReactomePA`, `pathview`, `org.Hs.eg.db`

Install Bioconductor dependencies in R:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "DESeq2", "edgeR", "sva", "PCAtools", "EnhancedVolcano",
  "biomaRt", "clusterProfiler", "ReactomePA", "pathview", "org.Hs.eg.db"
))
```

## Running the Analysis

Clone the repository and run the main script from the **repository root**:

```bash
git clone https://github.com/Vower2993/RNA-seq-tutorial-replication.git
cd RNA-seq-tutorial-replication
Rscript scripts/New_DEseq2_emrichment_analysis.R
```

Output tables are written to `results/`.

## References & Attribution

- Original tutorial and dataset by **Amarinder Singh Thind**: [amarinderthind/RNA-seq-tutorial-for-gene-differential-expression-analysis](https://github.com/amarinderthind/RNA-seq-tutorial-for-gene-differential-expression-analysis)
- [HBC Training: Count Normalization](https://hbctraining.github.io/DGE_workshop/lessons/02_DGE_count_normalization.html)
- [DESeq2 Vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
- [PCAtools Vignette](https://bioconductor.org/packages/release/bioc/vignettes/PCAtools/inst/doc/PCAtools.html)
- [ReactomePA Vignette](https://www.bioconductor.org/packages/release/bioc/vignettes/ReactomePA/inst/doc/ReactomePA.html)

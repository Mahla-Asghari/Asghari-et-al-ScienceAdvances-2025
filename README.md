# Integration of spatial protein imaging and transcriptomics in the human kidney tracks the regenerative potential of proximal tubules

[![DOI](https://img.shields.io/badge/DOI-10.1126%2Fsciadv.adv8918-blue)](https://doi.org/10.1126/sciadv.adv8918)

**Mahla Asghari**, Angela R. Sabo, Daria Barwinska, Ricardo Melo Ferreira, Michael J. Ferkowicz, William S. Bowen, Ying-Hua Cheng, Debora L. Gisch, Connor Gulbronson,
Carrie L. Phillips, Katherine J. Kelly, Timothy A. Sutton, James C. Williams, Miguel Vazquez, John O'Toole, Paul Palevsky, Sylvia E. Rosas, Sushrut S. Waikar, 
Krzysztof Kiryluk, Chirag Parikh, Jeffrey B. Hodgin, Pinaki Sarder, Ian H. De Boer, Jonathan Himmelfarb, Matthias Kretzler, Kidney Precision Medicine Project,
Sanjay Jain, Michael T. Eadon, Seth Winfree, Tarek M. El-Achkar, Pierre C. Dagher

**Journal:** Science Advances (2025)

**DOI:** [10.1126/sciadv.adv8918](https://doi.org/10.1126/sciadv.adv8918)

[Read the full publication](https://doi.org/10.1126/sciadv.adv8918)

## 🔬 About This Paper
The human kidney is composed of highly specialized cell types organized into complex anatomical structures. Understanding how these cells change during disease — and whether they can recover — is critical for developing better diagnostics and treatments for kidney disease.
This study introduces an analytical pipeline that integrates two powerful spatial technologies applied to the same human kidney tissue:

- **CODEX (CO-Detection by indEXing):** A highly multiplexed spatial protein imaging technique that captures the location and identity of multiple cell types within intact kidney tissue.

- **Spatial Transcriptomics (ST):** A platform that maps gene expression across tissue sections while preserving spatial context.

- **Single-nucleus RNA sequencing (snRNA-seq):** Provides high-resolution gene expression profiles at the single-cell level, used here through the Kidney Precision Medicine Project (KPMP) atlas.

## 🔑 Key Findings

The study focuses on proximal tubules (PTs), a kidney segment particularly vulnerable to injury with substantial regenerative capacity.

- **THY1 identifies a PT subpopulation associated with regenerative potential:** THY1 (thymus cell antigen 1) is expressed in S1 proximal tubular cells in healthy (reference) kidney tissue.

- **Kidney disease is associated with loss of THY1:** THY1 expression in proximal tubules decreases in diseased kidney tissue.

- **PROM1 increases in disease:** Reduced THY1 expression is accompanied by increased expression of PROM1 (prominin-1/CD133), a marker previously associated with failed tubular repair.

- **THY1 and PROM1 identify distinct proximal tubular cell states:** Differential expression of these markers highlights cellular programs associated with regenerative potential and maladaptive repair.

These findings were validated across multiple platforms (CODEX, spatial transcriptomics, and snRNA-seq), providing a multimodal, spatially resolved view of tubular biology in health and disease.

## 💻 About This Repository

This repository contains R-based computational analysis and visualization scripts used to reproduce the figures presented in our Science Advances (2025) publication.

The scripts utilize preprocessed data objects to generate publication figures and demonstrate analytical workflows for spatial and single-cell omics.

## 📂 Repository Structure

- [`CODEX/`](./CODEX/): Multiplexed spatial protein imaging analysis and visualization.
- [`Phenocycler/`](./Phenocycler/): PhenoCycler spatial imaging analysis.
- [`Transcriptomics/`](./Transcriptomics/): Transcriptomic data analysis and visualization.
- [`Supplemental_Figures.Rmd`](./Supplemental_Figures.Rmd): R Markdown script for generating supplementary figures.

## 🧬 Computational Methods

- Spatial transcriptomics data processing and analysis
- Multiplexed spatial protein imaging analysis
- Single-nucleus RNA-seq analysis
- Multimodal spatial data integration
- Spatial co-registration
- Cell-type annotation and label transfer
- Cell-state characterization
- Differential gene expression analysis
- Spatial neighborhood analysis
- Pathway enrichment analysis
- Trajectory inference and pseudotime analysis
- Cell-state transition analysis
- Trajectory-based differential gene expression analysis
- Statistical analysis and hypothesis testing
- Publication-quality data visualization in R

## 🛠️ Software and Dependencies

The computational workflows were implemented in R using the following packages:

| R Package | Application |
|-----------|-------------|
| Seurat | Spatial and single-cell transcriptomics analysis |
| SingleCellExperiment | Single-cell data representation and management |
| slingshot | Trajectory inference and pseudotime analysis |
| TSCAN | Cell-state trajectory inference and pseudotime ordering |
| tradeSeq | Trajectory-based differential gene expression analysis |
| FastPG | Cell clustering |
| igraph | Graph-based analysis and Louvain clustering |
| Rtsne | Dimensionality reduction using t-SNE |
| corrplot | Correlation analysis and visualization |
| circlize | Visualization of spatial cell-type associations |
| ggplot2 | Statistical and publication-quality data visualization |
| dplyr | Data manipulation, transformation, and summarization |

## 📦 Data Availability

Links to the preprocessed data objects required to execute the scripts are provided in the README files within each corresponding folder.

## 📖 Citation

If you use the code or analytical workflows provided in this repository, please cite:

Asghari, M., et al. (2025). Integration of spatial protein imaging and transcriptomics in the human kidney tracks the regenerative potential of proximal tubules. *Science Advances*.

https://doi.org/10.1126/sciadv.adv8918



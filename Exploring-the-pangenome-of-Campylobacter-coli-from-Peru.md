# PANOPTICON workflow

This document describes a reproducible, end-to-end workflow for running PANOPTICON analyses on a pangenome gene presence/absence matrix and metadata.

PANOPTICON is designed as a modular toolbox for exploring pangenome structure, diversity, and host association using gene presence/absence data (e.g. from PIRATE or Panaroo) with lineage-aware statistical testing and publication-ready visualisation.  (See repository README for overview.) 

## Overview

**Inputs**
1. Gene presence/absence matrix (binary; genomes x gene families)
2. Metadata table (tab-delimited; includes sample IDs + grouping variables)

**Core analyses**
- Accessory genome structure (Jaccard distances; ordination: MDS/UMAP/PCA)
- Rarefaction / accumulation curves (pan + core; stratified by host/source)
- Host/source association testing (PERMANOVA; optionally restricted permutations within lineages)
- Summary outputs (gene frequency, per-genome gene content statistics)

**Outputs**
- Ordination plots (and coordinates tables)
- Rarefaction curves with confidence intervals
- PERMANOVA/PERMDISP tables (effect sizes, p-values, multiple testing correction)
- Optional “top genes” summaries for interpretability

---

## 1) Environment

Recommended: create a dedicated conda environment.

```bash
conda create -n panopticon python=3.11 -y
conda activate panopticon
pip install -r requirements.txt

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
```

If requirements.txt is not present, install at minimum:

```bash
pip install pandas numpy scipy scikit-bio statsmodels matplotlib seaborn umap-learn
```

## 2) Directory layout (recommended)
```text
PANOPTICON/
  data/
    pangenome/
      gene_presence_absence.tsv
    metadata/
      metadata.tsv
  results/
    ordination/
    rarefaction/
    stats/
    tables/
    figures/
```

## 3) Input formats
### 3.1 Gene presence/absence matrix

A tabular file where:
- Rows = genomes / isolates
- Columns = gene families
- Values = binary presence/absence (0/1)

Accepted sources:
- PIRATE: derive from `binary_presence_absence.*` outputs
- Panaroo: use gene_presence_absence tables (convert to binary if needed)
- Any equivalent tool (as long as you provide binary P/A with matching IDs)

Hard requirement: row identifiers must match `metadata.tsv`.

### 3.2 Metadata table

Tab-delimited file with at minimum:
- `sample` : unique sample identifier (matches matrix row names)
- `host` or source : grouping variable (e.g. human, chicken, pig)
- `CC` (or other lineage label) : optional but recommended for lineage-aware analysis

Other useful fields:

- `country`, `site`, `year`, `ST`, `clade`, `case_status` (case vs asymptomatic)

## 4) Data preparation steps
### 4.1 Ensure sample IDs match
- Before running analyses, confirm that:
- every `metadata.sample` exists in the matrix
- there are no duplicated sample IDs

grouping variables are cleaned (e.g. consistent spelling for host categories)

Quick checks (example):

```bash
python - << 'PY'
import pandas as pd

mat = pd.read_csv("data/pangenome/gene_presence_absence.tsv", sep="\t", index_col=0)
meta = pd.read_csv("data/metadata/metadata.tsv", sep="\t")

missing = set(meta["sample"]) - set(mat.index)
extra   = set(mat.index) - set(meta["sample"])

print("Missing in matrix:", len(missing))
print("Missing in metadata:", len(extra))

assert len(missing) == 0, "Some metadata samples not found in matrix"
PY
```

### 4.2 Optional filtering

Common filters:
- remove samples with extreme gene counts (assembly/pangenome artefacts)
- remove genes below a frequency threshold (e.g. present in <1% isolates) for some ordinations
- stratify by lineage (e.g. analyse within ST-828 CC separately)

## 5) Core analyses (typical run order)

*NOTE:* exact script names/entry points may differ depending on your local branch.
The general workflow below is stable: matrix → distances → ordination + rarefaction + stats.

### 5.1 Accessory genome distances + ordination

Goal: compute Jaccard distances and project into 2D/3D.

Suggested outputs:
- coordinates table (`.tsv`)
- static plot (`.png`, `.svg`)
- optional interactive output (`.html`)

Example (generic):

```bash
python -m panopticon.ordination \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --distance jaccard \
  --method mds \
  --color_by host \
  --shape_by CC \
  --outdir results/ordination
```

Also consider running UMAP:

```bash
python -m panopticon.ordination \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --distance jaccard \
  --method umap \
  --color_by host \
  --shape_by CC \
  --outdir results/ordination
```

### 5.2 Rarefaction / accumulation

Goal: estimate pan/core accumulation curves, stratified by host/source (and optionally lineage).

Example:

```bash
python -m panopticon.rarefaction \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --group_by host \
  --n_iter 200 \
  --seed 13 \
  --outdir results/rarefaction
```

Recommended:

run enough iterations (--n_iter 200–1000) for smooth confidence intervals

use fixed --seed for reproducibility

### 5.3 Statistical testing: host/source association (PERMANOVA)

Goal: test whether accessory genome structure differs by host/source, controlling for lineage if needed.

Basic PERMANOVA:

```bash
python -m panopticon.permanova \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --factor host \
  --distance jaccard \
  --n_perm 9999 \
  --outdir results/stats
```

Lineage-aware / restricted permutations (recommended when CC/ST structure is strong):

```bash
python -m panopticon.permanova \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --factor host \
  --distance jaccard \
  --n_perm 9999 \
  --restrict_within CC \
  --outdir results/stats
```

Also run PERMDISP to distinguish centroid shifts from dispersion effects:

```bash
python -m panopticon.permdisp \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --factor host \
  --distance jaccard \
  --n_perm 9999 \
  --outdir results/stats
```

## 6) Peru C. coli pangenome recipe (as used for Zang et al)

This section captures a concrete, publication-oriented “default run” for the Peru dataset:

Grouping variables

host (human case, asymptomatic, commercial chicken, backyard chicken, pig, ruminant)

CC (e.g. ST-1150 CC, ST-828 CC)

optional: case_status (case vs asymptomatic)

Outputs to include in manuscript

Ordination plot (Jaccard + MDS/UMAP), coloured by host, shaped by CC

Rarefaction curves stratified by host/source (pan + core, with CI)

PERMANOVA effect size + p-value (and note restricted permutations within CC if used)

Minimal command set:

```bash
# Ordination
python -m panopticon.ordination \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --distance jaccard \
  --method mds \
  --color_by host \
  --shape_by CC \
  --outdir results/ordination
```

```bash
# Rarefaction
python -m panopticon.rarefaction \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --group_by host \
  --n_iter 500 \
  --seed 13 \
  --outdir results/rarefaction
```

```bash
# PERMANOVA (lineage-aware)
python -m panopticon.permanova \
  --matrix data/pangenome/gene_presence_absence.tsv \
  --meta data/metadata/metadata.tsv \
  --factor host \
  --distance jaccard \
  --n_perm 9999 \
  --restrict_within CC \
  --outdir results/stats
```

# Example workflow: animal-associated *Staphylococcus aureus*

## 1. Genome annotation

Annotate all assemblies using a single annotation pipeline (recommended: **Bakta**, alternatively **Prokka**).

Example:

```bash
bakta \
    --db /path/to/db \
    --threads 8 \
    --prefix sample01 \
    sample01.fasta
```

Collect all resulting `.gff3` files.

---

## 2. Construct the pangenome

### Panaroo

```bash
panaroo \
    -i gffs/*.gff \
    -o panaroo_output \
    --clean-mode strict \
    --remove-invalid-genes \
    -t 16
```

Generate a core-genome alignment:

```bash
panaroo-msa \
    -a core \
    --core_threshold 0.98 \
    -o panaroo_output \
    --aligner mafft \
    -t 16
```

PANOPTICON preferentially uses

```
gene_presence_absence.Rtab
```

because it is substantially faster than parsing the full CSV.

If available, PANOPTICON will also read

```
gene_presence_absence.csv
```

to recover gene names and annotations.

The following files are recognised automatically:

```
gene_presence_absence.Rtab      (preferred)
gene_presence_absence.csv       (optional)
summary_statistics.txt          (optional)
core_gene_alignment.aln
core_gene_alignment_filtered.aln
```

---

## 3. Inspect the pangenome

```bash
python pangenome_io.py \
    --pangenome-tool panaroo \
    --pangenome-out panaroo_output
```

---

## 4. Explore pangenome structure

```bash
python pangenome_plotting.py \
    --pangenome-tool panaroo \
    --pangenome-out panaroo_output \
    --outdir plots \
    --pangenome-bars \
    --gene-freq \
    --gene-counts \
    --pca
```

---

## 5. Population-aware host analyses

```bash
python pangenome_host_association.py \
    --pangenome-tool panaroo \
    --pangenome-out panaroo_output \
    --meta metadata.tsv \
    --group-col host \
    --structure-col CC \
    --outdir host_association \
    --rarefaction-per-group \
    --assoc
```

---

## 6. Quantify host gene sharing

```bash
python pangenome_host_sharing.py \
    --pangenome-tool panaroo \
    --pangenome-out panaroo_output \
    --meta metadata.tsv \
    --group-col ecology_group \
    --outdir ecology_gene_sharing \
    --rarefy \
    --all-plots
```

This module generates:

- pairwise gene-sharing heatmaps
- Jaccard similarity matrices
- host similarity networks
- dendrograms
- UpSet plots
- private gene-family summaries
- rarefied pairwise comparisons
- group-core overlap analyses
- publication-ready tables
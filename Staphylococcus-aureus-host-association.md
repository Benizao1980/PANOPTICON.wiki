# Example project: animal-associated *Staphylococcus aureus*

## 1. Genome annotation

Annotate all assemblies consistently using Bakta or Prokka.

Example with Bakta:

```bash
bakta \
  --db /path/to/bakta_db \
  --output output/sample_001 \
  --prefix sample_001 \
  --threads 8 \
  sample_001.fasta
```

Collect the resulting `.gff3` files.

Consistency is more important than mixing annotations from multiple pipelines or versions.

## 2. Panaroo pangenome

Run Panaroo on all GFF3 files:

```bash
panaroo \
  -i /path/to/gffs/*.gff \
  -o panaroo_output \
  --clean-mode strict \
  --remove-invalid-genes \
  -t 8
```

For a core-genome alignment:

```bash
panaroo-msa \
  -a core \
  --core_threshold 0.98 \
  -o panaroo_output \
  --aligner mafft \
  -t 8
```

Important outputs:

```text
gene_presence_absence.csv
gene_presence_absence.Rtab
summary_statistics.txt
core_gene_alignment.aln
core_gene_alignment_filtered.aln
```

Use the filtered core alignment for maximum-likelihood phylogenetics where appropriate.

## 3. PANOPTICON

Inspect the pangenome:

```bash
python pangenome_io.py \
  --pangenome-tool panaroo \
  --pangenome-out panaroo_output
```

Generate initial summaries:

```bash
python pangenome_plotting.py \
  --pangenome-tool panaroo \
  --pangenome-out panaroo_output \
  --outdir panopticon_results \
  --pangenome-bars \
  --gene-freq \
  --gene-counts \
  --pca
```

Run host-aware analyses:

```bash
python pangenome_host_association.py \
  --pangenome-tool panaroo \
  --pangenome-out panaroo_output \
  --meta metadata.tsv \
  --outdir host_association \
  --group-col host \
  --structure-col CC \
  --rarefaction-per-group \
  --assoc
```

Potential comparisons include:

- pigs versus wild boar
- pigs versus cattle
- pigs versus chickens
- livestock versus wildlife
- ecologically connected versus physiologically similar hosts
- within-lineage versus between-lineage accessory-gene sharing

These analyses should be interpreted alongside a core-genome phylogeny and sampling structure.

---
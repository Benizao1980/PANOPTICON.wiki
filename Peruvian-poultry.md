# Campylobacter poultry ecology in the Peruvian Amazon

## Purpose

This worked example uses PANOPTICON to distinguish **population sorting** from **within-lineage accessory-genome differentiation** in 467 *Campylobacter jejuni* and *Campylobacter coli* genomes sampled from backyard chickens, commercially raised chickens, and retail chicken meat in Iquitos, Peru.

The biological questions are:

1. Is accessory-genome structure dominated by species/lineage or by poultry ecology?
2. Do ecology-associated gene-family differences remain after controlling for fine-scale genomic population structure?
3. Is retail meat enriched for particular accessory-genome repertoires within otherwise shared genomic populations?
4. Are gene-family associations consistent with the independent gene/unitig GWAS results?

## Reproducibility record

PANOPTICON repository: `Benizao1980/PANOPTICON`

PANOPTICON commit audited:  
`10d4c83d43ee825bbb5481dd3db1a09c0e7568d0`

Date of analysis record: 2026-08-06.

## Dataset

Number of genomes: **467**

Ecology groups:

- backyard chicken faeces: **179**
- commercial chicken faeces: **120**
- retail chicken meat: **168**

Species:

- *C. jejuni*: **302**
- *C. coli*: **165**

LIN codes are available for 441/467 genomes and are carried forward in the corrected metadata.

## Input audit

The original PANOPTICON metadata file contained:

```text
sample    host    CC
```

The column named `CC` is **not MLST clonal complex**. It matches the manuscript hBAPS assignment exactly for all 467 genomes. The corrected metadata renames this variable to `hBAPS` and adds:

```text
sample
ecology
species
ST
MLST_CC
hBAPS
LIN9
LIN10
LIN17
year
source_original
ecology_source_original
```

Corrected file:

`campylobacter_panopticon_metadata.tsv`

Therefore the existing output named `cmh_assoc_host_strat_CC.csv` is actually a **CMH analysis stratified by hBAPS**, not MLST CC.

## Existing PANOPTICON outputs: initial audit

### Pangenome composition

The existing pangenome-composition output contains **3453 gene families**:

- Core (≥99%): 1356 (39.3%)
- Soft-core (95–99%): 30 (0.9%)
- Shell (15–95%): 619 (17.9%)
- Cloud (<15%): 1448 (41.9%)

Shell and cloud families together account for 59.9% of all families.

### Accessory-genome ordination

The existing PCA reports PC1 = 32.2% and PC2 = 10.9% of variance.

Using the supplied PCA/MDS coordinates, the fraction of variation among the **first two displayed coordinates** associated with different labels is:

- PCA_PC1_PC2, species: R²=0.739 (n=467)
- PCA_PC1_PC2, ecology: R²=0.009 (n=467)
- PCA_PC1_PC2, hBAPS: R²=0.972 (n=467)
- PCA_PC1_PC2, LIN9: R²=0.996 (n=441)
- MDS_dim1_dim2, species: R²=0.625 (n=467)
- MDS_dim1_dim2, ecology: R²=0.008 (n=467)
- MDS_dim1_dim2, hBAPS: R²=0.897 (n=467)
- MDS_dim1_dim2, LIN9: R²=0.958 (n=441)

These are descriptive 2-D ordination quantities, not full-matrix PERMANOVA statistics.

The main initial pattern is that accessory-genome ordination is overwhelmingly structured by species and genomic population. Poultry ecology explains only ~1% of the overall first-two-coordinate variation. Within species, ecology accounts for roughly 2.5–3.5% of the first two PCA/MDS dimensions. This supports the hypothesis that broad accessory-genome differences are driven primarily by population structure, with a smaller ecological signal superimposed on that structure.

### Existing lineage-stratified gene-family associations

The existing CMH run tested 1,310 variable gene families separately for backyard, commercial, and meat groups versus all other samples while stratifying by the column labelled `CC`. Because that column is hBAPS, this run should be described as **hBAPS-stratified**.

- backyard: 183/1310 significant at q<0.05 (156 OR>1; 27 OR<1)
- commercial: 97/1310 significant at q<0.05 (24 OR>1; 73 OR<1)
- meat: 20/1310 significant at q<0.05 (3 OR>1; 17 OR<1)

The meat comparison yielded relatively few significant families. Most significant meat-associated effects were depletions rather than enrichments. This is potentially compatible with retail meat representing a filtered subset of circulating accessory repertoires, but it should not be interpreted until the generic `gf_*` identifiers are mapped back to PIRATE annotations and the analysis is repeated with LIN9 stratification.

## Important software/output audit: rarefaction

The current pangenome-composition output totals **3453** families, but the uploaded `pangenome_rarefaction.csv` reaches only **2534** families at n=467 and the strict core reaches **0**.

The current `pangenome_plotting.py` workflow applies `filter_variable_columns()` before rarefaction. Invariant families are therefore removed before accumulation.

Consequences:

- the current rarefaction plot is a **variable-family accumulation curve**, not a complete pangenome accumulation curve;
- the curve labelled `Core (present in all)` necessarily tends to zero because invariant core families were removed;
- the plot should not be used in the manuscript as a total/core pangenome accumulation analysis.

For the paper, repeat group rarefaction from the unfiltered matrix using `pangenome_stratification.py`.

This behaviour should also be corrected in PANOPTICON so PCA/MDS can use variable/accessory families while rarefaction receives the complete matrix.

## Files needed for the full re-analysis

From the PIRATE directory:

```text
binary_presence_absence.fasta
PIRATE.gene_families.ordered.tsv
PIRATE.pangenome_summary.txt
```

The first two are essential. They allow PANOPTICON to reconstruct the binary matrix and map generic `gf_*` features to PIRATE family names/annotations.

Optional later:

```text
PIRATE.unique_alleles.tsv
representative_sequences.ffn
representative_sequences.faa
```

## Planned workflow

### 1. Validate the PIRATE input

```bash
python scripts/pangenome_io.py \
  --pangenome-tool pirate \
  --pangenome-out $PIRATE_OUT
```

Check that 467 genomes are recovered and that family counts agree between the binary matrix and the family metadata.

### 2. Recreate accessory-genome ordinations

Avoid `--all` until the rarefaction issue above is corrected.

```bash
python scripts/pangenome_plotting.py \
  --pangenome-tool pirate \
  --pangenome-out $PIRATE_OUT \
  --outdir panopticon_qc \
  --pangenome-bars \
  --gene-freq \
  --gene-counts \
  --pca \
  --mds \
  --pca-gene-count \
  --heatmap-top 200
```

Interpret ordination by species, ecology, hBAPS, LIN9, LIN10 and year.

### 3. Ecology-stratified rarefaction

```bash
python scripts/pangenome_stratification.py \
  --pangenome-tool pirate \
  --pangenome-out $PIRATE_OUT \
  --meta campylobacter_panopticon_metadata.tsv \
  --meta-id-col sample \
  --group-col ecology \
  --outdir ecology_stratified \
  --rarefaction-per-group \
  --truncate-to-min \
  --rare-reps 200
```

### 4. Gene-family sharing

Use fixed rarefaction n=100, below the smallest ecology group (n=120).

```bash
python scripts/pangenome_ecology.py \
  --pangenome-tool pirate \
  --pangenome-out $PIRATE_OUT \
  --meta campylobacter_panopticon_metadata.tsv \
  --meta-id-col sample \
  --group-col ecology \
  --outdir ecology_gene_sharing \
  --min-group-n 20 \
  --min-group-family-count 2 \
  --min-group-family-prevalence 0.01 \
  --rarefy \
  --rarefy-n 100 \
  --rarefaction-reps 200 \
  --group-core-threshold 0.99 \
  --all-plots
```

Prefer rarefied Jaccard/Dice comparisons over raw shared-family counts.

### 5. Lineage-aware association using LIN9

```bash
python scripts/pangenome_stratification.py \
  --pangenome-tool pirate \
  --pangenome-out $PIRATE_OUT \
  --meta campylobacter_panopticon_metadata.tsv \
  --meta-id-col sample \
  --group-col ecology \
  --structure-col LIN9 \
  --outdir ecology_assoc_LIN9 \
  --assoc \
  --min-group-n 30 \
  --min-prevalence 0.01 \
  --max-prevalence 0.99
```

Repeat with hBAPS as a sensitivity analysis.

The current CMH implementation is group-versus-rest. For the manuscript add explicit contrasts:

- backyard vs commercial;
- backyard vs meat;
- commercial vs meat;
- meat vs live poultry.

### 6. Species-aware analysis

Because global accessory structure is strongly species-driven, ecological analyses should be repeated separately for *C. jejuni* and *C. coli*.

### 7. Within-lineage ecological signal

The critical paper-level test is whether accessory-genome differences remain after population structure is controlled.

Prioritise:

- restricted permutations within LIN9;
- analyses of common LIN9 populations represented in multiple ecologies;
- meat vs live comparisons within major shared LIN9/LIN10 populations.

This distinguishes **lineage sorting** from **within-lineage accessory-genome differentiation**.

### 8. Annotate and cross-reference significant families

For each association:

- recover PIRATE family annotation;
- calculate source prevalence and effect size;
- record informative LIN9 strata;
- assess recurrence across genomic populations;
- compare with pyseer gene-presence/absence and unitig GWAS;
- compare with the previously reported UK farm-to-fork survival loci.

## Working interpretation

The current outputs suggest that accessory-genome structure is primarily lineage driven. A global PCA alone would therefore risk interpreting population structure as ecology.

The central question is:

> **Do ecological differences in accessory gene content persist among genomes from the same fine-scale genomic populations?**

If yes, this supports within-lineage ecological adaptation in addition to lineage sorting. If the signal largely disappears after LIN9 control, then accessory-genome differences are primarily generated by ecological filtering of pre-existing genomic populations.

## PANOPTICON development notes exposed by this example

1. Separate rarefaction from variable-family filtering in `pangenome_plotting.py`.
2. Add a robust full-distance PERMANOVA with restricted permutations by population.
3. Add explicit pairwise group contrasts alongside group-vs-rest CMH.
4. Encourage metadata field auditing so variables such as hBAPS are not mislabeled as CC.
5. Record exact commit, commands and family-filtering thresholds in every example.


## Validation update: direct PIRATE loader audit

Running PANOPTICON directly on the original PIRATE output:

```bash
python PANOPTICON/scripts/pangenome_io.py \
  --pangenome-tool pirate \
  --pangenome-out Pirate_Output
```

returned:

```text
tool: pirate
samples: 467
gene families: 3453
core (>=99%): 787
soft-core (95-99%): 308
shell (15-95%): 947
cloud (<15%): 1411
```

The normalised output was also written successfully using:

```bash
python PANOPTICON/scripts/pangenome_io.py \
  --pangenome-tool pirate \
  --pangenome-out Pirate_Output \
  --write-prefix panopticon_pirate
```

producing:

```text
panopticon_pirate.family_metadata.tsv
panopticon_pirate.presence_absence.tsv
```

The original PIRATE summary reports:

```text
# 3453 gene families in 467 genomes.
# 301 contain greater than one allele at the thresholds analysed.
# 587 contain fission/fusion events.
# 208 contain duplication/loss.

%isolates   #clusters
0-10%       1325
10-25%      291
25-50%      225
50-75%      167
75-90%      50
90-95%      9
95-100%     1386
```

### Important discrepancy to resolve

The total pangenome size is fully concordant: **3,453 families in 467 genomes**.

However, prevalence categories calculated from PANOPTICON's current decoding of `binary_presence_absence.fasta` do not agree with the family-frequency information implied by the PIRATE summary/family table.

In particular:

- PIRATE reports **1,386 families at 95-100% prevalence**.
- PANOPTICON currently reports **787 core + 308 soft-core = 1,095 families at >=95% prevalence**.
- The earlier PANOPTICON composition plot contained **1,356 core + 30 soft-core = 1,386**, exactly matching the PIRATE 95-100% total.

This makes the earlier family-table-derived composition plausible and raises a likely input-decoding issue in the current PIRATE binary FASTA loader. The current loader treats only `C` (or `1`) as presence and `A` as absence. Before using the normalised binary matrix for association, ordination, or rarefaction, the character encoding of the PIRATE binary FASTA must therefore be audited against `PIRATE.gene_families.ordered.tsv`.

Do not regard either set of core/soft-core counts as final until this audit is complete.


## PIRATE loader diagnosis: confirmed A/C polarity and family-order mismatch

A direct comparison between `binary_presence_absence.fasta` and
`PIRATE.gene_families.ordered.tsv` resolved the discrepancy.

Observed binary FASTA encoding:

```text
Character counts: C=820513, A=792038
Records: 467
Sequence length: 3453
```

The sum of `PIRATE.gene_families.ordered.tsv:number_genomes` is **792,038**,
which is exactly the number of `A` characters in the binary FASTA.

Using `A` as presence reproduces the PIRATE prevalence bins exactly:

```text
PIRATE table:
core >=99%        1356
soft-core 95-99%    30
shell 15-95%       619
cloud <15%        1448

A-as-present:
core >=99%        1356
soft-core 95-99%    30
shell 15-95%       619
cloud <15%        1448
```

Therefore **PIRATE binary FASTA uses `A = present` and `C = absent` for this
output**, whereas the current PANOPTICON loader decodes `C = present`.

A second problem was also identified. Position-wise family counts from the
binary FASTA match only 282/3453 rows of the ordered family table when `A` is
treated as presence, and the correlation between the two position-wise count
vectors is negative. Thus the family positions in `binary_presence_absence.fasta`
are not in the same order as rows in `PIRATE.gene_families.ordered.tsv`.

Consequences for the current PANOPTICON loader:

1. Presence/absence polarity is reversed.
2. Positional assignment of PIRATE family names/annotations to binary FASTA
   columns is unsafe.
3. Previous PCA/MDS/CMH outputs generated through this loader should be
   regenerated after the loader is fixed.

### Recommended robust fix

Use `PIRATE.gene_families.ordered.tsv` as the primary PIRATE source for both
presence/absence and family metadata. Genome columns can be identified from
the table and each non-empty cell treated as presence. Validate the resulting
row sum against `number_genomes` for every family. Use
`binary_presence_absence.fasta` only as an optional cross-check/fallback.

This avoids dependence on undocumented A/C polarity and avoids assuming that
binary FASTA columns are in the same family order as the ordered TSV.

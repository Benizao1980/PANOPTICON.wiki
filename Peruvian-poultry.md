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


## Regression-test deployment note

The first cluster-side regression test failed with:

```text
DataFrame.iloc[:, 0] (column name="famA") values are different
[left]:  [0, 1, 0]
[right]: [1, 1, 0]
```

This failure was diagnostic rather than a new parser problem. The `[0,1,0]`
pattern is exactly what the deliberately scrambled test FASTA produces when
the **old loader** still interprets `C` as presence and assigns binary FASTA
positions to family names positionally.

Inspection of the original uploaded `pangenome_io.py` confirmed that it still
contains:

```python
1 if char.upper() in {"C", "1"} else 0
```

and constructs the PIRATE matrix from `binary_presence_absence.fasta` before
attaching family metadata positionally.

Therefore the test correctly detected that `test_pirate_loader.py` had been
deployed on the cluster but the patched `pangenome_io.py` had not yet replaced
the original loader.

Deployment validation should include:

```bash
grep -n 'char.upper()' scripts/pangenome_io.py
grep -n 'read_pirate_family_table_matrix' scripts/pangenome_io.py
```

The patched loader should contain `read_pirate_family_table_matrix`; it should
not contain the old `C`-as-presence decoder as its primary PIRATE path.


## Loader fix validated on the Peru dataset

The patched PIRATE loader was installed on Junonia and passed the bundled
regression test:

```text
PASS: PIRATE ordered-table matrix and A/C decoding are correct.
```

The full Peru dataset was then reloaded from the original PIRATE directory:

```bash
python PANOPTICON/scripts/pangenome_io.py \
  --pangenome-tool pirate \
  --pangenome-out Pirate_Output \
  --write-prefix panopticon_pirate_fixed
```

Validated output:

```text
tool: pirate
samples: 467
gene families: 3453
core (>=99%): 1356
soft-core (95-99%): 30
shell (15-95%): 619
cloud (<15%): 1448
```

These counts exactly reproduce prevalence categories calculated independently
from `PIRATE.gene_families.ordered.tsv`.

The PIRATE input issue is therefore considered resolved. All new PANOPTICON
analyses should be generated using the patched loader. Previous outputs created
with the old C-as-present positional loader should be treated as superseded,
especially Jaccard/MDS, rarefaction, CMH effect directions and family
annotations.

### Validated pangenome composition

Of 3,453 total gene families:

- core (>=99%): 1,356 (39.3%)
- soft-core (95-99%): 30 (0.9%)
- shell (15-95%): 619 (17.9%)
- cloud (<15%): 1,448 (41.9%)

Thus 2,067/3,453 (59.9%) families are shell/cloud (<95% prevalence), providing
substantial accessory-genome variation for population-aware ecological analysis.


## First corrected PANOPTICON ecology analysis

The first full re-analysis was run after validating the PIRATE loader.

### Metadata audit

The corrected metadata contained 467 rows:

```text
ecology
backyard      179
meat          168
commercial    120

species
Campylobacter jejuni    302
Campylobacter coli      165
```

The initial shell audit command reported 52 missing LIN9 values because it added
`isna().sum()` to a second expression that also counted the same NaN values.
The actual number of missing LIN9 assignments is **26**, leaving **441 genomes**
for LIN9-stratified CMH analysis:

```text
backyard      166 / 179
commercial    115 / 120
meat          160 / 168
```

This matches the previously validated 441/467 LIN assignment rate.

### Ecology rarefaction

Corrected rarefaction used the complete 3,453-family matrix and was truncated
to the smallest ecology-group size (n=120).

At approximately 100 genomes per ecology:

```text
backyard (n=101): pan mean 2810.8; 95% interval 2684.9-2924.0
                  core mean 1200.1; 95% interval 1147.0-1254.0

commercial (n=100): pan mean 2765.5; 95% interval 2720.0-2791.0
                    core mean 1256.7; 95% interval 1238.0-1293.0

meat (n=100): pan mean 2793.9; 95% interval 2669.0-2904.0
              core mean 1241.5; 95% interval 1208.0-1280.0
```

The curves overlap substantially. Backyard isolates show a descriptive tendency
toward a larger pangenome and smaller strict core, but the current analysis does
not provide convincing evidence for a large ecology-specific difference in
overall repertoire richness. Population composition remains an important
potential explanation.

### LIN9-stratified gene-family association

The LIN9 CMH analysis retained 1,296 variable families among 441 LIN-assigned
genomes.

Significant at BH q<0.05:

```text
backyard:     44 / 1296
commercial:    0 / 1296
meat:         15 / 1296
```

The apparent meat-associated families are all positive/perfect-separation
effects in the current CMH output. However, most are supported by very few
informative LIN9 strata:

```text
meat significant hits:
1 informative LIN9 stratum: 9
2 informative LIN9 strata: 5
3 informative LIN9 strata: 1
```

For backyard:

```text
1 informative stratum: 36
2 informative strata:   6
3 informative strata:   1
5 informative strata:   1
```

Only three significant families are supported by at least three informative
LIN9 strata:

```text
backyard  g00587_1   OR=0    q=0.0056   5 informative strata
backyard  g00417     OR=0    q=0.0363   3 informative strata
meat      g01083_2   OR=inf  q=0.0425   3 informative strata
```

All three currently carry hypothetical-protein annotations.

This strongly cautions against interpreting the raw number of significant CMH
families as evidence of a general ecology-associated accessory programme.
Most signals are lineage-local and/or perfect-separation effects. The more
important manuscript test is whether effects replicate across multiple LIN9
backgrounds and in explicit meat-vs-live comparisons.

### Plotting metadata-ID issue

The corrected PCA/MDS coordinates were generated successfully, but the
ecology-coloured scatter plots were blank. The coordinate CSVs showed that all
metadata fields were NaN.

Cause: `pangenome_plotting.py` read numeric-looking sample IDs using pandas type
inference, producing an integer metadata index, whereas pangenome sample IDs
were strings. Reindexing therefore silently failed.

The plotting loader has now been patched to read metadata IDs as strings. This
is a plotting-only issue: `pangenome_stratification.py` already reads metadata
as strings, so the ecology rarefaction and LIN9 CMH results above are not
affected.

### Descriptive corrected ordination signal

Manually rejoining the valid PCA/MDS coordinates to metadata shows that the
first two dimensions remain overwhelmingly population-structured:

```text
PCA first two dimensions:
species    R2 ~0.739
ecology    R2 ~0.009
hBAPS      R2 ~0.972
LIN9       R2 ~0.996

MDS first two dimensions:
species    R2 ~0.606
ecology    R2 ~0.008
hBAPS      R2 ~0.886
LIN9       R2 ~0.971
```

Within species, ecology explains only a small fraction of the displayed
two-dimensional ordination (PCA ~2.7-2.9%; MDS ~1.8% in C. jejuni and ~5.5% in
C. coli).

These are descriptive 2-D quantities, not formal PERMANOVA R2 estimates.

### Working biological interpretation after the first corrected run

The corrected results support a model in which accessory-genome structure is
dominated by genomic lineage. Overall repertoire richness is broadly similar
among poultry ecologies after rarefaction. A smaller ecology-associated signal
is detectable, but most lineage-controlled gene-family associations are
supported by only one or two informative LIN9 populations.

The next analysis should therefore prioritise:

1. species-specific analyses;
2. explicit `meat` versus `live poultry` contrasts;
3. minimum informative-strata requirements / effect replication across LIN9;
4. year-aware sensitivity analysis;
5. direct examination within common LIN9 populations shared among ecologies.


## Meat versus live-poultry LIN9 analysis

The explicit binary contrast `meat` versus `live poultry` was run using LIN9
as the CMH stratification variable.

The analysis used 441 LIN9-assigned genomes:

```text
live poultry: 281
meat:         160
```

A total of 1,296 variable gene families were tested.

At BH q<0.05, **15 families were associated with meat**. The corresponding
`live` results are the exact reciprocal effects, as expected for a binary
grouping. Importantly, these are exactly the same 15 families identified in
the earlier three-level ecology analysis for the `meat` group; re-coding the
phenotype as meat-versus-live did not reveal an additional set of loci.

All 15 meat effects have an infinite CMH odds ratio, indicating perfect
separation in the informative LIN9 strata. Their support across genomic
backgrounds is limited:

```text
1 informative LIN9 stratum: 9 families
2 informative LIN9 strata: 5 families
3 informative LIN9 strata: 1 family
```

The only family supported by three informative LIN9 strata is:

```text
g01083_2
annotation: hypothetical protein
n genomes: 27
q = 0.0425
```

Five families are supported by two informative strata:

```text
g00375_2
g01039_2
g01428
g01478_2
g02163
```

The remaining nine are supported by only one informative LIN9 population.

One of the one-stratum hits, `g00464_2`, is annotated as a putative prophage
major tail sheath protein (`gpFI`), and `g01589` is annotated as a LexA
repressor. Most remaining hits are hypothetical proteins.

All 15 meat-associated families are also significantly depleted in the
`backyard` group in the original three-level analysis. Commercial-poultry
comparisons are generally uninformative or non-significant for these same
families. This suggests that the meat-versus-live signal is driven largely by
contrasts with backyard populations rather than by a broad, replicated
farm-to-retail accessory-genome programme.

### Interpretation

The binary meat-versus-live analysis does not provide evidence for a large,
general accessory-genome adaptation to retail meat. Instead, the significant
signals are sparse, dominated by perfect-separation effects, and usually
restricted to one or two LIN9 backgrounds.

The next critical analyses are therefore:

1. repeat meat-versus-live separately in *C. jejuni* and *C. coli*;
2. identify whether the 15 families co-occur as linked accessory blocks;
3. inspect the specific LIN9 populations contributing informative strata;
4. prioritise associations replicated across >=3 LIN9 populations;
5. add year-aware/restricted-permutation sensitivity analyses.


## Species-specific meat-versus-live analysis

The meat-versus-live LIN9-CMH analysis was repeated separately by species.

### *Campylobacter jejuni*

The analysis joined 302 *C. jejuni* genomes and retained 287 genomes with LIN9
assignments:

```text
live: 182
meat: 105
```

A total of 862 variable gene families passed the species-specific prevalence
filter. **No gene families remained significant at BH q<0.05.**

### *Campylobacter coli*

The analysis joined 165 *C. coli* genomes and retained 154 genomes with LIN9
assignments:

```text
live: 99
meat: 55
```

A total of 1,090 variable families passed the species-specific prevalence
filter. **Nineteen gene families were associated with meat at BH q<0.05.**

All 19 meat effects had infinite CMH odds ratios. Support across LIN9 backgrounds
remained sparse:

```text
1 informative LIN9: 11 families
2 informative LIN9s: 7 families
3 informative LIN9s: 1 family
```

The single family supported by three informative LIN9 backgrounds was
`g01083_2` (hypothetical protein).

All 15 significant meat-associated families from the combined-species analysis
were contained within the *C. coli* result. Four additional families became
significant only in the *C. coli*-specific analysis:

```text
g00587_1
g01458_2
g01475_2
g00535_2
```

All four are currently annotated as hypothetical proteins.

This demonstrates that the detectable LIN9-controlled accessory-genome signal
associated with retail meat is **species-specific and driven by C. coli**.
There is no corresponding FDR-significant signal in *C. jejuni*.

The combined-species analysis masks some C. coli-specific effects because
families can have different or non-informative distributions in C. jejuni.
Species-specific analyses should therefore be treated as primary for the
accessory-genome association component.

### Current interpretation

The strongest result is not a universal Campylobacter farm-to-retail accessory
signature. Rather:

1. *C. jejuni* shows no detectable LIN9-controlled meat-associated gene-family
   signal after multiple-testing correction.
2. *C. coli* shows a small set of meat-associated families.
3. Most C. coli hits are supported by only one or two informative LIN9
   backgrounds and therefore remain vulnerable to lineage-local effects.
4. The next test is whether the 19 C. coli families represent one or a few
   linked accessory elements and whether their direction is replicated across
   independent LIN9 populations.


## C. coli meat-associated hit context: linked blocks and finer lineage structure

The 19 significant *C. coli* meat-associated families were examined for
co-occurrence and for the LIN9 populations contributing to the CMH signal.

### Co-occurrence

The 19 families collapsed into only nine distinct presence/absence profiles
across the 165 *C. coli* genomes. Three exact co-occurrence blocks were evident:

```text
7-family block:
g00464_2, g00535_2, g01192_2, g01503_2, g01589, g01828, g02767

3-family block:
g01039_2, g01478_2, g02163

3-family block:
g01475_2, g01975_2, g02017_2
```

The seven-family block has pairwise Jaccard similarity 1.0 by definition.
The two three-family blocks likewise have pairwise Jaccard similarity 1.0.
Similarity is also high across many of the remaining hit families, indicating
that the 19 significant tests are not 19 independent ecological signals.

Notably, the seven-family block includes:

```text
g00464_2  gpFI  putative prophage major tail sheath protein
g01589    lexA  LexA repressor
```

which is compatible with at least part of the signal residing on linked
accessory/mobile DNA.

### The dominant LIN9 stratum

Every one of the 19 significant families shows the same strongest contrast in:

```text
LIN9 = 0_2_0_1_0_2_347_0_0
```

This LIN9 contains 17 genomes:

```text
live/backyard: 6
retail meat:   11
```

For **all 19 families**, carriage in this LIN9 is:

```text
live: 0/6
meat: 11/11
```

Thus the bulk of the CMH association is generated by one genomic population
in which the accessory families perfectly discriminate the sampled meat and
live isolates.

Other LIN9 populations provide limited additional support:

```text
0_2_0_1_0_2_108_0_0:
some meat carriage for g00375_2, g00587_1, g01083_2 and g01458_2

0_2_0_1_0_22_78_0_0:
meat carriage for g01039_2, g01428, g01478_2 and g02163

0_2_0_0_0_17_6_0_0:
one additional meat isolate carrying g01083_2
```

No significant hit showed a higher prevalence in live poultry in any mixed
LIN9 population.

### Finer LIN resolution resolves the dominant signal as sublineage structure

The dominant LIN9 population was examined through LIN10-LIN17.

At LIN10:

```text
0_2_0_1_0_2_347_0_0_0: 4 backyard, 11 meat
0_2_0_1_0_2_347_0_0_1: 2 backyard, 0 meat
```

Therefore the signal is not explained completely by LIN10.

However, at **LIN12** the mixed LIN10 population splits completely by ecology:

```text
0_2_0_1_0_2_347_0_0_0_0_0: 4 backyard, 0 meat
0_2_0_1_0_2_347_0_0_0_0_1: 0 backyard, 11 meat
```

The remaining two backyard isolates occupy the separate LIN10/LIN12 branch.

The 11 meat isolates are all ST13857 and sampled in 2023. The four backyard
isolates in the corresponding LIN10 population are ST13543 and sampled in
2023; the two additional backyard isolates are ST13857 sampled in 2022.

### Interpretation

This is a critical distinction for the manuscript.

The 19 accessory families do genuinely differentiate meat and live isolates
within the broader LIN9 population, and the contrast remains within LIN10.
However, the same isolates separate into a meat-exclusive LIN12 sublineage.
Consequently, the present data cannot distinguish:

```text
gene-specific / accessory-element adaptation to retail meat
```

from:

```text
ecological sorting of a finer genomic sublineage that happens to carry the
linked accessory element(s)
```

The conservative interpretation is therefore **finer-scale lineage sorting**,
not demonstrated within-lineage adaptation.

The result is nevertheless biologically informative: the accessory genes
identify a meat-associated *C. coli* subpopulation that is invisible at LIN9
and only becomes source-exclusive at LIN12. This provides a direct example of
why population resolution matters when interpreting pangenome associations.


## Resolution-sensitivity run: combined-species LIN10-LIN12

A follow-up CMH analysis was intended to repeat the *C. coli* meat-versus-live
test at LIN10, LIN11 and LIN12. The commands used the metadata file:

```text
campylobacter_panopticon_metadata_retail_LIN12.tsv
```

rather than the species-filtered:

```text
campylobacter_panopticon_metadata_Ccoli_LIN12.tsv
```

Therefore the resulting LIN10-LIN12 outputs are **combined-species analyses**
(n=441 LIN-assigned genomes), despite being written under directories named
`Ccoli_meat_vs_live_*`.

These outputs should be renamed or treated as combined-species sensitivity
analyses. The genuine *C. coli* LIN10-LIN12 analyses still need to be rerun.

### Combined-species resolution pattern

For the explicit meat-versus-live phenotype:

```text
LIN9:  15/1296 families significant at q<0.05
LIN10:  0/1296
LIN11:  0/1296
LIN12:  0/1296
```

The LIN9 hits generally retain small nominal p-values at LIN10 and LIN11, but
no longer survive FDR correction. At LIN12 the dominant signal collapses more
completely: most previously significant families have zero informative strata
because meat and live isolates have separated into different fine-scale
populations.

This provides descriptive support for a resolution-dependent interpretation:
the apparent accessory-genome association weakens as population structure is
controlled at finer genomic resolution.

However, because these runs pooled *C. jejuni* and *C. coli*, the primary
species-specific inference must be based on correctly rerun *C. coli* analyses
at LIN10-LIN12.


## C. coli population-resolution sensitivity

The correctly species-filtered *C. coli* meat-versus-live analysis was rerun
at progressively finer LIN levels. The cluster console reported 165 shared
*C. coli* genomes for each rerun.

Summary printed directly from the live result files:

```text
LIN9:  19/1090 significant; min q=0.02825; max informative strata=3
LIN10:  0/1090 significant; min q=0.1157
LIN11:  0/1090 significant; min q=0.1157
LIN12:  0/1090 significant; min q=1
```

Thus the FDR-significant accessory-genome association is present when
population structure is controlled at LIN9, but disappears already at LIN10.
At LIN12 there is no residual multiple-testing signal at all.

This supports a resolution-dependent interpretation: the apparent
meat-associated accessory signature in *C. coli* is largely attributable to
fine-scale lineage structure rather than a broadly replicated within-lineage
adaptation.

### Archive integrity note

A subsequently uploaded ZIP contained stale LIN10-LIN12 tables with
`n_total=441` / `n_in_group=160`, corresponding to the earlier accidental
combined-species runs, despite the cluster console showing the corrected
165-sample reruns and 1090-family summaries above. The uploaded archive should
therefore not be used as the authoritative copy of the corrected *C. coli*
LIN10-LIN12 tables until the live files are re-zipped from a clean archive.


## Corrected C. coli LIN-resolution archive validated

The freshly uploaded result archive was checked directly. The corrected
*C. coli*-specific LIN9-LIN12 tables are now internally consistent:

```text
LIN9:  n_total=154, n_meat=55, 1090 families, 19 q<0.05, min q=0.02825
LIN10: n_total=154, n_meat=55, 1090 families,  0 q<0.05, min q=0.11566
LIN11: n_total=154, n_meat=55, 1090 families,  0 q<0.05, min q=0.11566
LIN12: n_total=154, n_meat=55, 1090 families,  0 q<0.05, min q=1.0
```

Thus the earlier stale-archive problem is resolved for the authoritative
`Ccoli_meat_vs_live_LIN*` directories.

### Fate of the 19 LIN9 hits

All 19 LIN9-significant families have infinite CMH odds ratios at LIN9.
As structure is controlled more finely:

```text
LIN9:  informative strata among the 19 hits = 11 families with 1,
       7 with 2, 1 with 3

LIN10: 14 families with 1 informative stratum,
       5 with 2

LIN11: 18 families with 1 informative stratum,
       1 with 2

LIN12: 18 families with 0 informative strata,
       1 family with 1
```

At LIN10 and LIN11 the same families retain nominal p-values around
0.0016-0.0025, but none survive FDR correction. At LIN12, 18/19 lose all
informative mixed-source strata and all q-values are 1.0.

The only LIN9 hit retaining one informative LIN12 stratum is `g01083_2`;
it is not significant at LIN12.

This is strong evidence that the apparent accessory-genome association is
resolution-dependent and largely resolves into finer population structure.


## PIRATE synteny of the 19 C. coli meat-associated families

The 19 LIN9-significant *C. coli* meat-associated families were mapped onto
PIRATE connected and syntenic blocks.

The result shows clear **physical clustering of several subsets**, but not one
single 19-gene or seven-gene contiguous element.

### Strongly supported linked regions

A prominent connected/syntenic region contains several of the previously
identified exact co-occurrence profiles:

```text
g01039_2, g01475_2, g01478_2, g02163
```

occur together in a single syntenic block, and an adjacent/related block
contains:

```text
g01083_2, g01475_2, g01975_2, g02017_2
```

This physically links members of the two three-family carriage profiles and
`g01083_2`, supporting a larger accessory region rather than independent loci.

A second region contains:

```text
g00535_2, g01589, g02767
```

with another syntenic block containing:

```text
g00535_2, g01589, g01828
```

Thus four members of the seven-family exact carriage profile are physically
clustered.

A third region links:

```text
g00587_1, g01458_2, g01503_2
```

with additional nearby/alternative blocks involving subsets of these same
families.

A fourth local chain links:

```text
g00375_2, g01083_2, g01975_2
```

and:

```text
g00375_2, g01266_2
```

### Families not demonstrated to be in one contiguous block

`g00464_2` and `g01192_2`, although part of the seven-family identical
presence/absence profile, appear as separate single-family syntenic blocks in
the PIRATE output. Therefore identical carriage across the sampled genomes
does not imply that the full seven-family profile is a single physical element.

Similarly, `g01428` appears in multiple graph contexts and is linked in some
blocks to `g01589` or `g01458_2`, but is not part of one consistently recovered
large block containing all meat-associated hits.

### Interpretation

The 19 significant gene-family tests should not be interpreted as 19
independent ecological adaptations. PIRATE synteny supports several physically
linked accessory regions, while other families are spatially separate but
co-inherited in the same fine-scale meat-associated sublineage.

The accessory signal is therefore best represented as a small number of
lineage-associated accessory regions plus additional co-inherited loci.
Combined with the disappearance of the association at LIN10 and finer
population control, this further supports **fine-scale lineage sorting** over
independent gene-by-gene adaptation to retail meat.

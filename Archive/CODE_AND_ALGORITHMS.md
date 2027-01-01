# Code Walkthrough and Algorithms

This document explains the implementation and computational algorithms used in
the Parkinson's gene-expression project. It complements
[PROJECT_EXPLANATION.md](./PROJECT_EXPLANATION.md), which covers project framing,
scientific interpretation, limitations, and a suggested write-up outline.

## 1. Repository map

| File | Code responsibility |
|---|---|
| [PoC.py](./PoC.py) | Fetch/process the Allen Human Brain Atlas expression data and inspect gene-list counts. |
| [clean_gwas.py](./clean_gwas.py) | Filter Parkinson GWAS rows, split/normalize mapped genes, match symbols to Atlas columns, and write the gene list. |
| [score_regions.py](./score_regions.py) | Current primary region analysis: maps labels, retains left/midline regions, scores strict and broad gene lists, and writes tables plus a plot. |
| [pd_spatial_vulnerability.py](./pd_spatial_vulnerability.py) | Earlier alternate analysis that scores all regions with numeric IDs and writes outputs under `results/`. |
| [requirements.txt](./requirements.txt) | Lists Python packages used by the project. |

Input data:

- `gwas-association.tsv`: GWAS Catalog export.
- `brain_expression.csv`: regional expression matrix with regions as rows and genes as columns.
- `pd_gene_list.csv`: cleaned and Atlas-matched gene records produced by `clean_gwas.py`.

`score_regions.py` writes its outputs to the current working directory. The older
`pd_spatial_vulnerability.py` creates an output directory, `results/` by default.

## 2. End-to-end algorithm

### High-level flow

```text
1. Fetch/prepare the Allen expression matrix with `PoC.py` (if it is not already present)
2. Filter GWAS Catalog rows for Parkinson disease and p < 5e-8
3. Parse mapped-gene strings into individual symbols
4. Apply documented aliases and form strict/broad gene sets
5. Match gene symbols to the expression matrix columns
6. Map expression row IDs to hemisphere-prefixed atlas region names
7. Keep left-hemisphere parcels and midline brainstem parcels
8. For each retained region and for both strict and broad lists:
      a. calculate average expression of broad matched genes
      b. generate random same-size gene sets
      c. compare observed score with random-set scores
      d. calculate z-score and empirical one-sided p-value
9. Adjust regional p-values using Benjamini-Hochberg FDR
10. Print results for the pre-specified prediction regions and save CSVs/chart
```

The current script retains 42 left/midline regions from the 83-region expression
matrix. Its randomization is a gene-set randomization, not a spatial permutation
test. The earlier script `pd_spatial_vulnerability.py` follows a separate flow
over all 83 regions.

## 3. Mathematical definitions

Let:

- \(R\) be the number of regions in the analysis (42 in current `score_regions.py`;
  the raw expression matrix has 83).
- \(G\) be the number of genes in the expression matrix (15,633).
- \(D\) be the set of matched Parkinson-associated genes.
- \(K = |D|\) be the size of that matched set.
- \(X_{r,g}\) be the expression value for region \(r\) and gene \(g\).
- \(B\) be the number of random gene-set permutations.

### 3.1 Observed region score

For each region, the code calculates the arithmetic mean expression across the
matched genes:

\[
S_r = \frac{1}{K}\sum_{g \in D} X_{r,g}
\]

In the script, this is:

```python
disease_score = expression.loc[:, matched_genes].mean(axis=1)
```

The result has one score for every region. The score is a descriptive mean; it is
not a risk probability, a patient/control difference, or proof of causal
vulnerability.

### 3.2 Random-gene null scores

For permutation \(b\), a set \(D_b\) of \(K\) gene columns is sampled from all
expression columns without replacement. For region \(r\), the null score is:

\[
S_{r,b}^{(0)} = \frac{1}{K}\sum_{g \in D_b} X_{r,g}
\]

This produces \(B\) null scores per region. The current default is \(B=10{,}000\).
The random seed defaults to 42 so that the pseudo-random draws can be reproduced
with the same software behavior and inputs.

The sampled universe includes all Atlas expression columns. It does not match
random genes to Parkinson genes by expression mean, expression variance, probe
quality, or other gene-level properties. The null therefore relies on an
assumption that uniform sampling from the Atlas gene set is an appropriate
comparison for the question.

### 3.3 Null-standardized score

For each region, the code calculates the mean and sample standard deviation of
the \(B\) random-set scores:

\[
\mu_r^{(0)} = \operatorname{mean}_{b}(S_{r,b}^{(0)}), \qquad
\sigma_r^{(0)} = \operatorname{sd}_{b}(S_{r,b}^{(0)})
\]

Then:

\[
Z_r = \frac{S_r-\mu_r^{(0)}}{\sigma_r^{(0)}}
\]

A positive value means the disease-gene mean is above the random-set mean for
that region. A zero null standard deviation results in an undefined (`NaN`)
z-score rather than division by zero.

### 3.4 Empirical one-sided p-value

The script counts null scores greater than or equal to the observed score:

\[
p_r = \frac{1 + \sum_{b=1}^{B} I(S_{r,b}^{(0)} \ge S_r)}{B+1}
\]

The `+1` in numerator and denominator is a finite-simulation pseudocount. It
prevents reporting a p-value of exactly zero just because no sampled random set
exceeded the observed score. The test is one-sided: it specifically asks whether
the disease-gene score is unusually high.

### 3.5 Benjamini-Hochberg adjustment

There are \(R\) regional p-values. The code sorts them from smallest to largest,
scales the p-value at rank \(i\) by \(R/i\), enforces monotonicity from largest
rank back to smallest, then returns values in the original region order:

\[
q_{(i)} = \min_{j \ge i}\left(\frac{R}{j}p_{(j)}\right)
\]

Adjusted values are capped at 1. This addresses the multiplicity of regional
tests under the assumptions of the correction. It does not make an invalid null
valid and does not correct spatial autocorrelation.

## 4. `PoC.py`: expression-data preparation

### Imports

```python
import abagen
import pandas as pd
```

- `abagen` fetches atlas resources and maps Allen Human Brain Atlas samples to
  atlas regions.
- `pandas` reads the prepared disease-gene list.

### Fetch atlas and estimate expression

```python
atlas = abagen.fetch_desikan_killiany()
expression = abagen.get_expression_data(atlas['image'], atlas['info'])
```

`fetch_desikan_killiany()` returns the Desikan-Killiany atlas image and
information needed for parcellation. `get_expression_data()` uses these
resources to assign tissue samples to regions and return a gene-expression table.
The exact normalization, donor handling, and other settings are those provided
by the installed `abagen` version and its defaults in this script.

### Save and inspect the matrix

```python
expression.to_csv('brain_expression.csv')
print(expression.shape)
```

The CSV is written to the current working directory. Running the script will
overwrite an existing file of the same name. The printed shape is a basic
sanity-check of region and gene counts.

### Count prepared genes

```python
gene_df = pd.read_csv("pd_gene_list.csv")
strict_matched = set(gene_df.loc[gene_df["list"] == "strict", "gene"])
broad_matched = set(gene_df.loc[gene_df["matched"], "gene"])
print(len(strict_matched), len(broad_matched))
```

The first selection counts unique records labelled `strict`; the second counts
all rows marked as matched, which includes strict and broad-only matched genes.
`set` removes duplicate symbols. These lines only report counts; they do not
perform the regional enrichment analysis.

## 5. `clean_gwas.py`: GWAS processing algorithm

### Load and inspect the catalog

```python
gwas = pd.read_csv("gwas-association.tsv", sep="\t", low_memory=False)
```

The file is read as tab-separated data. Shape and common-trait printouts are
exploratory checks to confirm the input loaded and show the trait vocabulary.

### Filter rows in two stages

```python
risk = gwas[gwas["MAPPED_TRAIT"] == "Parkinson disease"].copy()
risk = risk[risk["P-VALUE"] < 5e-8].copy()
```

1. Keep rows whose mapped trait exactly equals `Parkinson disease`.
2. Keep only rows with p-value below the genome-wide significance threshold.

The row counts printed after each stage let the user check how much data remains.

### Split mapped-gene fields

```python
def split_genes(cell: str) -> list[str]:
    parts = re.split(r"\s*,\s*|\s+-\s+", cell)
    return [p.strip() for p in parts if p.strip()]
```

The regular expression recognizes commas and a spaced hyphen as separators.
Each part is whitespace-trimmed and empty parts are ignored. The function returns
a list because one GWAS row can map to multiple genes.

### Build broad and strict sets

Every non-missing mapped-gene cell from the significant Parkinson rows is split
and added to `broad_raw`. A set stores unique symbols only.

The strict rows are selected with:

```python
strict_rows = risk[risk["INTERGENIC"] == 0]
```

Their mapped genes are collected into `strict_raw`. This is the project's
operational definition of a strict gene list; the annotation itself does not
prove that a gene causes the disease.

### Correct aliases and match to expression columns

The `ALIASES` dictionary provides three gene-symbol substitutions. Set
comprehensions apply those substitutions, preserving every gene without an alias.
The script reads only the header of `brain_expression.csv` (`nrows=0`) and uses
its columns as the available gene universe.

Set intersections find strict and broad genes present in the Atlas. Set
subtraction gives the unmatched broad genes. The script first prints raw
pre-alias matching counts for diagnosis, then calculates and saves the
alias-corrected final matches.

### Classify unmatched genes and write output

A regular expression flags symbols with selected suffix patterns such as
`-AS...`, `-DT`, or a trailing `P` plus digits. This is a naming-based diagnostic,
not a verified biological annotation.

The output record construction avoids duplicate strict rows:

1. Matched strict genes are written with `list="strict"`.
2. Matched broad genes not already strict are written with `list="broad_only"`.
3. Unmatched broad genes are written with `list="broad"` and `matched=False`.

The resulting table is saved as `pd_gene_list.csv`. This file is the handoff
between cleaning and the regional scoring pipeline.

## 6. `score_regions.py`: current primary analysis

This is the script to run for the current labeled, left/midline analysis:

```powershell
python score_regions.py
```

### Imports, settings, and predictions

- `abagen` fetches atlas metadata so numeric expression-row IDs can be mapped to
  hemisphere and anatomical labels.
- `matplotlib.pyplot` draws the final bar chart.
- `numpy` handles arrays, random sampling, and FDR arithmetic.
- `pandas` reads CSVs, selects columns, and writes result tables.

`N_PERMUTATIONS = 10000` controls the random gene sets generated for each scoring
run. With the plus-one p-value formula, the smallest reportable p-value is
`1 / (10000 + 1)`. `SEED = 42` makes random selections reproducible.

`PREDICTED_REGIONS` contains the three regions the author intends to check:
`B_brainstem`, `L_putamen`, and `L_caudate`. The comment asks that predictions be
written before viewing results to reduce post-hoc selection. The atlas has no
dedicated substantia nigra parcel, so brainstem is a coarse proxy, not an
equivalent structure.

### Load expression and name atlas regions

```python
expression = pd.read_csv("brain_expression.csv", index_col=0)
atlas = abagen.fetch_desikan_killiany()
info = pd.read_csv(str(atlas["info"])).set_index("id")
```

The expression CSV is loaded with its first column as the region index.
`fetch_desikan_killiany()` retrieves atlas metadata; `str(...)` makes its file
path acceptable to `pandas.read_csv`. The metadata is indexed by atlas `id`.

The following list comprehension replaces each numeric expression row ID with a
readable name made from its hemisphere and label, such as `L_putamen`. This join
depends on the atlas IDs being the same in both files; it was checked against the
local data.

### Restrict to left hemisphere and brainstem

```python
keep = [r for r in expression.index if r.startswith("L_") or r.startswith("B_")]
expression = expression.loc[keep]
```

The script retains left-hemisphere parcels and labels beginning with `B_` for
midline brainstem. The code comments explain the choice: the Allen atlas has
uneven donor coverage in the right hemisphere, while brainstem is relevant to
Parkinson's disease. This results in 42 retained regions in the current data.

The next check finds rows that are entirely missing and stops with an assertion
if any remain. Without that check, an all-NaN region could produce meaningless
statistics. The script prints the retained region and gene counts.

### Load gene sets

`pd_gene_list.csv` is read. The strict set contains rows whose `list` value is
`strict`; the broad set contains all rows marked `matched`. The broad list
therefore includes matched strict and matched broad-only genes. The script prints
the two set sizes.

### `adjust_fdr(p_values)`

This helper applies the Benjamini-Hochberg procedure with NumPy, avoiding an
additional runtime dependency:

1. Sort p-values while retaining their original indices.
2. Multiply each sorted p-value by `number_of_tests / rank`.
3. Apply a reverse cumulative minimum to enforce monotonicity.
4. Put adjusted values back in the original order and cap at 1.

These are adjusted values for the tested regions. FDR correction does not change
the randomization into a spatial null.

### `score_regions(expression, genes, n_permutations, seed)`

This is the core algorithm:

1. Create a seeded NumPy random generator.
2. Convert the expression DataFrame to a NumPy array; rows are retained regions
   and columns are genes.
3. Sort the input gene set and look up each gene's column position. This
   deterministic ordering ensures the observed score uses the requested genes.
4. Calculate the observed mean expression across those gene positions for each
   row (`axis=1`).
5. Allocate `n_permutations x number_of_regions` for random-set scores.
6. For each permutation, sample the same number of gene columns from the whole
   expression matrix, without replacement, and calculate the regional mean.
7. Calculate each region's z-score by comparing the observed mean with the null
   mean and standard deviation.
8. Calculate the one-sided empirical p-value as
   `(1 + number of null scores >= observed) / (n_permutations + 1)`.
9. Adjust those regional p-values with `adjust_fdr`.
10. Return a DataFrame containing `real_score`, `z`, `p_naive`, and `q_fdr`,
    sorted by decreasing z-score.

This tests whether the matched gene-set mean is high relative to random
same-size gene sets drawn from all Atlas genes. It does not match random genes by
expression level, variance, or probe quality, and it does not preserve brain
spatial structure.

### Run strict and broad analyses

The loop calls `score_regions` once with `strict_matched` and once with
`broad_matched`. Each result is written to the project directory as
`region_scores_strict.csv` or `region_scores_broad.csv`. It prints the top eight
rows, counts with q-value below 0.05, counts with uncorrected p-value below 0.05,
and the pre-listed prediction regions.

The prediction lookup uses `.loc[PREDICTED_REGIONS]`. If a prediction name is
misspelled or absent, pandas raises a `KeyError` rather than silently skipping it.
All three listed names exist in the current filtered labels.

### Plot and runtime note

The chart uses broad-list z-scores for all 42 retained regions. Red bars have
`q_fdr < 0.05`; grey bars do not. It writes `top_regions.png` in the current
working directory. This is a bar chart, not a brain-surface map.

The broad gene set is scored again for plotting instead of reusing the broad
result from the loop. Since the same seed is used, it repeats the same broad
randomization and does extra computation. As written, a complete run performs
10,000 strict permutations, 10,000 broad permutations, then another 10,000 broad
permutations for the plot.

### Interpretation limits

The script comments correctly identify the key limits:

- The null randomizes gene identities and ignores gene co-expression and spatial
  autocorrelation.
- The Allen donors are healthy, so the scores describe normal atlas expression,
  not disease-induced expression.
- Brainstem is not the substantia nigra; Desikan-Killiany has no dedicated
  substantia nigra parcel.

The output should be described as exploratory gene-set expression enrichment,
not proof that expression causes Parkinson's regional damage.

## 7. Earlier alternate script: `pd_spatial_vulnerability.py`

### Imports and constants

The script imports:

- `argparse` for configurable command-line options.
- `re` for gene-field splitting.
- `Path` for file paths.
- `matplotlib.pyplot` for the chart.
- `nibabel` for optional NIfTI input/output.
- `numpy` and `pandas` for numerical and table operations.

`ALIASES` contains the same three known symbol substitutions as the cleaner. The
alias table inside this pipeline is not applied to the pre-cleaned list again;
the pipeline reads the matched values in `pd_gene_list.csv`.

### `split_gene_field(value)`

This helper handles a single gene-field value. It returns an empty list for
missing input, splits strings on comma or spaced hyphen, strips whitespace, drops
empty entries, and applies aliases.

**In the current version, `main()` does not call this helper.** It remains a
utility for a future version that reads GWAS rows directly instead of consuming
`pd_gene_list.csv`.

### `benjamini_hochberg(p_values)`

This function returns adjusted p-values:

1. Convert to a floating-point NumPy array.
2. Record the order that sorts p-values.
3. Scale sorted p-values by total-test-count divided by their rank.
4. Apply a reverse cumulative minimum to ensure monotonic adjusted values.
5. Restore the input order and cap at 1.

The returned array aligns with the input p-value order, which allows it to be
added to the regional ranking table.

### `moran_spatial_proxy(expression)`

This function computes correlations between consecutive expression rows. It
returns an overall flattened-value correlation and one gene-profile correlation
per adjacent row pair.

The helper's historical name is not a claim that it calculates a formal Moran's I
statistic. There is no anatomical neighbour matrix or coordinate-based spatial
model here. Its output is a descriptive row-order proxy only and is not used to
calculate the p-values.

### `load_gene_lists(gene_list_path)`

This function reads the prepared gene CSV and builds:

- A list of rows that are both labelled `strict` and matched.
- A list of every row marked matched.

It returns `(strict_genes, matched_genes)`. In `main()`, these are filtered once
more against the actual expression columns so that absent symbols are not passed
to pandas column selection.

### `run_permutation(expression, matched_genes, n_permutations, seed)`

The function performs the core score and null calculation:

1. Create a NumPy random generator using the provided seed.
2. Calculate observed gene-set mean expression by region.
3. Convert the expression column names into the sampling universe.
4. Allocate an array sized `regions x permutations`.
5. For each permutation, choose the same number of genes as the observed set,
   without replacement, and calculate their mean expression in each region.
6. Calculate per-region null means and sample standard deviations.
7. Compute z-scores and one-sided empirical p-values.
8. Convert the null array to a DataFrame whose rows are regions and columns are
   individual permutations.

The function returns four objects:

```text
disease_score, z_scores, p_values, null_table
```

The broad and strict analyses call the same function with different gene lists.
They use the same seed, which makes the comparisons reproducible and means they
start from the same random-number sequence. It does not make their null
distributions identical because the sample sizes differ.

### `save_brain_map(atlas_image, scores, output_path)`

This optional utility reads a NIfTI-1 atlas, makes a floating-point image, and
assigns each score to voxels whose integer label equals the corresponding score
index. It saves the result using the input image affine and header.

The function assumes atlas IDs and the score index agree exactly. It does not
join region names, validate registration, or confirm that every label exists.
Do not interpret the map until the atlas and label correspondence are verified.

### `main()`: inputs and validation

`argparse` defines six options:

| Option | Default | Purpose |
|---|---|---|
| `--expression` | `brain_expression.csv` | Regional expression CSV. |
| `--gene-list` | `pd_gene_list.csv` | Prepared GWAS/Atlas gene table. |
| `--permutations` | `10000` | Number of random gene sets. |
| `--seed` | `42` | Random-number seed. |
| `--output-dir` | `results` | Folder for generated outputs. |
| `--atlas-image` | unset | Optional NIfTI atlas for map export. |

The function checks required input paths and raises `FileNotFoundError` if either
is missing. It creates the output directory and reads the expression matrix with
its first CSV column as row index.

### `main()`: primary analysis and outputs

The broad matched set is passed to `run_permutation`. FDR-adjusted p-values and
the returned scores are combined into a regional table. It is sorted in
descending z-score order and written to:

- `region_ranking.csv`: all regional results.
- `top_20_regions.csv`: first 20 sorted regions.
- `naive_null_scores.csv`: each random-set score for each region.

The score table currently uses the expression matrix's row index as `region`.
These are numeric IDs rather than anatomical names.

### `main()`: strict sensitivity analysis

If at least two strict matched genes exist, the function runs the same algorithm
for strict genes and writes `strict_region_ranking.csv`. Comparing strict and
broad rankings tests sensitivity to the gene-mapping definition, but neither
analysis is spatially corrected.

### `main()`: descriptive row correlations and plot

The proxy correlations are written to `adjacent_profile_correlations.csv`.
The code takes the top 20 regions, reverses their order for a horizontal bar
plot, and colors each bar based on whether its q-value is below 0.05. It writes
`top_regions.png`. This is a ranking chart, not a spatial brain rendering.

When `--atlas-image` is supplied, the optional NIfTI writer saves
`pd_z_score.nii.gz`. The script ends by printing top regions, the count of
naive FDR q-values below 0.05, and an explicit warning that no valid spatial
null has been performed.

## 8. Computational cost and storage

Let \(R\) be regions, \(K\) matched genes, and \(B\) permutations.

- Observed score calculation: approximately \(O(RK)\).
- Null calculation: approximately \(O(BRK)\), because each permutation computes
  means across \(K\) genes for \(R\) regions.
- Null matrix memory: \(O(RB)\) floating-point values.
- Saved null CSV: also scales with \(R \times B\), plus CSV formatting overhead.
- Region sorting and FDR adjustment: approximately \(O(R \log R)\).

At 42 regions and 10,000 permutations, the current script's null arrays are
moderate in size. `score_regions.py` does not save the full null matrix. It does
repeat the broad permutations for the plot, so a full run performs 30,000
permutation iterations in total. The older `pd_spatial_vulnerability.py` instead
saves its null scores and analyzes all 83 regions. For large multi-disease
analyses, plan computation and storage explicitly.

## 9. Reproducible command examples

Run the current primary analysis:

```powershell
python score_regions.py
```

This script currently fixes its permutation count and seed as constants near the
top of the file. The earlier alternate script accepts command-line options for a
smaller test:

```powershell
python pd_spatial_vulnerability.py --permutations 1000 --seed 42 --output-dir results\check
```

To run the older script with its default 10,000 permutations:

```powershell
python pd_spatial_vulnerability.py --permutations 10000 --seed 42 --output-dir results\final_seed42
```

Optional NIfTI export:

```powershell
python pd_spatial_vulnerability.py --atlas-image "path\to\verified_atlas.nii.gz" --output-dir results\with_map
```

Use the map option only after confirming the integer labels in the supplied atlas
correspond to the numeric region IDs in the expression data.

## 10. What the algorithms do not do

- They do not compare patient brain samples with healthy controls.
- They do not establish that mapped GWAS genes are causal.
- They do not estimate gene expression in diseased tissue.
- They do not preserve or model brain spatial autocorrelation.
- They do not use a valid BrainSMASH or Neuromaps spatial permutation.
- They do not control the random-gene sets for expression level, variance, or
  microarray probe characteristics.
- The older script does not translate numeric region IDs into anatomical names;
  the current script does, using atlas metadata that should still be verified.
- They do not validate the optional atlas NIfTI's registration or label table.

These are limits on interpretation, not merely missing code comments. They should
be stated in any write-up and addressed in later analyses where feasible.


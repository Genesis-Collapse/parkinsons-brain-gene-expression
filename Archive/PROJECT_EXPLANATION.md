# Parkinson's Disease Gene Expression and Regional Vulnerability

## 1. Positioning this as the main topic

This project can be the **main topic** of your internship write-up. It has a
specific biological question, a computational approach, real public datasets, and
clear next steps. Frame the write-up around the research question and the work you
have carried out; do not present it as a side project or claim that the current
pilot has already settled the biology.

It is a viable preliminary computational research topic for an INSA-NASI
internship application or write-up, especially if you show initiative, sound data
handling, reproducibility, and an understanding of the scientific limitations.
The current analysis is not yet complete enough to support a strong biological
conclusion.

The central question is understandable and scientifically interesting:

> Are Parkinson's disease-associated genes more highly expressed in some human
> brain regions than would be expected from randomly selected genes?

The current work already demonstrates a useful pipeline: it processes GWAS
associations, matches gene symbols against Allen Human Brain Atlas expression data,
computes regional scores, compares them with random-gene sets, and corrects
region-wise p-values for multiple testing.

### What the current results say

- The expression matrix has **83 regions and 15,633 gene columns**.
- The prepared Parkinson gene list contains **120 strict matched genes** and
  **157 broad matched genes** after alias correction.
- The current `score_regions.py` maps atlas IDs to hemisphere-prefixed region names
  and retains **42 left-hemisphere/midline regions** for scoring.
- The expected prediction labels (`B_brainstem`, `L_putamen`, `L_caudate`) are
  present in the current expression data after relabeling.
- The output is a **gene-set expression enrichment analysis**, not an analysis of
  patient brain tissue, disease progression, or causal mechanisms.
- The random-gene comparison and FDR correction are currently **naive with respect
  to spatial dependence**. They do not establish spatially corrected significance.
- `score_regions.py` has now been run with its defaults (10,000 permutations,
  seed 42). Both output tables contain 42 regions, and neither list has a region
  with naive FDR q-value below 0.05.
- The broad list's top-ranked region is `L_superiorfrontal` (z = 1.639,
  q = 0.478). The pre-listed `B_brainstem`, `L_putamen`, and `L_caudate` regions
  do not show unusually high scores in this run.
- The `results/` folder contains files from the earlier
  `pd_spatial_vulnerability.py` pipeline. Do not treat those as outputs from
  `score_regions.py`.

Consequently, the appropriate current conclusion is that this is an **exploratory
pilot**. Avoid stating that a particular region has been shown to be selectively
vulnerable, or that its gene expression causes Parkinson's disease.

### What to complete before presenting it as a result

1. **Verify the anatomical labels.** `score_regions.py` now joins IDs to atlas
   labels, but the ID-to-name mapping and the use of `B_brainstem` as a coarse
   midline proxy should be independently confirmed before interpretation.
2. **Implement and validate a spatial null.** The current adjacent-row correlation
   is explicitly only a proxy: CSV row order is not a verified anatomical
   neighbourhood. Obtain a compatible surface/volume mapping and use an
   appropriate spatial surrogate method (for example, an atlas-compatible spin
   permutation or BrainSMASH model). Compare the naive and spatial results.
3. **Make the statistical question and null explicit.** The code compares a
   disease-gene mean with random same-size gene sets. This is not equivalent to a
   case-control test and does not by itself control for gene-level properties such
   as expression level, variance, or detectability.
4. **Check biological interpretation.** After mapping region names, compare
   findings with a clearly cited anatomical reference for Parkinson's disease.
   Do not select or alter an analysis to force a desired match.
5. **Record data provenance and versions.** State the GWAS Catalog download date,
   GWAS trait and significance threshold, Allen Atlas / `abagen` processing
   options, gene-alias choices, software versions, random seed, and permutation
   count.
6. **Run sensitivity checks.** Compare strict vs broad gene lists and, where
   feasible, reasonable GWAS filtering or gene-matching choices. Explain why each
   sensitivity analysis is scientifically justified.
7. **Keep the result reproducible.** Save command, configuration, logs, and outputs
   from one fixed final run. Do not mix 1,000- and 10,000-permutation outputs.

For an internship **application statement**, make this the central project:
introduce the selective-vulnerability question, describe the data and pilot
pipeline, then state that your proposed research will map the regions correctly
and test the result with a spatially appropriate null model. This presents a
substantive research plan without overstating preliminary results. For a **final
report or abstract**, complete those steps first or clearly label the current
result preliminary and uncorrected for spatial dependence. Program eligibility
and selection criteria are separate from the scientific quality of this project
and should be checked in the current official program announcement.

## 2. Research question and concepts

All nucleated cells generally contain the same genes, but genes are not expressed
at equal levels in every tissue or brain region. A GWAS identifies genetic variants
associated with a trait; catalog records may map variants to one or more nearby or
candidate genes. The project asks whether the expression profiles of a Parkinson's
gene set vary across brain regions in a way that stands out against random gene
sets of the same size.

Key terms:

- **Gene expression:** a measured abundance of a gene's transcript in a sample.
  It is not a direct measurement of protein abundance, gene function, or disease
  activity.
- **Atlas/parcellation:** a standard map that assigns brain locations to named
  regions. A region ID is only useful biologically after it is joined to the
  corresponding label table.
- **GWAS:** a study testing genetic variants for association with a trait in
  people. A mapped gene is a candidate mapping, not necessarily the causal gene.
- **Strict list:** in this project, genes mapped on GWAS rows with
  `INTERGENIC == 0`.
- **Broad list:** all genes parsed from significant GWAS mapped-gene fields,
  including neighbouring/intergenic mappings. The current primary analysis uses
  the broad list.
- **Permutation/null distribution:** a reference distribution generated by
  repeatedly sampling random gene sets. Here it estimates how the mean expression
  of equally sized random sets compares with the disease-associated set.
- **FDR:** false-discovery-rate correction for multiple regional tests. FDR
  correction does not correct a misspecified null or spatial dependence.
- **Spatial autocorrelation:** nearby brain regions can have similar expression
  because of their anatomical proximity. A spatial null must preserve relevant
  spatial structure; arbitrary CSV ordering does not do this.

## 3. Project files and their roles

| File | Role |
|---|---|
| `PoC.py` | Original proof of concept: fetch/process the atlas expression data and print the matched-gene counts from the prepared list. |
| `clean_gwas.py` | Original GWAS cleaning/exploration script. It filters Parkinson associations, parses genes, applies aliases, matches genes to the Atlas, and writes `pd_gene_list.csv`. |
| `score_regions.py` | Current primary region-scoring script. It names atlas regions, keeps left-hemisphere regions plus brainstem, scores strict and broad gene lists, and writes CSVs and a chart. |
| `pd_spatial_vulnerability.py` | Earlier alternate pipeline. Its outputs in `results/` are separate from the current `score_regions.py` outputs. |
| `gwas-association.tsv` | Local GWAS Catalog export used by `clean_gwas.py`. |
| `brain_expression.csv` | Regional expression matrix generated by `PoC.py` using `abagen`. |
| `pd_gene_list.csv` | Gene-symbol list generated by `clean_gwas.py`, with `gene`, `list`, and `matched` columns. |
| `region_scores_strict.csv`, `region_scores_broad.csv`, `top_regions.png` | Current outputs from `score_regions.py`, written in the current working directory. |
| `results/` | Outputs from the earlier `pd_spatial_vulnerability.py` run. These are generated results, not source data or results from the current primary script. |
| `requirements.txt` | Python package names required by the pipeline. For a formal submission, pin tested versions in a lock file or versioned environment specification. |
| `PROJECT_EXPLANATION.md` | This guide. |

### Preserve the source data

`PoC.py` writes `brain_expression.csv`; `clean_gwas.py` writes
`pd_gene_list.csv`; and `score_regions.py` writes its score CSVs and chart in the
current working directory. Running them again can overwrite those outputs. Keep a
backup before regenerating inputs or use separate working copies for a final run.
The older `pd_spatial_vulnerability.py` writes into `results/`. The raw GWAS TSV
and original source scripts should be retained unchanged unless you intentionally
edit them.

## 4. Data flow

```text
gwas-association.tsv
        |
        v
clean_gwas.py ---- reads brain_expression.csv column names
        |                         ^
        v                         |
pd_gene_list.csv                  |
                                  |
PoC.py -- abagen --> brain_expression.csv
                                  |
                                  v
score_regions.py
        |
        +--> region_scores_strict.csv
        +--> region_scores_broad.csv
        +--> top_regions.png

Earlier alternative (not the current primary script):
pd_spatial_vulnerability.py --> results\*
```

Suggested execution order when rebuilding data from the original sources:

```powershell
python PoC.py
python clean_gwas.py
python score_regions.py
```

The first command can download/process Atlas data and may take time. If a valid
`brain_expression.csv` already exists, do not rerun it unnecessarily.
The current scoring script uses 10,000 permutations and seed 42 as constants near
the top of `score_regions.py`.

## 5. Detailed explanation of `PoC.py`

The original file is deliberately a compact proof of concept. It is not the full
statistical analysis.

### Imports

```python
import abagen
import pandas as pd
```

- `abagen` provides access to the Allen Human Brain Atlas and processes donor
  microarray samples into atlas-region expression data.
- `pandas` is used to read the prepared gene-list CSV and handle tabular data.

### Fetch atlas and expression

```python
atlas = abagen.fetch_desikan_killiany()
expression = abagen.get_expression_data(atlas['image'], atlas['info'])
```

- `fetch_desikan_killiany()` obtains the Desikan-Killiany atlas resources expected
  by `abagen`. The returned dictionary contains an atlas image and region
  information.
- `get_expression_data(...)` maps Allen donor samples to atlas regions and
  returns a table with regions as rows and genes as columns, subject to the
  library's processing and quality-control defaults.
- Exact preprocessing choices are important in a formal methods section. The
  current script relies on `abagen` defaults rather than documenting each option
  explicitly.

### Save and inspect the expression matrix

```python
expression.to_csv('brain_expression.csv')
print(expression.shape)
```

- Writes the expression matrix to the current working directory. This overwrites
  an existing file with the same name.
- Prints `(number_of_regions, number_of_genes)` as a quick sanity check. The
  current file has 83 regions and 15,633 gene columns, apart from the row-label
  column when read from CSV.

### Read gene list and print counts

```python
gene_df = pd.read_csv("pd_gene_list.csv")
strict_matched = set(gene_df.loc[gene_df["list"] == "strict", "gene"])
broad_matched = set(gene_df.loc[gene_df["matched"], "gene"])
print(len(strict_matched), len(broad_matched))
```

- Reads the gene table prepared by `clean_gwas.py`.
- Selects genes whose classification is `strict`.
- Selects all rows with `matched == True`, including strict and broad-only matched
  genes.
- Converts the selected symbols to sets to remove duplicates, then prints the
  number of unique genes in each group.

The commented-out GWAS lines are old exploratory notes and do not execute. This
file does not calculate region scores, p-values, or FDR.

## 6. Detailed explanation of `clean_gwas.py`

### Imports and catalog loading

```python
import pandas as pd
import re
gwas = pd.read_csv("gwas-association.tsv", sep="\t", low_memory=False)
```

- `pandas` loads and filters the tab-separated catalog.
- `re` provides regular-expression splitting for mapped-gene strings.
- `sep="\t"` identifies the input as TSV.
- `low_memory=False` asks pandas to infer column types using the full file rather
  than processing in smaller type-inference chunks.

The following print statements show the dimensions and most common mapped traits:

```python
print(gwas.shape)
print(gwas["MAPPED_TRAIT"].value_counts().head(6))
```

These are exploratory sanity checks. They do not change the dataset.

### Select Parkinson's disease and significant associations

```python
risk = gwas[gwas["MAPPED_TRAIT"] == "Parkinson disease"].copy()
risk = risk[risk["P-VALUE"] < 5e-8].copy()
```

- The first filter requires an exact match to the catalog's `MAPPED_TRAIT`
  spelling.
- The second retains rows with p-value below `5e-8`, the conventional
  genome-wide significance threshold.
- `.copy()` creates a separate DataFrame for subsequent work.

The script prints counts and a reproducible sample of mapped-gene values. The
sample's `random_state=1` makes the example rows repeatable.

### Split mapped-gene fields

```python
def split_genes(cell: str) -> list[str]:
    parts = re.split(r"\s*,\s*|\s+-\s+", cell)
    return [p.strip() for p in parts if p.strip()]
```

- GWAS catalog cells may contain multiple symbols separated by commas or a
  neighbourhood string such as `GENE1 - GENE2`.
- The regular expression splits on either separator and tolerates surrounding
  spaces.
- `.strip()` removes leading/trailing whitespace.
- The final condition discards empty pieces.

The loop over `risk["MAPPED_GENE"].dropna()` skips missing cells and adds parsed
symbols to `broad_raw`. A set removes duplicates. The broad list includes all
parsed genes on the significant Parkinson rows, including neighbouring mappings.

### Build the strict list

```python
strict_rows = risk[risk["INTERGENIC"] == 0]
```

The script interprets `INTERGENIC == 0` as a direct/non-intergenic mapped
association and parses the mapped genes from those rows into `strict_raw`.
`INTERGENIC` is a GWAS Catalog annotation; the exact interpretation should be
described as the project's operational definition of “strict,” not as proof that
the mapped gene is causal.

### Apply legacy aliases

```python
ALIASES = {
    "GBA1": "GBA",
    "CYRIB": "FAM49B",
    "HYCC1": "FAM177A1"
}
broad_fixed = {ALIASES.get(g, g) for g in broad_raw}
strict_fixed = {ALIASES.get(g, g) for g in strict_raw}
```

Some catalog symbols may use an older name than the Atlas expression columns.
`dict.get(g, g)` replaces a symbol when a known alias exists and otherwise keeps
the symbol unchanged. The resulting sets have aliases corrected.

### Read available Atlas genes and match

```python
allen_genes = set(
    str(gene)
    for gene in pd.read_csv("brain_expression.csv", index_col=0, nrows=0).columns
)
```

- Reads the CSV header without loading expression values (`nrows=0`).
- `index_col=0` treats the first column as the region index instead of a gene.
- Converting headers to strings ensures set comparisons use string symbols.

The initial `strict_raw & allen_genes` and `broad_raw & allen_genes` printout is a
diagnostic before aliases are applied. The final matching uses
`strict_fixed`/`broad_fixed`, so the saved output reflects the alias-corrected
match.

```python
strict_matched = strict_fixed & allen_genes
broad_matched = broad_fixed & allen_genes
broad_unmatched = sorted(broad_fixed - allen_genes)
```

- `&` computes genes present in both the GWAS set and Atlas columns.
- `-` finds broad GWAS genes not available in the expression matrix.
- The unmatched list is sorted for consistent output order.

### Inspect unmatched symbols

```python
noncoding_pattern = re.compile(r"(-AS\d*$|-DT$|P\d+$)")
noncoding = [g for g in broad_unmatched if noncoding_pattern.search(g)]
remaining = [g for g in broad_unmatched if not noncoding_pattern.search(g)]
```

This classifies some unmatched symbols by naming pattern, such as antisense or
pseudogene suffixes. It is only a naming-based diagnostic; it does not establish
that every matching symbol is noncoding or that every remaining symbol is
protein-coding. Some real genes can be absent because of probe/platform coverage,
annotation differences, or expression-data quality control.

### Save the gene table

The script builds one row per gene:

- `strict`: matched strict genes.
- `broad_only`: matched broad genes not already in the strict set.
- `broad`: broad genes that did not match Atlas columns.

It writes these records as `pd_gene_list.csv`. The `matched` Boolean indicates
whether the gene symbol was found among the expression columns. The final comments
document the known limitation that some unmatched genes are genuine genes rather
than fixable alias errors.

**Important current implementation detail:** the data-generation script applies
aliases before final matching and writes `pd_gene_list.csv`. When explaining a
run, use the actual saved output and report the final alias-corrected match counts.

## 7. Earlier alternate script: `pd_spatial_vulnerability.py`

This section documents an earlier analysis implementation. The current primary
script is `score_regions.py`, which maps anatomical names, restricts the analysis
to left-hemisphere/midline regions, and writes different output files. The
`results/` outputs discussed here are from that earlier implementation.

### Module description and imports

The opening docstring summarizes the pipeline and gives the run command.

```python
from __future__ import annotations
```

Enables postponed evaluation of type annotations. It improves annotation handling
without changing the calculation.

Imports:

- `argparse`: command-line options.
- `re`: splitting GWAS mapped-gene fields.
- `Path`: cross-platform filesystem paths.
- `matplotlib.pyplot`: create and save the ranking chart.
- `nibabel`: read/write NIfTI atlas images for optional map export.
- `numpy`: arrays, random sampling, numerical statistics.
- `pandas`: expression, gene-list, and result tables.

### Alias dictionary

`ALIASES` maps the three legacy names to the symbols expected by the expression
data: `GBA1 -> GBA`, `CYRIB -> FAM49B`, and `HYCC1 -> FAM177A1`. These corrections
are only defensible if supported by an appropriate gene-name source; a report
should cite or document the alias rationale.

### `split_gene_field`

This helper accepts a string, floating-point missing value, or `None`.

1. Returns an empty list for `None` or floating-point `NaN`.
2. Splits a mapped-gene string on commas and spaced hyphens.
3. Strips whitespace and removes empty entries.
4. Replaces known aliases.

The helper is not called by `main()` in the current version; it mirrors the parsing
logic used by the cleaner and can support future direct processing of GWAS input.

### `benjamini_hochberg`

This helper implements Benjamini-Hochberg adjustment:

1. Converts p-values to a NumPy floating-point array.
2. Sorts p-values and stores the sorting order.
3. Multiplies each sorted p-value by `number_of_tests / rank`.
4. Enforces monotonic adjusted values by taking a reverse cumulative minimum.
5. Restores the original order and caps adjusted values at 1.

The adjusted values are q-values for controlling FDR under the method's
assumptions. They do not repair spatial dependence or other problems in the
underlying p-values.

### `moran_spatial_proxy`

Despite the historical helper name, this function does **not** calculate a
validated Moran's I statistic and does **not** create a spatial null.

- It compares expression values from consecutive rows of the DataFrame and
  calculates a correlation.
- It also calculates a gene-profile correlation for each consecutive row pair.
- Missing/non-finite values are excluded pairwise.

This is descriptive only. CSV row order is not proof of anatomical adjacency.
The output file is therefore named `adjacent_profile_correlations.csv`; do not
present it as a formal spatial-autocorrelation correction.

### `load_gene_lists`

Reads `pd_gene_list.csv` and uses:

- `matched == True` to select all gene symbols available in the expression matrix.
- `list == "strict"` together with `matched == True` to select strict genes.

It returns two Python lists: `(strict_genes, matched_genes)`. The later `main()`
function checks both lists against the actual loaded expression columns again.

### `run_permutation`

Inputs are the expression DataFrame, the matched disease genes, the number of
permutations, and a random seed. It returns observed scores, z-scores, empirical
p-values, and the full random-score table.

1. `np.random.default_rng(seed)` creates a reproducible random generator.
2. `expression.loc[:, matched_genes].mean(axis=1)` calculates the mean expression
   of the selected genes separately for each region.
3. Each iteration samples `n_genes` columns from all expression genes, without
   replacement, and calculates their regional mean.
4. The resulting null array has shape `(number_of_regions, number_of_permutations)`.
5. For each region, the function calculates the null mean and sample standard
   deviation (`ddof=1`).
6. `z_score = (observed - null_mean) / null_std` expresses the observed score in
   null standard-deviation units. A zero null standard deviation yields `NaN`.
7. The one-sided empirical p-value counts null scores greater than or equal to the
   observed score and adds one to numerator and denominator. This avoids p-value
   zero in a finite simulation.
8. A DataFrame with one column per permutation is returned for auditability.

This is a **gene-set randomization**. It samples genes from the whole Atlas gene
universe, and it does not match random genes by average expression, variance,
length, probe quality, or other properties. Those choices can affect the null and
should be considered before making strong claims.

### `save_brain_map`

This optional function:

1. Loads a user-supplied NIfTI image.
2. Requires it to be a NIfTI-1 image.
3. Creates a floating-point image filled with `NaN`.
4. Converts each regional score index to an integer label ID.
5. Writes the score into voxels whose atlas value equals that label.
6. Saves a NIfTI file using the input image's affine and header.

This map export assumes the score Series index exactly matches the integer labels
in the supplied atlas volume. It does not validate label correspondence, spatial
registration, hemisphere handling, or anatomical names. A wrong or mismatched
atlas could generate a misleading image; verify the atlas and labels first.

### `main`: command-line configuration

`argparse` defines:

- `--expression`: expression CSV (default `brain_expression.csv`).
- `--gene-list`: prepared gene table (default `pd_gene_list.csv`).
- `--permutations`: number of random sets (default 10,000).
- `--seed`: random seed (default 42).
- `--output-dir`: output folder (default `results`).
- `--atlas-image`: optional NIfTI atlas for map export.

The script raises `FileNotFoundError` when required input files do not exist,
creates the output directory, and loads the expression matrix with the first CSV
column as its index.

### Match the genes

`load_gene_lists()` reads strict and broad matched lists. The script filters them
against the actual expression columns, then stops with `RuntimeError` if the
broad list has no genes. It prints the dimensions and match counts to the console.

### Primary broad-gene analysis

The main call to `run_permutation()` uses the broad list. The returned p-values
are adjusted with Benjamini-Hochberg, then assembled into a table with:

- `region`: row index converted to a string; currently a numeric ID, not a label.
- `disease_score`: mean expression of the matched broad genes.
- `z_score`: standardized score against the random-gene null.
- `p_naive`: one-sided empirical p-value from random gene sets.
- `q_fdr_bh`: FDR-adjusted value across regional tests.

The table is sorted by decreasing z-score and saved to
`results/region_ranking.csv`. The random null matrix is saved to
`results/naive_null_scores.csv`.

### Strict-gene sensitivity analysis

The code repeats the scoring and random-gene comparison with strict genes if at
least two are available. It saves the result as
`results/strict_region_ranking.csv`. This is a useful sensitivity comparison, but
it does not address the spatial-null limitation and does not make the broad and
strict gene sets statistically independent.

### Correlation proxy and chart

The script writes the descriptive row-adjacency correlations to
`results/adjacent_profile_correlations.csv`.

It then takes the top 20 rows by z-score, reverses their order for a horizontal
bar chart, colors bars red when the naive FDR q-value is below 0.05 and blue
otherwise, adds a zero line and axis labels, and saves `results/top_regions.png`.
This figure is a ranking plot, not a surface/brain map. Because the region names
are not currently joined, the y-axis displays region IDs.

### Optional image and console summary

If `--atlas-image` is supplied, `save_brain_map()` writes
`results/pd_z_score.nii.gz`. The final console output shows the top ten rows, the
count with `q_fdr_bh < 0.05`, and a warning that spatial correction has not been
performed.

The warning is scientifically important: **a valid spatial null is not
implemented in this script.** The mention of BrainSMASH/Neuromaps describes a
future requirement, not an executed analysis.

## 8. Outputs and how to read them

### Current primary script: `score_regions.py`

This script writes in the working directory:

| Output | Meaning | Caution |
|---|---|---|
| `region_scores_strict.csv` | Regional scores and statistics for the strict gene list. | Naive random-gene null; not spatially corrected. |
| `region_scores_broad.csv` | Regional scores and statistics for the broad matched gene list. | Naive random-gene null; not spatially corrected. |
| `top_regions.png` | Z-score bar chart for the broad list across the 42 retained regions. | Ranking visualization, not a spatially corrected brain map. |

### Earlier alternate script: `pd_spatial_vulnerability.py`

The following files are the separate outputs written under `results/` by the
earlier script:

| Output | Meaning | Caution |
|---|---|---|
| `region_ranking.csv` | Broad-gene score and naive statistics for all regions. | Map IDs to atlas labels; q-values are not spatially corrected. |
| `strict_region_ranking.csv` | Sensitivity analysis using strict genes. | Same spatial and gene-background limitations apply. |
| `top_20_regions.csv` | First 20 regions sorted by broad-gene z-score. | Ranking alone is not evidence of disease vulnerability. |
| `naive_null_scores.csv` | Each random gene-set mean score for every region. | Large output; null is not spatial and not expression-matched. |
| `adjacent_profile_correlations.csv` | Correlation between consecutive expression rows. | Row order is not a validated anatomical-neighbour graph. |
| `top_regions.png` | Horizontal bar chart of top regional z-scores. | Not a brain-surface visualization; current labels are IDs. |
| `pd_z_score.nii.gz` | Optional voxel image if an atlas NIfTI is supplied. | Only valid if region IDs align exactly with the NIfTI labels. |

The older script's CSV outputs are overwritten when it is rerun with the same
`--output-dir`. Use a separate output directory for each run, for example:

```powershell
python pd_spatial_vulnerability.py --permutations 10000 --seed 42 --output-dir results\final_seed42
```

## 9. Statistical interpretation

The regional score is the mean expression of the selected disease genes in that
region. A positive z-score means that score exceeded the mean of the random
same-size gene-set scores by that many null standard deviations. The empirical
p-value is one-sided: it asks how often a random set reaches or exceeds the
observed disease-gene score.

The earlier script tests all 83 regions; `score_regions.py` tests the 42 retained
left-hemisphere/midline regions. Both apply FDR across the regions in their own
analysis. A q-value that passes the chosen cutoff still does **not** establish
spatial significance or causality because neither script runs a valid spatial
null. Report effect sizes, rankings, uncertainty, and limitations, rather than
only a thresholded “significant/not significant” claim.

`score_regions.py` uses atlas label names after joining the atlas metadata. Verify
that mapping before anatomical interpretation. The older script's numeric IDs
must not be interpreted as anatomical structures without the matching label
table and atlas version.

## 10. Scientific limitations to disclose

1. **GWAS mappings are not causal genes.** A mapped gene may be near an associated
   variant and need not be the functional target.
2. **Atlas coverage is incomplete.** Some biologically relevant genes are missing
   from the expression platform or filtered during preprocessing.
3. **Bulk/region expression is not cell-type-specific.** A regional mean combines
   different cells and can hide cell-specific effects.
4. **Atlas and disease samples differ.** The Allen atlas is not a cohort of
   Parkinson's patients; expression association does not measure disease-induced
   change.
5. **Random-gene background assumptions matter.** The sampled genes are not
   matched on expression, variance, or probe properties.
6. **Spatial dependence is not corrected.** FDR only addresses multiple testing
   under its assumptions; it does not replace spatial permutations.
7. **Region labels and coverage need validation.** The current script joins
   numeric IDs to atlas names, but the mapping must be verified; the Desikan-
   Killiany atlas does not provide a dedicated substantia nigra parcel, and the
   brainstem is only a coarse proxy.
8. **A computed image is conditional on atlas alignment.** The optional NIfTI
   export does not itself verify correct registration.
9. **One disease is a limited scope.** The broader concept's cross-disease
   comparison is future work, not an existing result.

## 11. Recommended write-up outline for this main topic

1. **Title:** concise and non-causal, for example: *Testing whether Parkinson's
   disease-associated genes show regionally enriched expression in the human
   brain*.
2. **Abstract:** state the biological motivation, main research question, public
   datasets, gene-set scoring and random-gene comparison, the actual result, and
   the spatial-null caveat.
3. **Introduction:** explain selective vulnerability, GWAS candidate genes, and
   regional expression; finish with the specific hypothesis or exploratory
   question.
4. **Data and methods:** document catalog release/date, trait filters, gene parsing
   and aliases, Allen/`abagen` details, region-label mapping, score definition,
   null construction, random seed/permutation count, FDR method, and spatial-null
   status.
5. **Results:** give matched gene counts, region rankings with anatomical names,
   broad-vs-strict sensitivity, effect sizes, and corrected statistics. Separate
   completed pilot findings from analyses still proposed.
6. **Discussion:** compare results with prior literature, distinguish association
   from causation, discuss coverage and cell-type limitations, and state whether
   the current evidence supports, does not support, or cannot yet resolve the
   hypothesis.
7. **Limitations and proposed next steps:** prioritize spatial nulls, validated
   region labels, gene-background matching, atlas validation, and replication.
   This is where the internship research plan can explain what you aim to finish.
8. **Reproducibility:** provide code, environment/package versions, input
   provenance, commands, seed, and final output directory.

## 12. Dependencies and run commands

`requirements.txt` lists package names used by the project: `pandas`, `numpy`,
`matplotlib`, `nibabel`, `nilearn`, `abagen`, and `neuromaps`. The current pipeline
imports `matplotlib`, `nibabel`, `numpy`, and `pandas`; `abagen` is used by
`PoC.py`, and `nilearn`/`neuromaps` are relevant to planned visualization/spatial
extensions. A formal reproducibility release should record exact tested versions.

Run the current primary regional analysis from the project directory:

```powershell
python score_regions.py
```

This uses 10,000 permutations and seed 42. The earlier alternate script accepts
command-line options for smaller checks:

```powershell
python pd_spatial_vulnerability.py --permutations 1000 --seed 42 --output-dir results\check
```

To run the earlier script with its default 10,000 permutations:

```powershell
python pd_spatial_vulnerability.py --permutations 10000 --seed 42 --output-dir results\final_seed42
```

The NIfTI export option belongs to the earlier script and should only be used
after checking that the supplied image's labels match the expression data.


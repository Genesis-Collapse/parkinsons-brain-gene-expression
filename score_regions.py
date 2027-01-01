"""
score_regions.py -- Are Parkinson's GWAS risk genes unusually active in
particular brain regions?  (naive permutation test, left hemisphere)

Inputs  (made by earlier scripts):
    brain_expression.csv   regions x genes, from PoC.py (abagen)
    pd_gene_list.csv       cleaned gene list, from clean_gwas.py
Outputs:
    region_scores_strict.csv, region_scores_broad.csv, top_regions.png

Run:  python score_regions.py
"""
import abagen
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# settings
N_PERMUTATIONS = 10000   # smallest possible p-value = 1 / (N + 1)
SEED = 42                # same seed -> same numbers every run

PREDICTED_REGIONS = ["B_brainstem", "L_putamen", "L_caudate"]

# 1. load expression + labels
expression = pd.read_csv("brain_expression.csv", index_col=0)
atlas = abagen.fetch_desikan_killiany()
info = pd.read_csv(str(atlas["info"])).set_index("id")

# Replace numeric ids (1, 2, ...) with readable names like "L_hippocampus".
expression.index = [
    f"{info.loc[i, 'hemisphere']}_{info.loc[i, 'label']}" for i in expression.index
]

# Keep left hemisphere + midline brainstem
# Only 2 of 6 donors have right-hemisphere samples, so the right side is
# unreliable (and two right-hemisphere rows are completely empty).
# The brainstem is midline (hemisphere "B") and matters for Parkinson's.
keep = [r for r in expression.index if r.startswith("L_") or r.startswith("B_")]
expression = expression.loc[keep]

# Safety check: an empty (all-NaN) region would get a fake "best possible"
# p-value from the permutation test, so stop loudly if any slipped through.
empty_regions = expression.index[expression.isna().all(axis=1)].tolist()
assert not empty_regions, f"Empty regions in data: {empty_regions}"
print(f"Regions kept: {expression.shape[0]}, genes: {expression.shape[1]}")

#gene lists
gene_df = pd.read_csv("pd_gene_list.csv")
strict_matched = set(gene_df.loc[gene_df["list"] == "strict", "gene"])
broad_matched = set(gene_df.loc[gene_df["matched"], "gene"])
print(f"strict: {len(strict_matched)} genes, broad: {len(broad_matched)} genes")


# The scoring function
def adjust_fdr(p_values):
    """Apply Benjamini-Hochberg FDR correction using NumPy."""
    order = np.argsort(p_values)
    ranked = np.asarray(p_values)[order]
    adjusted_ranked = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted_ranked = np.minimum.accumulate(adjusted_ranked[::-1])[::-1]
    adjusted = np.empty_like(adjusted_ranked)
    adjusted[order] = np.minimum(adjusted_ranked, 1.0)
    return adjusted


def score_regions(expression, genes, n_permutations, seed):
    """Score each region for a gene set, against same-size random sets."""
    rng = np.random.default_rng(seed)
    values = expression.to_numpy()            # plain array for speed
    gene_names = list(expression.columns)
    gene_positions = [gene_names.index(g) for g in sorted(genes)]
    n_genes = len(gene_positions)

    # Real score: mean expression of the genes in the set, for each region.
    real = values[:, gene_positions].mean(axis=1)

    # Null scores: same calculation, but for random sets of the same size.  Each row is one random set, each column is one region.
    null = np.empty((n_permutations, values.shape[0]))
    for i in range(n_permutations):
        random_positions = rng.choice(values.shape[1], size=n_genes, replace=False)
        null[i] = values[:, random_positions].mean(axis=1)

    # z-score
    z = (real - null.mean(axis=0)) / null.std(axis=0, ddof=1)

    # Empirical p-value 
    # The +1s mean p can never be exactly 0.
    p = (1 + (null >= real).sum(axis=0)) / (n_permutations + 1)

    #(Benjamini-Hochberg FDR).
    q = adjust_fdr(p)

    return pd.DataFrame(
        {"real_score": real, "z": z, "p_naive": p, "q_fdr": q},
        index=expression.index,
    ).sort_values("z", ascending=False)


# run 
for name, genes in [("strict", strict_matched), ("broad", broad_matched)]:
    scores = score_regions(expression, genes, N_PERMUTATIONS, SEED)
    scores.to_csv(f"region_scores_{name}.csv")

    print(f"\n=== {name} list ({len(genes)} genes) ===")
    print(scores.head(8).round(4).to_string())
    print(f"Regions with q < 0.05: {(scores['q_fdr'] < 0.05).sum()}")
    print(f"Regions with uncorrected p < 0.05: {(scores['p_naive'] < 0.05).sum()}")
    print("Your predicted regions:")
    print(scores.loc[PREDICTED_REGIONS, ["z", "p_naive", "q_fdr"]].round(4).to_string())

# plot
# Bar chart of z for every kept region (broad list). Red = survives FDR.
plot_data = score_regions(expression, broad_matched, N_PERMUTATIONS, SEED)
plot_data = plot_data.iloc[::-1]
colors = ["#c03b2c" if q < 0.05 else "#7f8c8d" for q in plot_data["q_fdr"]]
fig, ax = plt.subplots(figsize=(8, 11))
ax.barh(plot_data.index, plot_data["z"], color=colors)
ax.axvline(0, color="black", linewidth=0.8)
ax.set_xlabel("z-score vs random gene sets (naive null)")
ax.set_title("Parkinson's risk genes (broad list): regional expression")
fig.tight_layout()
fig.savefig("top_regions.png", dpi=200)
print("\nSaved region_scores_*.csv and top_regions.png")

# LIMITATIONS:
#  - NAIVE null: shuffles gene identities but ignores gene coexpression and
#    spatial autocorrelation, so p-values are optimistic (Fulcher et al. 2021).
#    A spatially aware null is the next step.
#  - Desikan-Killiany has no substantia nigra; "B_brainstem" is the nearest
#    structure and is very coarse.
#  - Allen donors are healthy: this shows where genes are normally active,
#    not what happens in disease.
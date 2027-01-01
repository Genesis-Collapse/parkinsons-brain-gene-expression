import pandas as pd
import re

gwas= pd.read_csv("gwas-association.tsv", sep="\t", low_memory= False )
print(gwas.shape)
print(gwas["MAPPED_TRAIT"].value_counts().head(6))

risk=gwas[gwas["MAPPED_TRAIT"]== "Parkinson disease"].copy()
print(len(risk))

risk= risk[risk["P-VALUE"]< 5e-8].copy()
print(len(risk))

print(risk["MAPPED_GENE"].dropna().sample(10, random_state= 1). tolist())

#spliting the data

def split_genes(cell: str) -> list[str]:
    """Split a mapped-gene field on commas or spaced dashes and trim symbols."""
    parts= re.split(r"\s*,\s*|\s+-\s+",cell)
    return [p.strip() for p in parts if p.strip()]

broad_raw: set[str] = set() #remove duplicates
for cell in risk["MAPPED_GENE"].dropna():
    broad_raw.update(split_genes(cell))
print(len(broad_raw)) #obtained number of broad genes


print(risk["INTERGENIC"].value_counts(dropna=False))

 # 0 for direct hits(strict genes) and 1 for broad gene neighbouhoods
strict_rows= risk[risk["INTERGENIC"]==0]  

strict_raw: set[str] = set() #remove duplicates
for cell in strict_rows["MAPPED_GENE"].dropna():
    strict_raw.update(split_genes(cell))

print(len(strict_raw))

#Adding aliases to fix predated names
ALIASES = {
    "GBA1": "GBA",
    "CYRIB": "FAM49B",
    "HYCC1": "FAM177A1"
}
broad_fixed: set[str] = {ALIASES.get(g,g) for g in broad_raw}
strict_fixed: set[str] = {ALIASES.get(g,g)for g in strict_raw}

allen_genes: set[str] = {
    str(gene)
    for gene in pd.read_csv("brain_expression.csv", index_col=0, nrows=0).columns
}

strict_matched= strict_raw & allen_genes
broad_matched= broad_raw & allen_genes

print(len(strict_matched), len(broad_matched))

# print(len(broad_raw))
# print(len(strict_genes))
# print(broad_raw == strict_genes)

# broad_matched= sorted(broad_matched - allen_genes)
# print(f"Matched broad genes(witout aliases): {len(broad_matched)}")
# print(broad_matched[:30])
#Diagonostic lines....

strict_matched= strict_fixed & allen_genes
broad_matched= broad_fixed & allen_genes
broad_unmatched= sorted(broad_fixed - allen_genes)
print(f"Number of unmatched genes after aliases(final): {len(broad_unmatched)}")

print(f"Strict matched genes(final): {len(strict_matched)}, Broad matched genes(final): {len(broad_matched)}")

# print("CYRIB" in strict_genes) # Just confirming...

noncoding_pattern = re.compile(r"(-AS\d*$|-DT$|P\d+$)")

noncoding = [g for g in broad_unmatched if noncoding_pattern.search(g)]
remaining = [g for g in broad_unmatched if not noncoding_pattern.search(g)]

print(remaining)
print(f"Nonocding genes: {len(noncoding)}, Remaining: {len(remaining)}")
print(f"Remaining genes after final aliases cleaning: {len(remaining)}")

#Saving the results in csv
gene_records=[]
for g in sorted(strict_matched):
    gene_records.append({"gene": g, "list": "strict", "matched": True})
for g in sorted(broad_matched- strict_matched):
    gene_records.append({"gene": g, "list": "broad_only", "matched": True})
for g in sorted(broad_unmatched):
    gene_records.append({"gene": g, "list": "broad", "matched": False})

gene_df= pd.DataFrame(gene_records)
gene_df.to_csv("pd_gene_list.csv" , index= False)
print(f"Saved {len(gene_df)} rows to pd_gene_list.csv")
print(gene_df["list"].value_counts())

#Broad- Unmatched genes, Broad_only and strict -Matched

# LIMITATION (documented, not fixed): of the genes still unmatched to the
# Allen expression data after alias correction, a subset are genuine,
# established protein-coding genes (e.g. BST1, GCH1, HLA-DQA1, NOD2,
# CCDC62) rather than naming artifacts. The Allen Human Brain Atlas
# microarray platform predates current gene annotation catalogs and lacks
# probes for some genes, and abagen's own quality-control filtering
# removes others with unreliable signal. No alias fix can recover these;
# they represent a real coverage gap in the dataset and are reported here
# as a limitation rather than corrected.

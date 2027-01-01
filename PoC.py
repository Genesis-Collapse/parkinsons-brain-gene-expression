import abagen
import pandas as pd

atlas= abagen.fetch_desikan_killiany()
expression= abagen.get_expression_data(atlas['image'], atlas['info'])
expression.to_csv('brain_expression.csv')
print(expression.shape)

# gwas= pd.read_csv('gwas-association.tsv', sep='\t')
# disease_genes= set(gwas['MAPPED_GENE'].dropna())

# print(len(disease_genes))

gene_df= pd.read_csv("pd_gene_list.csv")
strict_matched= set(gene_df.loc[gene_df["list"] == "strict", "gene"])
broad_matched= set(gene_df.loc[gene_df["matched"], "gene"])
print(len(strict_matched), len(broad_matched))

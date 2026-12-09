import re
import pandas as pd
import numpy as np

# Get gene tables imported from biocyc
genes_rep = pd.read_csv("model_building/genes/genes_rep.tsv", sep="\t")
genes_dss3 = pd.read_csv("model_building/genes/genes_dss3.tsv", sep="\t")

# Extract synonyms for dss3
genes_dss3["Summary"] = genes_dss3["Summary"].str.extract("\*Name (?P<synonym>.*)")

# Make mapping from dss3 synonyms to gene names
dss3_synonyms_to_gene_names = {}
for _, row in genes_dss3.iterrows():
    gene_name = row["Gene Name"]
    synonyms = row.values[1:]
    for synonym in synonyms:
        if not isinstance(synonym, str):
            continue

        if " // " in synonym:
            for syn in synonym.split(" // "):
                dss3_synonyms_to_gene_names[syn] = gene_name
        else:
            dss3_synonyms_to_gene_names[synonym] = gene_name

# Try to merge DSS3 gene names in
def first_match(row):
    for x in row:
        if x is not None:
            return x
    return None

dss3_name = []
for _, row in genes_rep.iterrows():
    dss3_name.append(first_match([dss3_synonyms_to_gene_names.get(syn) for syn in row]))

genes_rep["DSS3 name"] = dss3_name

genes_rep.to_csv("model_building/genes/gene_synonyms.tsv", sep="\t", index=False)
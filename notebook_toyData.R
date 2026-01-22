library(data.table)
library(readr)
library(fgsea)
library(recount3)

expression <- read.csv("~/seahorse/GTEx_data/expression_by_tissue/GTEx.v8_expression_lung.txt", sep="")
colnames(expression) = lapply(strsplit(colnames(expression), split=".", fixed = T), function(x){paste(x[1:2], collapse = "-")})

# Select 200 random samples from expression
expression = expression[,sample(1:ncol(expression), size = 200)]

gtex_phenotypes = data.frame(read_tsv("/home/ubuntu/GTEx.v8.phenotypes.txt",skip=10))
phenotype_of_interest = c("SEX", "HGHT")

pheno = gtex_phenotypes[,phenotype_of_interest]
rownames(pheno) = gtex_phenotypes$SUBJID

# Get gene names
info.TCGA = get(load("/home/esaha/seahorse/TCGA_data/Recount3_fulldata_RSE/LUAD.RData"))
gene_info.TCGA = rowRanges(info.TCGA)
gene_info.TCGA = data.frame(gene_info.TCGA)

##### Remove genes with counts < 1 TPM in at least 5% samples
expression_cutoff = 1 # 1 TPM
percent_cutoff = 0.05
minSamples = percent_cutoff*ncol(expression) # at least 1% of samples
keep = rowSums(expression > expression_cutoff) >= minSamples
expression_filtered = expression[keep,]

gene_names = gene_info.TCGA$gene_name[match(rownames(expression_filtered), gene_info.TCGA$gene_id)]
expression_filtered$genes = gene_names

expression_filtered = expression_filtered [!duplicated(expression_filtered$genes),]
gene_names = gene_info.TCGA$gene_name[match(rownames(expression_filtered), gene_info.TCGA$gene_id)]
rownames(expression_filtered) = gene_names
expression_filtered = expression_filtered[,-ncol(expression_filtered)]


pheno_subset = pheno[match(colnames(expression_filtered), rownames(pheno)),]
# Add random noise to height
pheno_subset$HGHT = pheno_subset$HGHT+rnorm(nrow(pheno_subset), 0, 1)

write.table(expression_filtered, "/home/esaha/seahorse/toyData/GTEx_lung_expression_toydata.txt", row.names = T, col.names = T)
write.table(pheno_subset, "/home/esaha/seahorse/toyData/GTEx_lung_phenotype_toydata.txt", row.names = T, col.names = T)

################################################################

# Test seahorse function on toydata
rm(list = ls())
expression_data <- read.csv("~/seahorse/toyData/GTEx_lung_expression_toydata.txt", sep="")
phenotype_data <- read.csv("~/seahorse/toyData/GTEx_lung_phenotype_toydata.txt", sep="")
phenotype_dictionary = c("categorical", "numeric")

# Load KEGG pathways
pathways_KEGG <- gmtPathways("/home/ubuntu/GSEA_pathways/c2.cp.kegg.v2022.1.Hs.symbols.gmt")

source("/home/esaha/seahorse/code/seahorse.R")
results = seahorse(expression = expression_data, phenotype = phenotype_data, phenotype_dictionary, pathways = pathways_KEGG)

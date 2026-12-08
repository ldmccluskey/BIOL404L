if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#Commented out because I'll never have to install them again
#BiocManager::install("tximport")
#BiocManager::install("readr")
#BiocManager::install("DESeq2")
#BiocManager::install("apeglm")
#BiocManager::install("txdbmaker")
#BiocManager::install("AnnotationDbi")
#BiocManager::install("pheatmap")

#loading the libraries
library("BiocManager")
library("tximport")
library("readr")
library("DESeq2")
library("apeglm")
library("txdbmaker")
library("AnnotationDbi")
library("pheatmap")

txdb <- makeTxDbFromGFF(file = "/Users/laurenmccluskey/Desktop/DGE_Analysis/Drosophila.Genome.gtf", format = "gtf")

k <- keys(txdb, keytype = "TXNAME")

tx2gene <- select(txdb, keys = k, columns = "GENEID", keytype = "TXNAME")

head(tx2gene)

write.csv(tx2gene, file = "/Users/laurenmccluskey/Desktop/DGE_Analysis/dmel.tx2gene", row.names = FALSE)


#Putting everything together
dir <- "/Users/laurenmccluskey/Desktop/DGE_Analysis/"

samples <- read.csv(file.path(dir, "DGE.Drosophila.Metadata.csv"))

head(samples)

quant_files <- file.path(dir, samples$quant_folder, "quant.sf")

head(quant_files)

#linking to tx2 gene
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene)

#making groups
samples$group <- factor(paste(samples$Geographic.Location, samples$Temperature, sep = "_"))
samples$group

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)

design = ~ sample_type

#Quality checking
View(counts(dds))

rld = rlog(dds, blind = TRUE)

#Starting Analysis
plotPCA(rld, intgroup = 'Temperature')
plotPCA(rld, intgroup = 'Geographic.Location')

#on the same plot
plotPCA(rld, intgroup = c('Temperature', 'Geographic.Location'))

meta <- data.frame(samples$Temperature, samples$Geographic.Location, row.names = colnames(txi$counts))

# converts the dataframe to a matrix
rld_mat <- assay(rld)

# generates the pairwise correlation matrix from the raw matrix
rld_corr <- cor(rld_mat)

pheatmap(rld_corr, annotation = meta)

#Running DGE Analysis
good_rows <- rowSums(counts(dds)) >= 10
dds <- dds[good_rows,]

dds <- DESeq(dds)

#Assessing DGE Analysis Results
resultsNames(dds) #doesn't list out all options

res_maine_21_29 <- results(dds, contrast = c("group", "Maine_29C", "Maine_21C"), alpha = 0.05)
summary(res_maine_21_29)

#adjusting p-value - this is supposed to be different from before but its...not?
# - it's adjusted internally, nothing to the naked eye
res_maine_21_29_apeglm <- lfcShrink(dds, coef = "group_Maine_29C_vs_Maine_21C", type = 'apeglm', res = result_maine_21C_29C)
summary(res_maine_21_29_apeglm)

#analyzing results
#had to change this name to match one of the calculated results
plotMA(res_maine_21_29, ylim=c(-2,2))

#this is not the name of anything we established before - is this the reason for the issues?
plotMA(res_maine_21_29_apeglm, ylim=c(-2,2))

#saving
out_csv <- file.path(dir,"Maine.21C_29C.DEG.csv")
write.csv(as.data.frame(res_maine_21_29_apeglm), file = out_csv)

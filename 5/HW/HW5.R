setwd("/Users/martinsenekowitsch/Documents/FH/2_Semester/Transcriptomics/5")

# Organize Code in sections: Ctrl + Shift + R -----------------------------
#__________________________________________________________________________
# load required libraries -------------------------------------------------
#__________________________________________________________________________

library("DESeq2")
library("rtracklayer")
library("openxlsx")
library("pheatmap")
library("ggplot2")
library("vsn")

#install.packages("vsn")

#BiocManager::install("vsn")

# how to save plot --------------------------------------------------------
pdf("my_plot.pdf", # File name
    width = 8, height = 7, # Width and height in inches
    bg = "white", # Background color
    colormodel = "cmyk" paper = "A4") # Paper size
# Creating a plot
plot(rnorm(20))
# Closing the graphical device
dev.off()

png("Plot3.png", width = 4, height = 4, units = 'in', res = 300)
plot(x, y) # Make plot
dev.off()

#__________________________________________________________________________
# read in Count Tables ----------------------------------------------------
#__________________________________________________________________________
ct.dir <- "/Users/martinsenekowitsch/Documents/FH/2_Semester/Transcriptomics/5/009_featurecounts.out_tsv/" # set input dir = counttables
v.f <- list.files(path = ct.dir,
                  pattern = "__S2$"
                  ,
                  full.names = T) # relative path to Count tables
v.f
# extract short name from file -> will be used as new column name in count table
v.n <- gsub("_RNA_S703.._1_SE__S2","",
       gsub("/Users/martinsenekowitsch/Documents/FH/2_Semester/Transcriptomics/5/009_featurecounts.out_tsv//BSF_0832_HJ52LBBXY_1_TB_HPC7_",
       "", v.f))
v.n
# create emtpy list for for-loop
l.f <- vector(mode = "list",
              length = 0)
# read in count tables, subset to EnsembleIds and Counts, make named vector
for (i in seq_along(v.f)){
  df <- read.table(v.f[i], sep =
                     "\t", header = T)[, c(1, 7)]
  v <- df[, 2]
  names(v) <- df[, 1]
  l.f[[v.n[i]]] <- v
}

View(l.f) # list of integer vectors
# convert list to data.frame
df.c <- data.frame(l.f)
# convert df to matrix
m.c <- as.matrix(df.c)
head(m.c)


#__________________________________________________________________________
# create df with metadata -------------------------------------------------
#__________________________________________________________________________
# create df with metadata;
# one column indicating which genotype
# rownames must be equal to colnames of counttable
df.m <- data.frame(geno=gsub("_.$"
                             ,
                             "", v.n), row.names = v.n)
df.m
# define ref. level = dsRed
df.m$geno <- factor(df.m$geno, levels = c("dsRed", "STAT3", "Y640F"))


#__________________________________________________________________________
# import GTF file ----------------------------------------------------
#__________________________________________________________________________
# process, to add to Deseq Data Object
gm <- readGFFAsGRanges("/Users/martinsenekowitsch/Documents/FH/2_Semester/Transcriptomics/5/gencode.vM32.primary_assembly.annotation.gtf")
gm # this is a GRanges Object

gm <- gm[gm$type == "gene"] # subset for rows with type gene

# subset for columns not NA - logical vector with colnamed not NA in mcols
meta.keep <- apply(mcols(gm), 2, function(x) sum(!is.na(x)) > 0)
mcols(gm) <- mcols(gm)[, meta.keep] # subset colnames of mcols of gr
names(gm) <- gm$gene_id # add names to granges object

# subset to genes present in both, count table and annotation
gm <- gm[gm$gene_id %in% rownames(df.c)]

# match gm and df_ct by EnsembleId
df.c <- df.c[match(gm$gene_id, rownames(df.c)),]
identical(gm$gene_id, rownames(df.c)) # check if order in EnsembleId is
## [1] TRUE

head(df.c)


#__________________________________________________________________________
# make SummarizedExperiment Object ----------------------------------------
#__________________________________________________________________________
e <- SummarizedExperiment(rowRanges = gm, assays = list("counts" = m.c),
                          colData = df.m )
e
colnames(e)
colData(e)

saveRDS(e, "e_summExp.rds")


#__________________________________________________________________________
# make Deseq2 Object ------------------------------------------------------
#__________________________________________________________________________
dds <- DESeqDataSet(e, design = ~ geno)
dds


#__________________________________________________________________________
# remove genes which have zero counts for all samples ---------------------
#__________________________________________________________________________
dds <- dds[ rowSums( counts(dds) ) > 0 , ]
dds


#__________________________________________________________________________
# run DESeq : Modeling counts against genotype-----------------------------
#__________________________________________________________________________
dds <- DESeq(dds)


##### take a detailed look at each of this steps
# https://hbctraining.github.io/DGE_workshop/lessons/04_DGE_DESeq2_analysis.html
#__________________________________________________________________________
# estimate size factors---------------------------------------------------
#__________________________________________________________________________

## Check the size factors
sizeFactors(dds)
## dsRed_1 dsRed_2 dsRed_3 STAT3_1 STAT3_2 STAT3_3 Y640F_1 Y640F_2 Y640F_3
## 0.8218724 0.7472696 1.1035411 1.0409998 1.1898037 0.9517987 0.9701881 1.0539801 1.2663152
# corrects for differences in library size across samples.
# If more reads overall, it gets a larger size factor

## Take a look at the total number of reads for each sample
colSums(counts(dds))
## dsRed_1 dsRed_2 dsRed_3 STAT3_1 STAT3_2 STAT3_3 Y640F_1 Y640F_2 Y640F_3
## 26021832 23409748 34557278 33053012 37669109 30263317 30066379 32971351 39058089
## How do the numbers correlate with the size factor?
## the smaller the total number of reads, the smaller the size factors

## Now take a look at the total depth after normalization using:
colSums(counts(dds, normalized=T))
## dsRed_1 dsRed_2 dsRed_3 STAT3_1 STAT3_2 STAT3_3 Y640F_1 Y640F_2 Y640F_3
## 31661645 31327044 31314898 31751218 31659935 31795922 30990258 31282706 30843892
# colSums(counts(dds))/sizeFactors(dds) # total reads are devided by size factors
# total counts across samples become more comparable. 


#__________________________________________________________________________
# estimate gene-wise dispersion--------------------------------------------
#__________________________________________________________________________
# try to plot mean count vs. variance counts
# https://avikarn.com/2020-07-02-RNAseq_DeSeq2/
# Calculating mean for each gene
mean_readCounts <- apply(m.c[,1:3], 1, mean)
# Calculating variance for each gene
var_readCounts <- apply(m.c[,1:3], 1, var)
df <- data.frame(mean_readCounts, var_readCounts)
# ggplot2 library
library(ggplot2)
p <- ggplot(df) +
  geom_point(aes(x=mean_readCounts, y= var_readCounts)) +
  scale_y_log10() +
  scale_x_log10() +
  xlab("Mean counts per gene") +
  ylab("Variance per gene") +
  labs(title = "DESeq2 model - Dispersion")


png("1_mean_vs_variance_plot.png", width = 4, height = 4, units = 'in', res = 300)
# Creating a plot
plot(p)
# Closing the graphical device
dev.off()


#__________________________________________________________________________
# fit curve to gene-wise disperation estimates-----------------------------
#__________________________________________________________________________
## Plot dispersion estimates
p <- plotDispEsts(dds)

png("2_gene_wise_dispersion_estimates.png", width = 4, height = 4, units = 'in', res = 300)
# Creating a plot
plotDispEsts(dds)
# Closing the graphical device
dev.off()


#__________________________________________________________________________
# extract results------------------------------------
#__________________________________________________________________________
resultsNames(dds)
## [1] "Intercept" "geno_STAT3_vs_dsRed" "geno_Y640F_vs_dsRed"
res.s.vs.c <- results(dds, name = "geno_STAT3_vs_dsRed", alpha = 0.05)
res.y.vs.c <- results(dds, name = "geno_Y640F_vs_dsRed", alpha = 0.05)
# this is how the result object looks like:
head(res.s.vs.c)

### you can also use the summary function
summary(res.s.vs.c)
summary(res.y.vs.c)


#__________________________________________________________________________
# add shrinked log2FC------------------------------------
#__________________________________________________________________________
# for stat3.vs.dsred
res.s.vs.c.lfc <- lfcShrink(dds, coef = "geno_STAT3_vs_dsRed", type="apeglm")
## using 'apeglm' for LFC shrinkage. If used in published research, please cite:
## Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
## sequence count data: removing the noise and preserving large differences.
## Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895

dge <- cbind(res.s.vs.c.lfc, "lfcSE_not_shrunk" = res.s.vs.c$lfcSE, "log2FoldChange_not_shrunk" = res.s.vs.c$log2FoldChange)
df_res.s.vs.c <- as.data.frame(dge)
df_res.s.vs.c$symbol <- rowData(dds)$gene_name
df_res.s.vs.c <- df_res.s.vs.c[, c("symbol", head(names(df_res.s.vs.c), n=-1))]

# order by pvalue
df_res.s.vs.c <- df_res.s.vs.c[order(df_res.s.vs.c$pvalue), ]

# remove NA from pvalue and padj
df_res.s.vs.c.noNa <- df_res.s.vs.c[!is.na(df_res.s.vs.c$padj), ]
dim(df_res.s.vs.c)
## [1] 26892 8
dim(df_res.s.vs.c.noNa)
## [1] 17507 8
sum(is.na(df_res.s.vs.c.noNa$pvalue))
## [1] 0


# for Y640F.vs.dsred
res.y.vs.c.lfc <- lfcShrink(dds, coef = "geno_Y640F_vs_dsRed", type="apeglm")
## using 'apeglm' for LFC shrinkage. If used in published research, please cite:
## Zhu, A., Ibrahim, J.G., Love, M.I. (2018) Heavy-tailed prior distributions for
## sequence count data: removing the noise and preserving large differences.
## Bioinformatics. https://doi.org/10.1093/bioinformatics/bty895
dge <- cbind(res.y.vs.c.lfc, "lfcSE_not_shrunk" = res.y.vs.c$lfcSE, "log2FoldChange_not_shrunk" = res.y.vs.c$log2FoldChange)
df_res.y.vs.c <- as.data.frame(dge)
df_res.y.vs.c$symbol <- rowData(dds)$gene_name
df_res.y.vs.c <- df_res.y.vs.c[, c("symbol", head(names(df_res.y.vs.c), n=-1))]
# order by pvalue
df_res.y.vs.c <- df_res.y.vs.c[order(df_res.y.vs.c$pvalue), ]
# remove NA from pvalue and padj
df_res.y.vs.c.noNa <- df_res.y.vs.c[!is.na(df_res.y.vs.c$padj), ]
dim(df_res.y.vs.c)
## [1] 26892 8
dim(df_res.y.vs.c.noNa)
## [1] 17507 8
sum(is.na(df_res.y.vs.c.noNa$pvalue))
## [1] 0

# !!!!!!!!!!!!!!!!!!!
# !!!!!!!!!!!!!!!!!!!
# !!!!!!!!!!!!!!!!!!!
# !!!!!!!!!!!!!!!!!!!

# subset for sig. genes, write into excelfile
l_df.res <- list(s.vs.c=df_res.s.vs.c,
                 y.vs.c=df_res.y.vs.c)
l_df.res.noNa <- list(s.vs.c.noNa=df_res.s.vs.c.noNa, y.vs.c.noNa=df_res.y.vs.c.noNa)

# noNa.sigPadjUp
l_df.res.noNa.sigPadjUp <- list()
v_nam <- c("s.vs.c.noNa.sigPadjUp", "y.vs.c.noNa.sigPadjUp")
for(i in seq_along(l_df.res.noNa)) {
  l_df.res.noNa.sigPadjUp[[v_nam[i]]] <- l_df.res.noNa[[i]][l_df.res.noNa[[i]]$padj < 0.05 & l_df.res.noNa[[i]]$log2FoldChange > 0, ]}

# noNa.sigPadjDown
l_df.res.noNa.sigPadjDo <- list()
v_nam <- c("s.vs.c.noNa.sigPadjDo", "y.vs.c.noNa.sigPadjDo")
for(i in seq_along(l_df.res.noNa)) {
  l_df.res.noNa.sigPadjDo[[v_nam[i]]] <- l_df.res.noNa[[i]][l_df.res.noNa[[i]]$padj < 0.05 & l_df.res.noNa[[i]]$log2FoldChange < 0, ]}

# noNa.sigPadjFcUp
l_df.res.noNa.sigPadjFcUp <- list()
v_nam <- c("s.vs.c.noNa.sigPadjFcUp", "y.vs.c.noNa.sigPadjFcUp")
for(i in seq_along(l_df.res.noNa)) {
  l_df.res.noNa.sigPadjFcUp[[v_nam[i]]] <- l_df.res.noNa[[i]][l_df.res.noNa[[i]]$padj < 0.05 & l_df.res.noNa[[i]]$log2FoldChange > 1, ]}

# noNa.sigPadjFcDo
l_df.res.noNa.sigPadjFcDo <- list()
v_nam <- c("s.vs.c.noNa.sigPadjFcDo", "y.vs.c.noNa.sigPadjFcDo")
for(i in seq_along(l_df.res.noNa)) {
  l_df.res.noNa.sigPadjFcDo[[v_nam[i]]] <- l_df.res.noNa[[i]][l_df.res.noNa[[i]]$padj < 0.05 & l_df.res.noNa[[i]]$log2FoldChange < -1, ]}

### concatenate all lists, and write out, each list as a sheet in excel.
l_df.res.all <- c(l_df.res, l_df.res.noNa,
                  l_df.res.noNa.sigPadjUp,
                  l_df.res.noNa.sigPadjDo,
                  l_df.res.noNa.sigPadjFcUp,
                  l_df.res.noNa.sigPadjFcDo)
write.xlsx(l_df.res.all, "l_df.res.all.xlsx")
### save RDS to read in easily for pathway analysis
saveRDS(l_df.res.all, "l_df.res.all.rds")


#__________________________________________________________________________
# plot MA plot-------------------------------------------------------------
#__________________________________________________________________________

png("3_normalized_counts.png", width = 6, height = 6, units = 'in', res = 300)
# Creating a plot
plotDispEsts(dds)

par(mfrow=c(2,2))
# for stat3.vs.dsred
plotMA(res.s.vs.c, ylim=c(-2,2), alpha=0.05)
plotMA(res.s.vs.c.lfc, ylim=c(-2,2), alpha=0.05)
# for y640f vs. dsred
plotMA(res.y.vs.c, ylim=c(-2,2), alpha=0.05)
plotMA(res.y.vs.c.lfc, ylim=c(-2,2), alpha=0.05)

# Closing the graphical device
dev.off()


#__________________________________________________________________________
# plot norm. counts-------------------------------------------------------------
#__________________________________________________________________________
par(mfrow=c(1,2))
plotCounts(dds, gene=which.min(res.s.vs.c$padj), intgroup="geno")
plotCounts(dds, gene=which.min(res.y.vs.c$padj), intgroup="geno")
dev.off()


#__________________________________________________________________________
# plot Volcano plot-------------------------------------------------------------
#__________________________________________________________________________
# Load required libraries
library(AnnotationDbi)
library(org.Mm.eg.db)  # Use org.Hs.eg.db for human

# Remove version numbers (everything after the dot)
cleanIDs <- gsub("\\..*", "", rownames(res.s.vs.c))
rownames(res.s.vs.c) <- cleanIDs

cleanIDs_y <- gsub("\\..*", "", rownames(res.y.vs.c))
rownames(res.y.vs.c) <- cleanIDs_y

# Now map Ensembl IDs to gene symbols
res.s.vs.c$symbol <- mapIds(org.Mm.eg.db,
                            keys = rownames(res.s.vs.c),
                            column = "SYMBOL",
                            keytype = "ENSEMBL",
                            multiVals = "first")

res.y.vs.c$symbol <- mapIds(org.Mm.eg.db,
                            keys = rownames(res.y.vs.c),
                            column = "SYMBOL",
                            keytype = "ENSEMBL",
                            multiVals = "first")


png("4_volcano_plot.png", width = 6, height = 6, units = 'in', res = 300)
# Creating a plot
plotDispEsts(dds)

#reset par
par(mfrow=c(1,2))

# for stat3.vs.dsred
# Make a basic volcano plot
with(res.s.vs.c, plot(log2FoldChange, -log10(pvalue), pch=20, main="STAT3-WT.vs.dsRed", xlim=c(-10,10)))
# Add colored points: blue if padj<0.01, red if log2FC>1 and padj<0.05)
with(subset(res.s.vs.c, padj<.05 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
with(subset(res.s.vs.c, padj<.05 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))

# Volcano label example
topGenes1 <- head(res.s.vs.c[order(res.s.vs.c$padj), ], 15)
with(topGenes1, text(log2FoldChange, -log10(pvalue), labels = symbol, pos=2, cex=0.7))


# for y640f.vs.dsred
# Make a basic volcano plot
with(res.y.vs.c, plot(log2FoldChange, -log10(pvalue), pch=20, main="STAT3-Y640F.vs.dsRed", xlim=c(-10,10)))
# Add colored points: blue if padj<0.01, red if log2FC>1 and padj<0.05)
with(subset(res.y.vs.c, padj<.05 ), points(log2FoldChange, -log10(pvalue), pch=20, col="blue"))
with(subset(res.y.vs.c, padj<.05 & abs(log2FoldChange)>2), points(log2FoldChange, -log10(pvalue), pch=20, col="red"))

topGenes2 <- head(res.y.vs.c[order(res.y.vs.c$padj), ], 10)
with(topGenes2, text(log2FoldChange, -log10(pvalue), labels = symbol, pos=2, cex=0.7))

dev.off()


# only red dots labeled
#reset par
par(mfrow=c(1,2))
par(mfrow = c(1, 2), mar = c(5, 6, 4, 2))
#STAT3-WT
# Get red points only
redGenes_s <- subset(res.s.vs.c, padj < 0.05 & abs(log2FoldChange) > 2)
# Remove NA symbols
redGenes_s <- redGenes_s[!is.na(redGenes_s$symbol), ]
# Select top 10 red genes by adjusted p-value
topRed_s <- head(redGenes_s[order(redGenes_s$padj), ], 15)

# Plot + label
with(res.s.vs.c, plot(log2FoldChange, -log10(pvalue),
                      pch=8,
                      cex=0,
                      main="STAT3-WT vs dsRed",
                      xlim=c(-10,10),
                      cex.axis = 2,               # bigger axis numbers
                      cex.lab = 2.5,                # bigger axis labels
                      cex.main = 4))              # bigger title

with(subset(res.s.vs.c, padj<.05), points(log2FoldChange, -log10(pvalue), pch=19, cex=2, col="blue"))
with(redGenes_s, points(log2FoldChange, -log10(pvalue), pch=19, cex=2, col="red"))
with(topRed_s, text(log2FoldChange, -log10(pvalue), labels=symbol, pos=2, cex=2.3))

#STAT3-Y640F
# Get red points only
redGenes_y <- subset(res.y.vs.c, padj < 0.05 & abs(log2FoldChange) > 2)
# Remove NA symbols
redGenes_y <- redGenes_y[!is.na(redGenes_y$symbol), ]
# Select top 10 red genes by adjusted p-value
topRed_y <- head(redGenes_y[order(redGenes_y$padj), ], 15)

# Plot + label
#with(res.y.vs.c, plot(log2FoldChange, -log10(pvalue), pch=20, main="STAT3-Y640F vs dsRed", xlim=c(-10,10)))
with(res.y.vs.c, plot(log2FoldChange, -log10(pvalue),
                      pch=20,
                      cex=0,
                      main="STAT3-Y640F vs dsRed",
                      xlim=c(-10,10),
                      cex.axis = 2,               # bigger axis numbers
                      cex.lab = 2.5,                # bigger axis labels
                      cex.main = 4))              # bigger title


with(subset(res.y.vs.c, padj<.05), points(log2FoldChange, -log10(pvalue), pch=19, cex=2, col="blue"))
with(redGenes_y, points(log2FoldChange, -log10(pvalue), pch=19, cex=2, col="red"))
with(topRed_y, text(log2FoldChange, -log10(pvalue), labels=symbol, pos=2, cex=2.3))



# RED: significant and strong fold change
n_red_s <- sum(res.s.vs.c$padj < 0.05 & abs(res.s.vs.c$log2FoldChange) > 2, na.rm = TRUE)

# BLUE: significant only (includes red)
n_blue_total_s <- sum(res.s.vs.c$padj < 0.05, na.rm = TRUE)

# ONLY BLUE: significant but not strongly changed
n_blue_only_s <- n_blue_total_s - n_red_s

cat("STAT3-WT vs dsRed:\nRed points:", n_red_s, "\nBlue only:", n_blue_only_s, "\n\n")

# Repeat for STAT3-Y640F
n_red_y <- sum(res.y.vs.c$padj < 0.05 & abs(res.y.vs.c$log2FoldChange) > 2, na.rm = TRUE)
n_blue_total_y <- sum(res.y.vs.c$padj < 0.05, na.rm = TRUE)
n_blue_only_y <- n_blue_total_y - n_red_y

cat("STAT3-Y640F vs dsRed:\nRed points:", n_red_y, "\nBlue only:", n_blue_only_y, "\n")

#__________________________________________________________________________
# perform variance stabilizing transformation------------------------------
#__________________________________________________________________________
vsd.b.f <- vst(dds, blind=FALSE)
vsd.b.t <- vst(dds, blind=TRUE)
vsd.b.f

head(assay(vsd.b.t), 3)

# Variance stabilization shrinks standard deviation of lowly expressed genes
# suggested for all analysis involving distance calculation (heatmap, hierarchical clustering, ...)
# https://support.bioconductor.org/p/123969/
# compare normal log2 transformation with vst (over all samples, and per sample group)
# this gives log2(n + 1)
ntd <- normTransform(dds)

library(vsn)
library(gridExtra)

# Generate the meanSdPlots (grab the ggplot objects)
p1 <- meanSdPlot(assay(ntd))$gg
p2 <- meanSdPlot(assay(vsd.b.t))$gg
p3 <- meanSdPlot(assay(vsd.b.f))$gg

# Save all 3 in one PNG file
png("5_variance_stabilization.png", width = 10, height = 2, units = 'in', res = 300)
grid.arrange(p1, p2, p3, nrow = 1)  # 1 row, 3 columns
dev.off()


#__________________________________________________________________________
# plot heatmap of sig. genes------------------------------
#__________________________________________________________________________
# stat3.vs.dsRed
m_vsd.b.f <- assay(vsd.b.f)
# plot stat3.vs.dsRed - sigPadj
png("6_heatmap_sig_genes_padj0.5_s_c.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$s.vs.c.noNa.sigPadjUp),
                     rownames(l_df.res.all$s.vs.c.noNa.sigPadjDo)), 1:6],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()
# there are similar numbers of up and down, when cutoff is only padj < 0.05


# plot stat3.vs.dsRed - sigPadjFc
png("7_heatmap_sig_genes_padj0.5_fC2_s_c.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$s.vs.c.noNa.sigPadjFcUp),
                     rownames(l_df.res.all$s.vs.c.noNa.sigPadjFcDo)), 1:6],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()
# with additional log2fc cutoff we see that there is a stronger effect on
# down-regulated genes, than on up-regulated genes


# plot stat3.vs.dsRed - sigPadjFc, show levels in Y640F
png("8_heatmap_sig_genes_padj0.5_fC2_s_c_compareY.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$s.vs.c.noNa.sigPadjFcUp),
                     rownames(l_df.res.all$s.vs.c.noNa.sigPadjFcDo)), ],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
## Error in pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$s.vs.c.noNa.sigPadjFcUp), : could not find function "pheatmap"
dev.off()
# in both, stat3 up- and down-regulated genes, there are genes regulated by y640f
# in the same direction, opposite direction, or not regulated.


# y640f.vs.dsRed
# plot y640f.vs.dsRed - sigPadj
png("9_heatmap_sig_genes_padj0.5_y_c.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$y.vs.c.noNa.sigPadjUp),
                     rownames(l_df.res.all$y.vs.c.noNa.sigPadjDo)), c(1:3, 7:9)],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()
# there are similar numbers of up and down, when cutoff is only padj < 0.05
# there is some heterogeneity within the dsRed samples (dsRed2/dsRed1)


# plot y640f.vs.dsRed - sigPadjFc
png("10_heatmap_sig_genes_padj0.5_fC2_y_c.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$y.vs.c.noNa.sigPadjFcUp),
                     rownames(l_df.res.all$y.vs.c.noNa.sigPadjFcDo)), c(1:3, 7:9)],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()
# with additional log2fc cutoff we see that in contrast to Stat3-wt, y640f has
# a bit more up-regulated than down-regulated genes


# plot y640f.vs.dsRed - sigPadjFc, show levels in Y640F
png("11_heatmap_sig_genes_padj0.5_fC2_y_c_compareS.png", width = 5, height = 5, units = 'in', res = 300)
pheatmap(m_vsd.b.f[c(rownames(l_df.res.all$y.vs.c.noNa.sigPadjFcUp),
                     rownames(l_df.res.all$y.vs.c.noNa.sigPadjFcDo)), ],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()
# in both, y640f up- and down-regulated genes, there are genes regulated by stat3-wt
# in the same direction, opposite direction, or not regulated.


# #__________________________________________________________________________
# # Isolate genes up-reg. by y640f but not/down-reg. by stat3-wt-------------
# #__________________________________________________________________________
png("12_heatmap_upbyY_notdownbyS.png", width = 5, height = 5, units = 'in', res = 300)
df_upYf.notDownS <- l_df.res.noNa.sigPadjUp$y.vs.c.noNa.sigPadjUp[
  !(l_df.res.noNa.sigPadjUp$y.vs.c.noNa.sigPadjUp$symbol %in%
      l_df.res.noNa.sigPadjUp$s.vs.c.noNa.sigPadjUp$symbol),
]
nrow(df_upYf.notDownS)
## [1] 1962
# as a control, plot
pheatmap(m_vsd.b.f[rownames(df_upYf.notDownS), ],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE)
dev.off()


# further subset to genes with a log2fc > 1 in y640f vs. dsRed, to reduce number
# of genes, that is more suitable for pathway analysis in next homework
png("13_heatmap_upbyY_notdownbyS_Fc>1.png", width = 5, height = 5, units = 'in', res = 300)
df_upYf.notDownS.sigPadjFcUp <- df_upYf.notDownS[df_upYf.notDownS$log2FoldChange > 1, ]
nrow(df_upYf.notDownS.sigPadjFcUp)
## [1] 324
# as a control, plot
pheatmap(m_vsd.b.f[rownames(df_upYf.notDownS.sigPadjFcUp), ],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE,
         legend = TRUE,
         main = "Genes Upregulated by STAT3-Y640F (log2FC > 1)",
         )
dev.off()

pheatmap(m_vsd.b.f[rownames(df_upYf.notDownS.sigPadjFcUp), ],
         scale = "row",
         cluster_cols = TRUE,
         cluster_rows = TRUE,
         show_rownames = FALSE,
         legend = TRUE,
         main = "Genes Upregulated by STAT3-Y640F (log2FC > 1)",
         fontsize = 24,         # increase general font size
         fontsize_col = 20,     # larger sample names
         fontsize_row = 12      # applies if you show row names
)



### now write out
write.xlsx(df_upYf.notDownS.sigPadjFcUp, "df_upYf.notDownS.sigPadjFcUp.xlsx")


# #__________________________________________________________________________
# # How about Sbno2------------------------------
# #__________________________________________________________________________
# check results for SBNO2
l_df.res.all$s.vs.c[l_df.res.all$s.vs.c$symbol == "Sbno2", ]
## symbol baseMean log2FoldChange lfcSE pvalue padj lfcSE_not_shrunk log2FoldChange_not_shrunk
## ENSMUSG00000035673.11 Sbno2 2740.854 0.08793783 0.05517224 0.1058867 0.2268981 0.05591446 0.0904 1151
l_df.res.all$y.vs.c[l_df.res.all$y.vs.c$symbol == "Sbno2", ]
## symbol baseMean log2FoldChange lfcSE pvalue padj lfcSE_not_shrunk log2FoldChange_not_shrunk
## ENSMUSG00000035673.11Sbno2 2740.854 0.5143524 0.05524279 4.683597e-21 8.86001e-20 0.05525357 0.5202706
# Sbno2 is only sig. regulated in y640f vs. dsRed. But it has just a log2FC of
# 0.51, which corresponds to a fold change of 2^0.51=1.42;
which(l_df.res.all$y.vs.c.noNa.sigPadjUp$symbol == "Sbno2")
## [1] 623
# from its rank among the up-regulated genes, Sbno2 is on rank 623 -> Sbno2 was
# not under the top ranking genes in RNAseq, but it was identified based on
# additional omics data (s. publication)

# #__________________________________________________________________________
# # QC: Heatmap of the sample-to-sample distances------------------------------
# #__________________________________________________________________________
sampleDists <- dist(t(assay(vsd.b.t)))
sampleDists
## dsRed_1 dsRed_2 dsRed_3 STAT3_1 STAT3_2 STAT3_3 Y640F_1 Y640F_2
## dsRed_2 27.91731
## dsRed_3 24.59500 22.82104
## STAT3_1 46.16121 46.76163 42.80367
## STAT3_2 46.51054 46.73651 42.81596 18.15393
## STAT3_3 46.58585 45.97680 42.94029 19.42535 19.15627
## Y640F_1 51.24987 50.34571 49.34906 47.01993 46.53709 46.80124
## Y640F_2 49.47140 49.29414 47.46007 44.33039 43.95986 44.30283 20.40253
## Y640F_3 49.21076 49.83089 47.52858 44.40474 44.04101 44.74889 20.12268 18.07457
library(pheatmap)
library("RColorBrewer")

png("14_sample_dist.png", width = 5, height = 5, units = 'in', res = 300)
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- vsd.b.t$geno
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)
dev.off()


# #__________________________________________________________________________
# # QC: Principal component plot of the samples------------------------------
# #__________________________________________________________________________
png("15_PCA.png", width = 5, height = 5, units = 'in', res = 300)
plotPCA(vsd.b.t, intgroup=c("geno"))
dev.off()


# #__________________________________________________________________________
# # QC: p-value distribution-------------------------------------------------
# #__________________________________________________________________________
png("16_pval_dist.png", width = 10, height = 5, units = 'in', res = 300)
par(mfrow=c(1, 2))
hist(l_df.res.noNa$s.vs.c.noNa$pvalue, main = "p-value distribution: s.vs.c", xlab = NULL)
hist(l_df.res.noNa$y.vs.c.noNa$pvalue, main = "p-value distribution: y.vs.c", xlab = NULL)
dev.off()


# #__________________________________________________________________________
# # QC: distribution of vst transformed values-------------------------------
# #__________________________________________________________________________
l_dens <- list()
for(i in 1:ncol(m_vsd.b.f)){
  l_dens[[i]] <- density(m_vsd.b.f[, i])}
v_col <- sample(colors(), size = 8, replace = F)

png("17_vst_dist.png", width = 10, height = 5, units = 'in', res = 300)
plot(l_dens[[1]], lwd = 2, col = "red", main = "plotDensityOfDifferentSamples", xlab ="")
for(i in 2:ncol(m_vsd.b.f)){lines(l_dens[[i]], col = i-1, lwd = 2)}
dev.off()


#__________________________________________________________________________
# Independent filtering of results------------------------
#__________________________________________________________________________
# stat3.vs.dsRed
# there are more sig. values in genes above a certain mean expression level
png("18_filtering_results.png", width = 5, height = 5, units = 'in', res = 300)
plot(res.s.vs.c$baseMean+1, -log10(res.s.vs.c$pvalue),
     log="x", xlab="mean of normalized counts",
     ylab=expression(-log[10](pvalue)),
     ylim=c(0,30),
     cex=.4, col=rgb(0,0,0,.3))
dev.off()


metadata(res.s.vs.c)$filterThreshold
## 34.89796% # 34.89% of lowest ranking genes where excluded (genes with all 0s included)
## 1.821104 # all genes with a mean count < 1.82 were removed
png("19_filtering_results.png", width = 5, height = 5, units = 'in', res = 300)
plot(metadata(res.s.vs.c)$filterNumRej,
     type="b", ylab="number of rejections",
     xlab="fractionFilteredOut")
lines(metadata(res.s.vs.c)$lo.fit, col="red")
abline(v=metadata(res.s.vs.c)$filterTheta)
dev.off()

# rank genes by their mean of normalized counts, filter out increasing fraction,
# so starting from the most lowly expressed genes.
# removing the very lowly expressed genes at the beginning increases the number
# of sig. genes. At higher expressed genes, filtering out genes results in a
# decrease of sig. genes


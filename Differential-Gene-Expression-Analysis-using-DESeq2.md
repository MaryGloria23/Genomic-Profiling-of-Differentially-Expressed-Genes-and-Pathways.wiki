#### This analysis was done across all cancer types. This is example code for Triple Negative Cancer analysis and the same exact code was applied for the other 7 cancer types accordingly.

### BREAST CANCERS

#### TRIPLE NEGATIVE BREAST CANCER

```{r}
library(dplyr)
#Reading the metadata file
TNBC_meta <- read.csv("TNBC_metadata.csv", row.names = 1, header = T, stringsAsFactors = T)
TNBC_meta
```

```{r}
levels(TNBC_meta$Condition)
```


```{r}
#when using DESeq the first level is treated as the control (in our case its normal), and the second is taken as the case group (in our case the disease).
#Releveling the metadata Conditions
TNBC_meta$Condition <- relevel(TNBC_meta$Condition, ref = "Normal")
#Check our levels again
levels(TNBC_meta$Condition)
```

```{r}
# Importing BREAT CANCER HISAT2's featurecounts
TNBC_countdata <- read.csv("breasthisat2_counts.txt", sep="\t", header=T, row.names=1, comment.char = "#")
head(TNBC_countdata)
```

```{r}
#Check the column names
colnames(TNBC_countdata)
```

```{r}
#Remove the unwanted columns
TNBC_countdata[c("Chr", "Start", "End", "Strand", "Length")] <- NULL
```

```{r}
#Renaming the Colnames (to remove the suffix "hisat_results." & "_sorted.bam")
                                                                                                                                                  colnames(TNBC_countdata) <- gsub("_sorted.bam", "", colnames(TNBC_countdata))
head(TNBC_countdata)
```

```{r}
colnames(TNBC_countdata) <- gsub("hisat_results.", "", colnames(TNBC_countdata))
head(TNBC_countdata)
```
```{r}
rownames(TNBC_meta)
```

```{r}
TNBC_data <- TNBC_countdata[, c("SRR1982585", "SRR1982593", "SRR1982594", "SRR1982595", "SRR1982602" , "SRR1982605", "SRR1982587", "SRR1982589", "SRR1982596", "SRR1982601", "SRR1982603", "SRR1982604")] 

TNBC_data
```

```{r}
#Check if samples in the countdata matrix have a corresponding entry in the metadata file
all(rownames(TNBC_meta) %in% colnames(TNBC_data))
```

```{r}
#Check if the order of the samples in the matrix is similar to that in the metadata file.
all(colnames(TNBC_data) == rownames(TNBC_meta))
```

```{r}
#Since the Order is not the same, we shall rearrange our count matrix using rownames of meta using;
TNBC_data <- TNBC_data[, rownames(TNBC_meta)]
```

```{r}
all(colnames(TNBC_data) == rownames(TNBC_meta))
```


```{r}
library(DESeq2)
#Importing the data into DESeqDataSet Object
dds_TNBC <- DESeqDataSetFromMatrix(countData = TNBC_data,
                              colData = TNBC_meta,
                              design = ~ Condition)
dds_TNBC
```
Pass the DESeqDataset object through the DESeq() function which will first normalize our counts, then performs an estimation of size factors (which control for differences in the library size of the sequencing experiments) and finally the estimation of dispersion for each gene by fitting the object to a generalized linear model,glm and producing the corresponding pvalues at a 90% confidence.

Normalization of counts is such an import step because of 2 main reasons;

Some genes are considerably larger than others hence we expect more reads to align onto these genes compared to smaller genes, something that is no where associated to the gene's expression profile.
Some samples may be deeply sequenced as compared to others, hence we expect such samples to have more reads mapping to genes than others.
```{r}
#Differential Expression
dds_TNBC <- DESeq(dds_TNBC)

#Extracting the results from the formed dds object
res_TNBC <- results(dds_TNBC, alpha = 0.05)
head(res_TNBC, 10)

```

```{r}
summary(res_TNBC)
```
Data Quaity assessment with plots
For generating heatmaps and more quality plots it is reccommended to first transform our data. There are 2 common waays of transformation; which produce transformed data on the log2 scale which has been normalized with respect to library size or other normalization factors.

Variance Stabilizing Transformations (VST) and
regularized logarithm, rlog
The goal of transformation is to eliminate any variance arising when the mean is low.
```{r}
#Count data Transformations
vsd_TNBC <- vst(dds_TNBC, blind=FALSE)  #computing for Variance Stabilizing Transformation
rld_TNBC <- rlog(dds_TNBC, blind=FALSE) #Computing for regularised logarithm
```

```{r}
#A look at the generated matrices in contrast to the original 
#Original count matrix
head(TNBC_data)
```

```{r}
#Count matrix for vsd
head(assay(vsd_TNBC)) #Assay extracts a matrix of normalized counts
```

```{r}
#Count matrix produced by rlog
head(assay(rld_TNBC))
```
Effects of transformation on the variance We will use the dispersion plot to explore the effects of transformation on the variance in our data. This plots the standard deviation of the transformed data across samples, against the mean, using the shifted logarithm transformation, the regularized log transformation and the variance stabilizing transformation.

What we expect: The shifted logarithm has elevated standard deviation in the lower count range, and the regularized log to a lesser extent, while for the variance stabilized data the standard deviation is roughly constant along the whole dynamic range.

```{r}
library(vsn)
#Dispersion Plots

#for the untransformed dds
ntd_TNBC <- normTransform(dds_TNBC)
meanSdPlot(assay(ntd_TNBC))

#for vst
meanSdPlot(assay(vsd_TNBC))

#For rlog
meanSdPlot(assay(rld_TNBC))

```
We will use the vst transformed data obtained from above for the plots, since its the most recommended approach.

1. Heatmap of Count matrix.
We will first use the heatmap to explore the quality for the count matrix.
```{r}
library(pheatmap)
select <- order(rowMeans(counts(dds_TNBC,normalized=TRUE)), decreasing=TRUE)[1:20]
df <- as.data.frame(colData(dds_TNBC))
pheatmap(assay(vsd_TNBC)[select,], cluster_rows=FALSE, show_rownames=FALSE,
cluster_cols=FALSE, annotation_col=df)
```
```{r}
library(RColorBrewer)
#Calculate sample-2-sample distances
sampleDists <- dist(t(assay(vsd_TNBC)))

sampleDistMatrix <- as.matrix(sampleDists) #Converting the dist object to matrix
rownames(sampleDistMatrix) <- vsd_TNBC$Condition
colnames(sampleDistMatrix) <- rownames(TNBC_meta) 

#Defining the colors
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)

pheatmap(sampleDistMatrix,
clustering_distance_rows=sampleDists,
clustering_distance_cols=sampleDists,
col=colors)
```

```{r}
plotPCA(vsd_TNBC, intgroup="Condition")
```
```{r}
library(calibrate)
#Including samples in the pca plot
#PCA Analysis
mycols <- brewer.pal(8, "Dark2")[1:length(unique(TNBC_meta$Condition))]

rld_pca <- function (rld_TNBC, intgroup = "Condition", ntop = 500, colors=NULL, legendpos="bottomleft", main="PCA Biplot", textcx=1, ...) {

require(RColorBrewer)
rv = rowVars(assay(rld_TNBC))
select = order(rv, decreasing = TRUE)[seq_len(min(ntop, length(rv)))]
pca = prcomp(t(assay(rld_TNBC)[select, ]))
fac = factor(apply(as.data.frame(colData(rld_TNBC)[, intgroup, drop = FALSE]), 1, paste, collapse = " : "))
if (is.null(colors)) {
if (nlevels(fac) >= 3) {
colors = brewer.pal(nlevels(fac), "Paired")
} else {
colors = c("black", "red")
}
}

pc1var <- round(summary(pca)$importance[2,1]*100, digits=1)
pc2var <- round(summary(pca)$importance[2,2]*100, digits=1)
pc1lab <- paste0("PC1 (",as.character(pc1var),"%)")
pc2lab <- paste0("PC1 (",as.character(pc2var),"%)")
plot(PC2~PC1, data=as.data.frame(pca$x), bg=colors[fac], pch=21, xlab=pc1lab, ylab=pc2lab, main=main, ...)
with(as.data.frame(pca$x), textxy(PC1, PC2, labs=rownames(as.data.frame(pca$x)), cex=textcx))
legend(legendpos, legend=levels(fac), col=colors, pch=20)
}
rld_pca(rld_TNBC, colors=mycols, intgroup="Condition", xlim=c(-75, 35))
```

```{r}
#Dispersion plot
plotDispEsts(dds_TNBC, main="Dispersion plot for DESeq")
```
```{r}
#Obtain the coefficient to use for shrinkage
resultsNames(dds_TNBC)
```

```{r}
#Computing for size shrikage using apeglm
resLFC <- lfcShrink(dds_TNBC, coef="Condition_Disease_vs_Normal", type="apeglm")
```

```{r}
head(resLFC)
#MA plot for shrinked values
plotMA(resLFC, ylim=c(-2,2))
```

```{r}
# comparison of MA plot for unshrinked values and shrinked valued
par(mfrow=c(1,2))
plotMA(res_TNBC, ylim=c(-2,2), main="Unshrunken")  #Unshrinked values
plotMA(resLFC, ylim=c(-2,2), main="Shrunken ")  #Shrinked values
```

```{r}
#Alternative shrinkage estimators

#using the ashr method
resAsh <- lfcShrink(dds_TNBC, coef=2, type="ashr")

#Using the normal method
resNorm <- lfcShrink(dds_TNBC, coef=2, type="normal")

#Generating MA plots comparing the 3 shrinkage estimators
#mar sets the margin sizes in the following order: bottom, left, top, right
par(mfrow=c(1,3), mar=c(4,4,2,1)) 
xlim <- c(1,1e5); ylim <- c(-3,3)
plotMA(resLFC, xlim=xlim, ylim=ylim, main="apeglm")
plotMA(resNorm, xlim=xlim, ylim=ylim, main="normal")
plotMA(resAsh, xlim=xlim, ylim=ylim, main="ashr")
```

```{r}
#Exploring p-value frequency
hist(res_TNBC$pvalue, breaks=50, col="grey")
```

```{r}
#Reorder res based on pvalues
resOrdered <- res_TNBC[order(res_TNBC$pvalue),]
head(resOrdered)
```

```{r}
#Top 6 significant genes
#Only subsettting genes with Significant padj value
resSig <- subset(resOrdered, padj < 0.05)

#Sum of significant genes
nrow(resSig)
head(resSig)
```
```{r}
#For the gene with the minimum padj
plotCounts(dds_TNBC, gene=which.min(res_TNBC$padj), intgroup="Condition")
#Plot counts for the top 6 
par(mfrow=c(2,3))
plotCounts(dds_TNBC, gene="ENSG00000183914", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000198198", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000135775", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000164961", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000138614", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000165526", intgroup="Condition")
```

```{r}
#Lowest 6 Significant genes
tail(resSig)
```

```{r}
par(mfrow=c(2,3))
plotCounts(dds_TNBC, gene="ENSG00000137942", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000165359", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000127993", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000138378", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000156711", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000167286", intgroup="Condition")
```

```{r}
#Confirming the plots with that of unsignificant genes
tail(na.omit(resOrdered))
```
```{r}
par(mfrow=c(2,3))
plotCounts(dds_TNBC, gene="ENSG00000019144", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000150776", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000183605", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000149131", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000019995", intgroup="Condition")
plotCounts(dds_TNBC, gene="ENSG00000129354", intgroup="Condition")
```

```{r}
sum(res_TNBC$padj < 0.05, na.rm=TRUE)
```
```{r}
library(AnnotationDbi)
library(org.Hs.eg.db)
#list of all available key types
columns(org.Hs.eg.db) 
```

```{r}
#list of all available key types
columns(org.Hs.eg.db) 
convertIDs <- function( ids, fromKey, toKey, db, ifMultiple=c( "putNA", "useFirst" ) ) {
stopifnot( inherits( db, "AnnotationDb" ) )
ifMultiple <- match.arg( ifMultiple )
suppressWarnings( selRes <- AnnotationDbi::select(
db, keys=ids, keytype=fromKey, columns=c(fromKey,toKey) ) )
if( ifMultiple == "putNA" ) {
duplicatedIds <- selRes[ duplicated( selRes[,1] ), 1 ]
selRes <- selRes[ ! selRes[,1] %in% duplicatedIds, ] }
return( selRes[ match( ids, selRes[,1] ), 2 ] )
}
res_TNBC_copy <- res_TNBC #making a backup
res_TNBC$hgnc_symbol <- convertIDs( row.names(res_TNBC), "ENSEMBL", "SYMBOL", org.Hs.eg.db )
res_TNBC$entrezid <- convertIDs( row.names(res_TNBC), "ENSEMBL", "ENTREZID", org.Hs.eg.db )

head(res_TNBC, 10)
```

```{r}
library(reactome.db)
res2 <- res_TNBC[ res_TNBC$entrezid %in% keys( reactome.db, "ENTREZID" ) & !is.na( res_TNBC$padj ) , ]
head(res2)

#Next we use select for AnnotationDbi to map entrez_id to Reactome_IDs
reactomeTable <- AnnotationDbi::select( reactome.db,
                                        keys=as.character(res2$entrezid), keytype="ENTREZID",
                                        columns=c("ENTREZID","REACTOMEID") )

head(reactomeTable, 10)

#We then tell which genes are members of which Reactome Paths.
incm <- do.call( rbind, with(reactomeTable, tapply(
   ENTREZID, factor(REACTOMEID), function(x) res2$entrezid %in% x ) ))
colnames(incm) <- res2$entrez
str(incm)

#We remove all rows corresponding to Reactome Paths with less than 20 or more than 80 assigned genes.
within <- function(x, lower, upper) (x>=lower & x<=upper)
incm <- incm[ within(rowSums(incm), lower=20, upper=80), ]

#We test whether the genes in a Reactome Path behave in a special way in our experiment,
testCategory <- function(reactomeID) {
   isMember <- incm[ reactomeID, ]
   data.frame(
      reactomeID = reactomeID,
      numGenes = sum( isMember ),
      avgLFC = mean( res2$log2FoldChange[isMember] ),
      sdLFC = sd( res2$log2FoldChange[isMember] ),
      zValue = mean( res2$log2FoldChange[isMember] ) /sd( res2$log2FoldChange[isMember] ),
      strength = sum( res2$log2FoldChange[isMember] ) / sqrt(sum(isMember)),
      pvalue = t.test( res2$log2FoldChange[ isMember ] )$p.value,
      reactomeName = reactomePATHID2NAME[[reactomeID]],
      stringsAsFactors = FALSE ) }

#We call the function for all Paths in our incidence matrix and collect the results in a data frame:
reactomeResult <- do.call( rbind, lapply( rownames(incm), testCategory ) )
head(reactomeResult)

#Now we perform Multiple Testing Adjustment again since we had to compare multiple elememts 
reactomeResult$padjust <- p.adjust( reactomeResult$pvalue, "BH" )

#We obtain the reactomeID with significant p.adj values in our comparison of normal vs disease
reactomeResultSignif <- reactomeResult[ reactomeResult$padjust < 0.05, ]

head( reactomeResultSignif[ order(-reactomeResultSignif$strength), ] ,20)[c("reactomeID", "numGenes" ,"reactomeName")]

```

```{r}
#Exporting the resSig genes
write.table(as.data.frame(res_TNBC),
            file="TNBC_condition_DEG_all.csv")

```
# Differential Gene Expression and Pathway Enrichment Analysis in a Cross Cancer Context

## Background
Cancer is a complex and heterogeneous disease characterized by the uncontrolled growth and spread of abnormal cells. While cancers are often categorized into broad groups such as solid tumors, hematological malignancies, and skin cancers, each type exhibits unique genetic and molecular profiles. These differences are reflected in the varying gene expression patterns and biological pathways that drive cancer development and progression. 

Differential gene expression analysis allows researchers to identify genes that are significantly up- or downregulated in different cancer types, while pathway enrichment analysis reveals the biological pathways most affected by these changes. By comparing these analyses across multiple cancer types, researchers can uncover shared and exclusive pathways, offering insights into common mechanisms of tumorigenesis.

## Workflow
The workflow for this project includes:
* `FastQC` for quality checks
* `MultiQC` to collect quality statistics
* `Trim_galore` for read trimming
* `HISAT2` for classical read alignment
* `subreads` for feature count generation
* Differential Gene Expression in R using `DESeq2`
* Pathway enrichment Analysis using `gProfiler2`
* Visualization using UpSet plots, dotplots, heatmaps, venn diagrams and volcona plots among others


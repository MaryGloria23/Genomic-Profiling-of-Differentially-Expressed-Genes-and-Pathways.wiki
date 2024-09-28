# DATA PREPARATION FOR PATHWAY ENRICHMENT ANALYSIS

```{r}
#Load required libraries
library(openxlsx)
library(ggplot2)
library(ggVennDiagram)
library(tidyr)
library(dplyr)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)
library(clusterProfiler)
library(gprofiler2)
library(fgsea)
library(msigdbr)
library(GSEABase)
library(ComplexHeatmap)
library(tibble)
library(ComplexUpset)

```


READING IN FILES FOR EACH TYPE OF CANCER
```{r}
#BREAST CANCERS (TRIPLE NEGATIVE CANCER AND HER2)
degs_TNBC <- read.csv('TNBC_condition_DEG_all.csv',
                  header = T, sep = " ")

degs_HER2 <- read.csv('HER2_condition_DEG_all.csv',
                  header = T, sep = " ")

#LUNG CANCERS (KRAS AND EGFR&MET MUTATATED)
degs_KRAS <- read.csv('KRAS_condition_DEG_all.csv',
                  header = T, sep = " ")

degs_EGFR <- read.csv('EGFR_condition_DEG_all.csv',
                  header = T, sep = " ")

#MELANOMAS (SKIN KAPOSI SARCOMA, GI KAPOSI SARCOMA AND UVEAL OCULAR CANCER)
degs_SkinKS <- read.csv('SkinKS_condition_DEG_all.csv',
                  header = T, sep = " ")

degs_GIKS <- read.csv('GIKS_condition_DEG_all.csv',
                  header = T, sep = " ")

degs_UVEAL <- read.csv('UVEAL_condition_DEG_all.csv',
                  header = T, sep = " ")

#LEUKEMIA
degs_LEUK <- read.csv('LEUK_condition_DEG_all.csv',
                  header = T, sep = " ")
```

VIEWING ONE OF THE FILES
```{r}
head(degs_TNBC)
```

```{r}
colnames(degs_TNBC)
```
SETTING UP FOR OVER REPRESENTATION ANALYSIS USING gProfiler

Defining some thresholds to annotate if a gene is upregulated or downregulated
```{r}
#set thresholds
logFC_threshold = 0.58
padj_threshold=0.05
```

Annotation of the DEGs for each cancer type
```{r}
#and annotate
# Create a list of dataframes
degs_list <- list(
  TNBC = degs_TNBC,
  HER2 = degs_HER2,
  KRAS = degs_KRAS,
  EGFR = degs_EGFR,
  SkinKS = degs_SkinKS,
  GIKS = degs_GIKS,
  UVEAL = degs_UVEAL,
  LEUK = degs_LEUK
)


degs_list <- lapply(degs_list, function(df) {
  df %>%
    mutate(regulation = case_when(
      log2FoldChange > logFC_threshold & padj < padj_threshold ~ 'Upregulated',
      log2FoldChange < -logFC_threshold & padj < padj_threshold ~ 'Downregulated',
      TRUE ~ 'Not significant'
    )) %>%
    filter(
      !is.na(hgnc_symbol),
      !duplicated(hgnc_symbol)
    )
})


# Update the original dataframes
degs_TNBC <- degs_list$TNBC
degs_HER2 <- degs_list$HER2
degs_KRAS <- degs_list$KRAS
degs_EGFR <- degs_list$EGFR
degs_SkinKS <- degs_list$SkinKS
degs_GIKS <- degs_list$GIKS
degs_UVEAL <- degs_list$UVEAL
degs_LEUK <- degs_list$LEUK
```

Checking if the annotation was done correctly
```{r}
# Iterate over the list and print the message and table for each dataframe
for (name in names(degs_list)) {
  cat("\nRegulation table for", name, "cancer:\n")
  print(table(degs_list[[name]]$regulation))
}
```


Volcano Plot to further check annotation
```{r}
# Create individual volcano plots for each cancer type
plot_TNBC <- ggplot(degs_TNBC, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "a) Triple Negative Breast Cancer", #x = "log2 Fold Change", 
       y = "-log10 Adj. P-value") +
  guides(color = "none")  # Remove the legend for color

plot_HER2 <- ggplot(degs_HER2, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "b) HER2", #x = "log2 Fold Change", 
       y = "-log10 Adj. P-value") +
  guides(color = "none")

plot_KRAS <- ggplot(degs_KRAS, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "c) KRAS", x = "log2 Fold Change", y = "-log10 Adj. P-value") +
  guides(color = "none")

plot_EGFR <- ggplot(degs_EGFR, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "d) EGFR_MET_Mutated", x = "log2 Fold Change", y = "-log10 Adjusted P-value") +
  guides(color = "none")

plot_SkinKS <- ggplot(degs_SkinKS, aes(x = log2FoldChange,
                                       y = -log10(padj),
                                       color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "e) Skin Kaposi Sarcoma", #x = "log2 Fold Change", 
       y = "-log10 Adj. P-value") +
  guides(color = "none")

plot_GIKS <- ggplot(degs_GIKS, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "f) GI Kaposi Sarcoma", #x = "log2 Fold Change", 
       y = "-log10 Adj. P-value") +
  guides(color = "none")
  
plot_UVEAL <- ggplot(degs_UVEAL, aes(x = log2FoldChange,
                                     y = -log10(padj),
                                     color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA)) +
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "g) UVEAL", x = "log2 Fold Change", y = "-log10 Adj. P-value") +
  guides(color = "none")

plot_LEUK <- ggplot(degs_LEUK, aes(x = log2FoldChange,
                                   y = -log10(padj),
                                   color = regulation)) + 
  geom_point() +
  theme_minimal() + 
  theme(plot.background = element_rect(fill = "white", color = NA),
        legend.position = "bottom") +  # Position legend at the bottom 
  geom_hline(yintercept = -log10(padj_threshold), linetype = "dotted", color = "black") + 
  geom_vline(xintercept = logFC_threshold, linetype = "dotted", color = "black") + 
  geom_vline(xintercept = -logFC_threshold, linetype = "dotted", color = "black") +
  scale_color_manual(values = c("Upregulated" = "red", "Downregulated" = "darkblue", "Not significant" = "lightgrey")) +
  labs(title = "h) LEUKEMIA", x = "log2 Fold Change", y = "-log10 Adj. P-value")

# Display the plots in a facet wrap
facet_plotone <- gridExtra::grid.arrange(plot_TNBC, plot_HER2, plot_KRAS, plot_EGFR, ncol = 2)
facet_plotone

facet_plottwo <- gridExtra::grid.arrange(plot_SkinKS, plot_GIKS, plot_UVEAL, plot_LEUK, ncol = 2)
facet_plottwo

#facet_plotone <- ggpubr::ggarrange(plot_TNBC, plot_HER2, plot_KRAS, plot_EGFR, ncol = 2, nrow = 2, common.lengend = TRUE)
#facet_plotone

#facet_plottwo <- ggpubr::ggarrange(plot_SkinKS, plot_GIKS, plot_UVEAL, plot_LEUK, ncol = 2, nrow = 2, common.lengend = TRUE)
#facet_plottwo

# Save each plot individually
ggsave("TNBC_volcano_plot.png", plot = plot_TNBC, width = 8, height = 6, dpi = 300)
ggsave("HER2_volcano_plot.png", plot = plot_HER2, width = 8, height = 6, dpi = 300)
ggsave("KRAS_volcano_plot.png", plot = plot_KRAS, width = 8, height = 6, dpi = 300)
ggsave("EGFR_volcano_plot.png", plot = plot_EGFR, width = 8, height = 6, dpi = 300)
ggsave("SkinKS_volcano_plot.png", plot = plot_SkinKS, width = 8, height = 6, dpi = 300)
ggsave("GIKS_volcano_plot.png", plot = plot_GIKS, width = 8, height = 6, dpi = 300)
ggsave("UVEAL_volcano_plot.png", plot = plot_UVEAL, width = 8, height = 6, dpi = 300)
ggsave("LEUK_volcano_plot.png", plot = plot_LEUK, width = 8, height = 6, dpi = 300)

# Save the facet object as a PNG file
ggsave("facet_plotone.png", plot = facet_plotone, width = 12, height = 8, dpi = 300)
ggsave("facet_plottwo.png", plot = facet_plottwo, width = 12, height = 8, dpi = 300)
```




```{r}
#Exporting the file annotated with regulation column
write.table(as.data.frame(degs_TNBC),
            file="TNBC_regulation.csv")
write.table(as.data.frame(degs_HER2),
            file="HER2_regulation.csv")
write.table(as.data.frame(degs_KRAS),
            file="KRAS_regulation.csv")
write.table(as.data.frame(degs_EGFR),
            file="EGFR_regulation.csv")
write.table(as.data.frame(degs_SkinKS),
            file="SKINKS_regulation.csv")
write.table(as.data.frame(degs_GIKS),
            file="GIKS_regulation.csv")
write.table(as.data.frame(degs_UVEAL),
            file="UVEAL_regulation.csv")
write.table(as.data.frame(degs_LEUK),
            file="LEUKEMIA_regulation.csv")
```

ISOLATING THE UPREGULATED AND DOWNREGULATED GENES FOR EACH CANCER TYPE

```{r}
genes_TNBC <- degs_TNBC %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_HER2 <- degs_HER2 %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_KRAS <- degs_KRAS %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_EGFR <- degs_EGFR %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_SKINKS <- degs_SkinKS %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_GIKS <- degs_GIKS %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_UVEAL <- degs_UVEAL %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)

genes_LEUK <- degs_LEUK %>%
  mutate(type = case_when(
    regulation == 'Upregulated' ~ 'upregulated',
    regulation == 'Downregulated' ~ 'downregulated'
  )) %>%
  select(hgnc_symbol, type) %>%
  split(.$type) %>%
  lapply(pull, hgnc_symbol)
```

UPREGULATED GENES
```{r}
#isolating
upgenes_TNBC <- degs_TNBC %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_HER2 <- degs_HER2 %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_KRAS <- degs_KRAS %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_EGFR <- degs_EGFR %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_SKINKS <- degs_SkinKS %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_GIKS <- degs_GIKS %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_UVEAL <- degs_UVEAL %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)

upgenes_LEUK <- degs_LEUK %>%
  filter(regulation == 'Upregulated') %>%
  pull(hgnc_symbol)
```

```{r}
downgenes_TNBC <- degs_TNBC %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_HER2 <- degs_HER2 %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_KRAS <- degs_KRAS %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_EGFR <- degs_EGFR %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_SKINKS <- degs_SkinKS %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_GIKS <- degs_GIKS %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_UVEAL <- degs_UVEAL %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)

downgenes_LEUK <- degs_LEUK %>%
  filter(regulation == 'Downregulated') %>%
  pull(hgnc_symbol)
```

GETTING BACKGROUND GENE LIST FOR EACH CANCER TYPE
For RNA sequencing data, a background list would be any gene that was expressed in the dataset.
```{r}
background_TNBC <- degs_TNBC %>%
  pull(hgnc_symbol)

background_HER2 <- degs_HER2 %>%
  pull(hgnc_symbol)

background_KRAS <- degs_KRAS %>%
  pull(hgnc_symbol)

background_EGFR <- degs_EGFR %>%
  pull(hgnc_symbol)

background_SKINKS <- degs_SkinKS %>%
  pull(hgnc_symbol)

background_GIKS <- degs_GIKS %>%
  pull(hgnc_symbol)

background_UVEAL <- degs_UVEAL %>%
  pull(hgnc_symbol)

background_LEUK <- degs_LEUK %>%
  pull(hgnc_symbol)
```

OVERREPRESENTATION ANALYSIS USING gProfiler
This is a statistical method to evaluate whether there is an enrichment in particular pathway based on the number of expected genes versus the number of genes in our DEG list.

First, ensure upregulated genes come before the downregulated

```{r}
# Define a function to process genes for a specific cancer type
process_genes <- function(degs) {
  genes <- list(
    upregulated = degs$upregulated,
    downregulated = degs$downregulated
  )
  return(genes)
}

# Process genes for each cancer type
genes_TNBC <- process_genes(genes_TNBC)
genes_HER2 <- process_genes(genes_HER2)
genes_KRAS <- process_genes(genes_KRAS)
genes_EGFR <- process_genes(genes_EGFR)
genes_SKINKS <- process_genes(genes_SKINKS)
genes_GIKS <- process_genes(genes_GIKS)
genes_UVEAL <- process_genes(genes_UVEAL)
genes_LEUK <- process_genes(genes_LEUK)

# Now genes for each cancer type are structured with upgenes and downgenes lists
```

```{r}

ORA_gp_TNBC <- gost(genes_TNBC,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    #sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    sources = c('GO:BP', 'KEGG', 'REAC'),
                    custom_bg = background_TNBC)

ORA_gp_HER2 <- gost(genes_HER2,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_HER2)

ORA_gp_KRAS <- gost(genes_KRAS,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_KRAS)

ORA_gp_EGFR <- gost(genes_EGFR,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_EGFR)

ORA_gp_SKINKS <- gost(genes_SKINKS,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_SKINKS)

ORA_gp_GIKS <- gost(genes_GIKS,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_GIKS)

ORA_gp_UVEAL <- gost(genes_UVEAL,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_UVEAL)

ORA_gp_LEUK <- gost(genes_LEUK,
                    correction_method = 'fdr',
                    domain_scope = 'custom_annotated', #annotation refers to the data source (i.e. gene list).
                                                       #filtering out non-annotated genes in the data source is
                                                       #the default behaviour of gProfiler and results in less
                                                       #enrichment of very large "noise" terms
                    sources = c('GO:BP','KEGG','REAC','WP', 'GO:MF', 'GO:CC', 'TF', 'MIRNA', 'CORUM', 'HP', 'HPA'),
                    custom_bg = background_LEUK)
```

Plotting the results from gprofiler
```{r}
plot_gp_TNBC <- gostplot(ORA_gp_TNBC, capped = FALSE, interactive = FALSE)
highlighted_TNBC <- publish_gostplot(plot_gp_TNBC, highlight_terms = c("CORUM:162", "GO:1990400", "KEGG:04658", "MIRNA:hsa-miR-6773-5p", "WP:WP5098", "CORUM:6972", "GO:0006670", "GO:0036156", "GO:0004758", "HP:0012862", "MIRNA:hsa-miR-5583-5p"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_TNBC_plot.png", plot = highlighted_TNBC, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_HER2 <- gostplot(ORA_gp_HER2, capped = FALSE, interactive = FALSE)
highlighted_HER2 <- publish_gostplot(plot_gp_HER2, highlight_terms = c("CORUM:563", "GO:0043461", "GO:0000276", "GO:0140260", "HP:0003535", "MIRNA:hsa-miR-548ao-5p", "REAC:R-HSA-5696398", "GO:0016525", "GO:0005737", "GO:0097367", "TF:M01199"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_HER2_plot.png", plot = highlighted_HER2, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_KRAS <- gostplot(ORA_gp_KRAS, capped = FALSE, interactive = FALSE)
highlighted_KRAS <- publish_gostplot(plot_gp_KRAS, highlight_terms = c("CORUM:6553", "MIRNA:hsa-miR-4529-5p", "REAC:R-HSA-5693568", "TF:M07062_1", "WP:WP2857", "CORUM:6668", "GO:0099503", "TF:M10065_1"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_KRAS_plot.png", plot = highlighted_KRAS, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_EGFR <- gostplot(ORA_gp_EGFR, capped = FALSE, interactive = FALSE)
highlighted_EGFR <- publish_gostplot(plot_gp_EGFR, highlight_terms = c("CORUM:6823", "GO:0051543", "GO:0004601", "HP:0002423", "REAC:R-HSA-8857538", "WP:WP5315", "CORUM:3174", "GO:1990112", "HPA:0030443", "KEGG:05340", "WP:WP5218"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_EGFR_plot.png", plot = highlighted_EGFR, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_SKINKS <- gostplot(ORA_gp_SKINKS, capped = FALSE, interactive = FALSE)
highlighted_SKINKS <- publish_gostplot(plot_gp_SKINKS, highlight_terms = c("CORUM:1992", "GO:0006640", "GO:0005576", "GO:0005149", "HPA:0450000", "CORUM:6586", "GO:0001944", "GO:0071944", "GO:0005201", "HP:0001073"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_SKINKS_plot.png", plot = highlighted_SKINKS, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_GIKS <- gostplot(ORA_gp_GIKS, capped = FALSE, interactive = FALSE)
highlighted_GIKS <- publish_gostplot(plot_gp_GIKS, highlight_terms = c("CORUM:189", "GO:0016586", "KEGG:04714", "REAC:R-HSA-8939243", "WP:WP5351", "CORUM:5740", "GO:0001944", "GO:0071944", "GO:0030246", "HPA:0640202", "KEGG:04151", "REAC:R-HSA-5083635", "WP:WP3888"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_GIKS_plot.png", plot = highlighted_GIKS, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_UVEAL <- gostplot(ORA_gp_UVEAL, capped = FALSE, interactive = FALSE)
highlighted_UVEAL <- publish_gostplot(plot_gp_UVEAL, highlight_terms = c("GO:0048856", "GO:0071944", "GO:0005201", "HP:0000272", "HPA:0640693", "KEGG:04512", "MIRNA:hsa-miR-335-5p", "REAC:R-HSA-1474244", "TF:M13128_1", "WP:WP5055", "CORUM:6203", "GO:0043473", "GO:0033162", "HP:0009887", ""))
# Save the plot as a PNG file
ggsave(filename = "highlighted_UVEAL_plot.png", plot = highlighted_UVEAL, 
       width = 14, height = 8, dpi = 500)
```

```{r}
plot_gp_LEUK <- gostplot(ORA_gp_LEUK, capped = FALSE, interactive = FALSE)
highlighted_LEUK <- publish_gostplot(plot_gp_LEUK, highlight_terms = c("GO:0002250", "GO:0042101", "GO:0003823", "HP:0025540", "KEGG:05168", "CORUM:115", "GO:0051239", "GO:0005737", "GO:0005515", "HP:0009027"))
# Save the plot as a PNG file
ggsave(filename = "highlighted_LEUK_plot.png", plot = highlighted_LEUK, 
       width = 14, height = 8, dpi = 500)
```

```{r}
# Generate individual plots for each cancer type with titles
plot_gp_TNBC <- gostplot(ORA_gp_TNBC, capped = FALSE, interactive = FALSE) + ggtitle("a) TNBC")
plot_gp_HER2 <- gostplot(ORA_gp_HER2, capped = FALSE, interactive = FALSE) + ggtitle("b) HER2")
plot_gp_KRAS <- gostplot(ORA_gp_KRAS, capped = FALSE, interactive = FALSE) + ggtitle("c) KRAS")
plot_gp_EGFR <- gostplot(ORA_gp_EGFR, capped = FALSE, interactive = FALSE) + ggtitle("d) EGFR")
plot_gp_SKINKS <- gostplot(ORA_gp_SKINKS, capped = FALSE, interactive = FALSE) + ggtitle("e) SKIN KS")
plot_gp_GIKS <- gostplot(ORA_gp_GIKS, capped = FALSE, interactive = FALSE) + ggtitle("f) GIKS")
plot_gp_UVEAL <- gostplot(ORA_gp_UVEAL, capped = FALSE, interactive = FALSE) + ggtitle("g) UVEAL")
plot_gp_LEUK <- gostplot(ORA_gp_LEUK, capped = FALSE, interactive = FALSE) + ggtitle("h) LEUKEMIA")

# Combine all plots into one facet-wrapped plot
facet_plot <- ggpubr::ggarrange(
  plot_gp_TNBC, plot_gp_HER2, plot_gp_KRAS, plot_gp_EGFR,
  plot_gp_SKINKS, plot_gp_GIKS, plot_gp_UVEAL, plot_gp_LEUK,
  ncol = 2, nrow = 4
)

facet_plot_three <- ggpubr::ggarrange(
  plot_gp_TNBC, plot_gp_HER2, plot_gp_KRAS, plot_gp_EGFR,
  ncol = 2, nrow = 2
)

facet_plot_four <- ggpubr::ggarrange(
  plot_gp_SKINKS, plot_gp_GIKS, plot_gp_UVEAL, plot_gp_LEUK,
  ncol = 2, nrow = 2
)

facet_plot_three
facet_plot_four

# Save the combined plot
ggsave("facet_plot_three.png", plot = facet_plot_three, width = 16, height = 12, dpi = 300)
ggsave("facet_plot_four.png", plot = facet_plot_four, width = 16, height = 12, dpi = 300)


```
EXTRACTING RESULTS FROM THE gProfiler object

```{r}
res_gp_TNBC <- ORA_gp_TNBC$result
res_gp_HER2 <- ORA_gp_HER2$result
res_gp_KRAS <- ORA_gp_KRAS$result
res_gp_EGFR <- ORA_gp_EGFR$result
res_gp_SKINKS <- ORA_gp_SKINKS$result
res_gp_GIKS <- ORA_gp_GIKS$result
res_gp_UVEAL <- ORA_gp_UVEAL$result
res_gp_LEUK <- ORA_gp_LEUK$result
```

Display of the results for selected cancer types
```{r}
head(res_gp_LEUK)
```

```{r}
# Define a function to create and save the plot for each result
create_gprofiler_plot <- function(res_gp, file_name, title) {
  gPr_plot <- res_gp %>%
    mutate(regulation = ifelse(grepl("upregulated", query, ignore.case = TRUE), "Upregulation", "Downregulation")) %>%
    filter(term_size > 10) %>%
    mutate(Gene_ratio = intersection_size / query_size) %>%
    slice_max(order_by = Gene_ratio, n = 30)
  
  plot <- ggplot(gPr_plot,
                 aes(x = Gene_ratio,
                     y = reorder(term_name, Gene_ratio),
                     color = regulation,
                     size = -log10(p_value))) + 
    geom_point() + 
    scale_y_discrete(breaks = gPr_plot$term_name,
                     labels = strtrim(gPr_plot$term_name, width = 30)) + 
    labs(x = 'Gene ratio',
         y = 'Term',
         color = 'Up/Downregulation',
         size = '-Log10(PValue)',
         title = title) + 
    scale_color_manual(breaks = c('Downregulation', 'Upregulation'),
                       values = c('steelblue1', 'firebrick3')) + 
    theme_minimal() + 
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", color = NA)
    ) + 
    facet_wrap(~ source, scales = 'free_y')
  
  ggsave(file_name, plot = plot, width = 12, height = 8, dpi = 300)
  return(plot)
}
```

Create and display plots for each cancer type

```{r, fig.width=12, fig.height=8}
# TNBC
plot_TNBC <- create_gprofiler_plot(res_gp_TNBC, "TNBC_plot.png", "TNBC")
ggsave("TNBC_plot.png", plot = plot_TNBC, width = 12, height = 8)

# HER2
plot_HER2 <- create_gprofiler_plot(res_gp_HER2, "HER2_plot.png", "HER2")
ggsave("HER2_plot.png", plot = plot_HER2, width = 12, height = 8)

# KRAS
plot_KRAS <- create_gprofiler_plot(res_gp_KRAS, "KRAS_plot.png", "KRAS")
ggsave("KRAS_plot.png", plot = plot_KRAS, width = 12, height = 8)

# EGFR
plot_EGFR <- create_gprofiler_plot(res_gp_EGFR, "EGFR_plot.png", "EGFR")
ggsave("EGFR_plot.png", plot = plot_EGFR, width = 12, height = 8)

# Skin KS
plot_SKINKS <- create_gprofiler_plot(res_gp_SKINKS, "SKINKS_plot.png", "Skin KS")
ggsave("SKINKS_plot.png", plot = plot_SKINKS, width = 12, height = 8)

# GI KS
plot_GIKS <- create_gprofiler_plot(res_gp_GIKS, "GIKS_plot.png", "GI KS")
ggsave("GIKS_plot.png", plot = plot_GIKS, width = 12, height = 8)

# Uveal
plot_UVEAL <- create_gprofiler_plot(res_gp_UVEAL, "UVEAL_plot.png", "Uveal")
ggsave("UVEAL_plot.png", plot = plot_UVEAL, width = 12, height = 8)

# Leukemia
plot_LEUK <- create_gprofiler_plot(res_gp_LEUK, "LEUK_plot.png", "Leukemia")
ggsave("LEUK_plot.png", plot = plot_LEUK, width = 12, height = 8)

```

SAVING gProfiler RESULTS
```{r}
library(data.table)

# Ensure FCS_gsea_all_TNBC is a data.table (though it already is, based on your class check)
setDT(res_gp_TNBC)
setDT(res_gp_HER2)
setDT(res_gp_KRAS)
setDT(res_gp_EGFR)
setDT(res_gp_SKINKS)
setDT(res_gp_GIKS)
setDT(res_gp_UVEAL)
setDT(res_gp_LEUK)

# Write the data.table to a CSV file
fwrite(res_gp_TNBC, file = "TNBC_ora_gp.csv")
fwrite(res_gp_HER2, file = "HER2_ora_gp.csv")
fwrite(res_gp_KRAS, file = "KRAS_ora_gp.csv")
fwrite(res_gp_EGFR, file = "EGFR_ora_gp.csv")
fwrite(res_gp_SKINKS, file = "SKINKS_ora_gp.csv")
fwrite(res_gp_GIKS, file = "GIKS_ora_gp.csv")
fwrite(res_gp_UVEAL, file = "UVEAL_ora_gp.csv")
fwrite(res_gp_LEUK, file = "LEUKEMIA_ora_gp.csv")


```

VISUALIZATION FOR COMPARISON

FOR THE DIFFERENTIALLY EXPRESSED GENES

```{r}
# Combine upregulated and downregulated genes for each cancer type
genes_TNBC_all <- unique(c(genes_TNBC$upregulated, genes_TNBC$downregulated))
genes_HER2_all <- unique(c(genes_HER2$upregulated, genes_HER2$downregulated))
genes_KRAS_all <- unique(c(genes_KRAS$upregulated, genes_KRAS$downregulated))
genes_EGFR_all <- unique(c(genes_EGFR$upregulated, genes_EGFR$downregulated))
genes_SKINKS_all <- unique(c(genes_SKINKS$upregulated, genes_SKINKS$downregulated))
genes_GIKS_all <- unique(c(genes_GIKS$upregulated, genes_GIKS$downregulated))
genes_UVEAL_all <- unique(c(genes_UVEAL$upregulated, genes_UVEAL$downregulated))
genes_LEUK_all <- unique(c(genes_LEUK$upregulated, genes_LEUK$downregulated))
```

VENN DIAGRAMS
```{r}
library(VennDiagram)
library(grid)

# Define gene sets for Venn diagram
BREAST_geneset <- union(genes_TNBC_all, genes_HER2_all)
LUNG_geneset <- union(genes_KRAS_all, genes_EGFR_all)
MELANOMA_geneset <- Reduce(union, list(genes_SKINKS_all, genes_GIKS_all, genes_UVEAL_all))

venn_list <- list(
  BREAST = BREAST_geneset,
  SKIN_CANCERS = MELANOMA_geneset,
  LUNG = LUNG_geneset,
  LEUKEMIA = genes_LEUK_all
)

# Function to plot Venn diagram
plot_venn <- function(gene_sets, title) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    col = "transparent",
    fill = c("cornflowerblue", "green", "yellow", "darkorchid1"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05, 0.05, 0.05),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}

# Plot Venn diagram for all differentially expressed genes
plot_venn(venn_list, "Differentially Expressed Genes Venn Diagram")

#Save the plot
png(file = "DEG_Venn_Diagram.png")
plot_venn(venn_list, "Differentially Expressed Genes Venn Diagram")
dev.off()


```
TO COMPARE THE MELANOMAS DEGS
```{r}
melanoma_list <- list(SKINKS = genes_SKINKS_all,
                      GIKS = genes_GIKS_all,
                      UVEAL = genes_UVEAL_all)

# Function to plot Venn diagram
plot_venn <- function(gene_sets, title) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    col = "transparent",
    fill = c("violet", "red", "pink"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.1, 0.1, 0.1), # Increase the distance to move the labels further out
    cat.pos = c(-27, 27, 135), # Adjust positions to ensure labels are outside
    main = title
  )
  grid.draw(venn.plot)
}

# Plot Venn diagram for all differentially expressed genes
plot_venn(melanoma_list, "Melanoma Differentially Expressed Genes")

#Save the plot
png(file = "Melanoma_Venn_Diagram.png")
plot_venn(melanoma_list, "Melanoma Differentially Expressed Genes")
dev.off()
```
TO COMPARE BREAST CANCERS
```{r}
breast_list <- list(TNBC = genes_TNBC_all,
                      HER2 = genes_HER2_all)

# Function to plot Venn diagram with specified size
plot_venn <- function(gene_sets, title, height, width) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    height = 2000,  # Specify height
    width = 2000,    # Specify width
    col = "transparent",
    fill = c("darkgreen", "lightgreen"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}


# Plot Venn diagram for all differentially expressed genes
plot_venn(breast_list, "Breast_Cancers Differentially Expressed Genes")

#Save the plot
png(file = "Breastdegs_Venn_Diagram.png")
plot_venn(breast_list, "Breast_Cancers Differentially Expressed Genes")
dev.off()
```
TO COMPARE LUNG CANCERS
```{r}
lung_list <- list(KRAS = genes_KRAS_all,
                      EGFR_MET_Mutated = genes_EGFR_all)

# Function to plot Venn diagram with specified size
plot_venn <- function(gene_sets, title, height, width) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    height = 2000,  # Specify height
    width = 2000,    # Specify width
    col = "transparent",
    fill = c("darkblue", "lightblue"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}


# Plot Venn diagram for all differentially expressed genes
plot_venn(lung_list, "Lung_Cancers Differentially Expressed Genes")

#Save the plot
png(file = "Lungdegs_Venn_Diagram.png")
plot_venn(lung_list, "Lung_Cancers Differentially Expressed Genes")
dev.off()
```

UPSET PLOT FOR DEGS AMONG ALL CANCER TYPES
```{r}
# Create a dataframe for each cancer type with upregulated and downregulated genes
create_df <- function(genes, type) {
  up_df <- data.frame(Gene = genes$upregulated, Status = 'upregulated', Type = type)
  down_df <- data.frame(Gene = genes$downregulated, Status = 'downregulated', Type = type)
  rbind(up_df, down_df)
}

# Combine all the data into one dataframe
genes_TNBC_df <- create_df(genes_TNBC, "TNBC")
genes_HER2_df <- create_df(genes_HER2, "HER2")
genes_KRAS_df <- create_df(genes_KRAS, "KRAS")
genes_EGFR_df <- create_df(genes_EGFR, "EGFR")
genes_SKINKS_df <- create_df(genes_SKINKS, "SKINKS")
genes_GIKS_df <- create_df(genes_GIKS, "GIKS")
genes_UVEAL_df <- create_df(genes_UVEAL, "UVEAL")
genes_LEUK_df <- create_df(genes_LEUK, "LEUK")
```

```{r}
TNBC <- read.csv('TNBC_regulation.csv',
                      header = T, sep = " ")
HER2 <- read.csv('HER2_regulation.csv',
                 header = T, sep = " ")
KRAS <- read.csv('KRAS_regulation.csv',
                 header = T, sep = " ")
EGFR <- read.csv('EGFR_regulation.csv',
                 header = T, sep = " ")
LEUK <- read.csv('LEUKEMIA_regulation.csv',
                 header = T, sep = " ")
SKINKS <- read.csv('SKINKS_regulation.csv',
                 header = T, sep = " ")
GIKS <- read.csv('GIKS_regulation.csv',
                   header = T, sep = " ")
UVEAL <- read.csv('UVEAL_regulation.csv',
                 header = T, sep = " ")
```

```{r}
# Extract the required columns and filter the dataframes
TNBC_filtered <- TNBC %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
HER2_filtered <- HER2 %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
KRAS_filtered <- KRAS %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
EGFR_filtered <- EGFR %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
LEUK_filtered <- LEUK %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
SKINKS_filtered <- SKINKS %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
GIKS_filtered <- GIKS %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
UVEAL_filtered <- UVEAL %>% select(hgnc_symbol, regulation) %>% filter(regulation %in% c("Upregulated", "Downregulated"))
```

```{r}
# Add a column indicating the cancer type for each dataframe
TNBC_filtered <- TNBC_filtered %>% mutate(CancerType = "TNBC")
HER2_filtered <- HER2_filtered %>% mutate(CancerType = "HER2")
KRAS_filtered <- KRAS_filtered %>% mutate(CancerType = "KRAS")
EGFR_filtered <- EGFR_filtered %>% mutate(CancerType = "EGFR")
LEUK_filtered <- LEUK_filtered %>% mutate(CancerType = "LEUK")
SKINKS_filtered <- SKINKS_filtered %>% mutate(CancerType = "SKINKS")
GIKS_filtered <- GIKS_filtered %>% mutate(CancerType = "GIKS")
UVEAL_filtered <- UVEAL_filtered %>% mutate(CancerType = "UVEAL")

# Combine all the dataframes into one
all_cancers <- bind_rows(TNBC_filtered, HER2_filtered, KRAS_filtered, EGFR_filtered, LEUK_filtered, SKINKS_filtered, GIKS_filtered, UVEAL_filtered)

# Create a binary matrix indicating the presence of each gene in each cancer type
binary_matrix <- all_cancers %>%
  mutate(Presence = 1) %>%
  pivot_wider(names_from = CancerType, values_from = Presence, values_fill = list(Presence = 0)) %>%
  select(-regulation) %>%
  group_by(hgnc_symbol) %>%
  summarize(across(everything(), max))

# Merge the regulation information back into the binary matrix
all_cancers_regulation <- all_cancers %>%
  distinct(hgnc_symbol, .keep_all = TRUE) %>%
  select(hgnc_symbol, regulation)

binary_matrix <- binary_matrix %>%
  left_join(all_cancers_regulation, by = "hgnc_symbol")
```

```{r}
# Generate the upset plot

cancers <- colnames(binary_matrix[2:9])
binary_matrix[cancers] <- binary_matrix[cancers] == 1

upset_plot <- ComplexUpset::upset(binary_matrix, cancers, mode = "exclusive_intersection",
                                  base_annotations=list(
        'Intersection size'=intersection_size(text=list( vjust=-0.1, 
                                                          hjust=-0.1, angle=45), text_colors=c(
                on_background='brown', on_bar='brown'
            ),
            mapping=aes(fill=regulation)
        )
    ),
    set_sizes=(
        upset_set_size(
            geom=geom_bar(
                aes(fill = regulation),
                width=0.5,
            ),
            #position='right'
        ) + theme(axis.text.x=element_text(angle=90))),
        
    width_ratio=0.1)

upset_plot 


                                  
```
FOR THE ENRICHED PATHWAYS

Reading in pathway enrichment results
```{r}
TNBC_gp_ORA <- read.csv('TNBC_ora_gp.csv',
                 header = T)

HER2_gp_ORA <- read.csv('HER2_ora_gp.csv',
                 header = T)

KRAS_gp_ORA <- read.csv('KRAS_ora_gp.csv',
                 header = T)

EGFR_gp_ORA <- read.csv('EGFR_ora_gp.csv',
                 header = T)

SKINKS_gp_ORA <- read.csv('SKINKS_ora_gp.csv',
                 header = T)

GIKS_gp_ORA <- read.csv('GIKS_ora_gp.csv',
                 header = T)

UVEAL_gp_ORA <- read.csv('UVEAL_ora_gp.csv',
                 header = T)

LEUK_gp_ORA <- read.csv('LEUKEMIA_ora_gp.csv',
                 header = T)

head(TNBC_gp_ORA)
```

```{r}
# Extract the required columns and filter the dataframes
TNBC_gp_ORA <- TNBC_gp_ORA %>% select(query, term_name) 
HER2_gp_ORA <- HER2_gp_ORA %>% select(query, term_name)
KRAS_gp_ORA <- KRAS_gp_ORA %>% select(query, term_name)
EGFR_gp_ORA <- EGFR_gp_ORA %>% select(query, term_name)
SKINKS_gp_ORA <- SKINKS_gp_ORA %>% select(query, term_name)
GIKS_gp_ORA <- GIKS_gp_ORA %>% select(query, term_name)
UVEAL_gp_ORA <- UVEAL_gp_ORA %>% select(query, term_name)
LEUK_gp_ORA <- LEUK_gp_ORA %>% select(query, term_name)

head(TNBC_gp_ORA)
```

UPSET PLOT FOR THE DIFFERENT CANCER TYPES
```{r}
pathway_list <- list(
  TNBC = TNBC_gp_ORA$term_name,
  HER2 = HER2_gp_ORA$term_name,
  EGFR = EGFR_gp_ORA$term_name,
  KRAS = KRAS_gp_ORA$term_name,
  LEUKEMIA = LEUK_gp_ORA$term_name,
  SKINKS = SKINKS_gp_ORA$term_name,
  GIKS = GIKS_gp_ORA$term_name,
  UVEAL = UVEAL_gp_ORA$term_name
)

all_genes <- unique(unlist(pathway_list))
data <- data.frame(Gene = all_genes)
for (set in names(pathway_list)) {
  data[[set]] <- ifelse(data$Gene %in% pathway_list[[set]], 1, 0)
}
intersect <- names(pathway_list)

ComplexUpset::upset(data, intersect, mode = "exclusive_intersection", base_annotations=list(
        'Intersection size'=intersection_size(
            mapping=aes(fill='bars_color'), text=list( vjust=-0.1, 
                                                          hjust=-0.1, angle=45), text_colors=c(
                on_background='black', on_bar='black')
        ) + scale_fill_manual(values=c('bars_color'='red'), guide='none')
    ),
    width_ratio=0.1)
                    
```

VENN DIAGRAMS FOR THE MAJOR CANCER TYPES
```{r}
BREAST_pathways <- union(TNBC_gp_ORA$term_name, HER2_gp_ORA$term_name)
LUNG_pathways <- union(KRAS_gp_ORA$term_name, EGFR_gp_ORA$term_name)
# Combine SKINKSgene_set, GIKSgene_set, and UVEALgene_set using Reduce and union
MELANOMA_pathways <- Reduce(union, list(SKINKS_gp_ORA$term_name, UVEAL_gp_ORA$term_name, GIKS_gp_ORA$term_name))

vennpathway_list <- list(
  BREAST = BREAST_pathways,
  SKIN_CANCERS = MELANOMA_pathways,
  LUNG = LUNG_pathways,
  LEUKEMIA = LEUK_gp_ORA$term_name
)
# Function to plot Venn diagram
plot_venn <- function(gene_sets, title) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    col = "transparent",
    fill = c("#1B578C", "#45B3BF", "#F28705", "#F24C3D"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05, 0.1, 0.1),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}

# Plot Venn diagram for all differentially expressed genes
plot_venn(vennpathway_list, "VD")

#Save the plot
png(file = "Allcancerspathways_Venn_Diagram.png")
plot_venn(vennpathway_list, "VD")
dev.off()
```

COMPARISON OF MELANOMA PATHWAYS
```{r}
melanomapathway_list <- list(SKINKS = SKINKS_gp_ORA$term_name,
                      GIKS = GIKS_gp_ORA$term_name,
                      UVEAL = UVEAL_gp_ORA$term_name)

# Function to plot Venn diagram
plot_venn <- function(gene_sets, title) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    col = "transparent",
    fill = c("#50a901", "#117DF0", "#fd51a5"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.1, 0.1, 0.1), # Increase the distance to move the labels further out
    cat.pos = c(-27, 27, 135), # Adjust positions to ensure labels are outside
    main = title
  )
  grid.draw(venn.plot)
}

# Plot Venn diagram for all differentially expressed genes
plot_venn(melanomapathway_list, "Melanoma Enriched Pathways: Venn Diagram")
#Save the plot
png(file = "Melanomapathways_Venn_Diagram.png")
plot_venn(melanomapathway_list, "Melanoma Enriched Pathways: Venn Diagram")
dev.off()
```

COMPARISON OF PATHWAYS IN BREAST CANCERS
```{r}
breastpathway_list <- list(TNBC = TNBC_gp_ORA$term_name,
                      HER2 = HER2_gp_ORA$term_name)

# Function to plot Venn diagram with specified size
plot_venn <- function(gene_sets, title, height, width) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    height = 2000,  # Specify height
    width = 2000,    # Specify width
    col = "transparent",
    fill = c("purple", "blue"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}


# Plot Venn diagram for all differentially expressed genes
plot_venn(breastpathway_list, "Breast_Cancers Enriched Pathways Venn Diagram")
#Save the plot
png(file = "Breastpathways_Venn_Diagram.png")
plot_venn(breastpathway_list, "Breast_Cancers Enriched Pathways Venn Diagram")
dev.off()

```

FOR THE LUNG CANCERS

```{r}
lungpathway_list <- list(KRAS = KRAS_gp_ORA$term_name,
                      EGFR_MET_Mutated = EGFR_gp_ORA$term_name)

# Function to plot Venn diagram with specified size
plot_venn <- function(gene_sets, title, height, width) {
  grid.newpage() # Clear any previous plots
  venn.plot <- venn.diagram(
    x = gene_sets,
    category.names = names(gene_sets),
    filename = NULL,
    output = TRUE,
    height = 2000,  # Specify height
    width = 2000,    # Specify width
    col = "transparent",
    fill = c("darkblue", "lightblue"),
    alpha = 0.50,
    label.col = "black",
    cex = 1.5,
    fontfamily = "serif",
    fontface = "bold",
    cat.default.pos = "outer",
    cat.col = "black",
    cat.cex = 1.5,
    cat.fontfamily = "serif",
    cat.fontface = "bold",
    cat.dist = c(0.05, 0.05),
    cat.pos = 0,
    main = title
  )
  grid.draw(venn.plot)
}


# Plot Venn diagram for all differentially expressed genes
plot_venn(lungpathway_list, "Lung_CancersEnriched Pathways: Venn Diagram")

#Save the plot
png(file = "Lungpathways_Venn_Diagram.png")
plot_venn(lungpathway_list, "Lung_CancersEnriched Pathways: Venn Diagram")
dev.off()
```
TOP TEN DEGs
```{r}
library(openxlsx)
TNBCordered <- degs_TNBC[order(degs_TNBC$padj),]
tenTNBC <- head(TNBCordered, 10)
tenTNBC

write.xlsx(tenTNBC,"tenTNBC.xlsx",sheetName = "Sheet1",colNames = TRUE,showNA=FALSE)
```

```{r}
# Define a function to process DEGs and save top 10 upregulated and downregulated to an Excel file
process_and_save_top10 <- function(degs_df, cancer_type) {
  # Separate upregulated and downregulated genes
  upregulated_df <- degs_df[degs_df$regulation == "Upregulated",]
  downregulated_df <- degs_df[degs_df$regulation == "Downregulated",]
  
  # Order the dataframes by padj
  ordered_upregulated <- upregulated_df[order(upregulated_df$padj),]
  ordered_downregulated <- downregulated_df[order(downregulated_df$padj),]
  
  # Extract the top 10 DEGs
  top10_upregulated <- head(ordered_upregulated, 10)
  top10_downregulated <- head(ordered_downregulated, 10)
  
  # Create the file name
  file_name <- paste0("top10_", cancer_type, ".xlsx")
  
  # Write to Excel with separate sheets for upregulated and downregulated genes
  write.xlsx(list(Upregulated = top10_upregulated, Downregulated = top10_downregulated), 
             file = file_name, 
             colNames = TRUE, 
             showNA = FALSE)
  
  # Return the top 10 DEGs for verification
  return(list(Upregulated = top10_upregulated, Downregulated = top10_downregulated))
}
```

```{r}
# Apply the function to all DEGs dataframes
top10_TNBC <- process_and_save_top10(degs_TNBC, "TNBC")
top10_HER2 <- process_and_save_top10(degs_HER2, "HER2")
top10_KRAS <- process_and_save_top10(degs_KRAS, "KRAS")
top10_EGFR <- process_and_save_top10(degs_EGFR, "EGFR")
top10_SkinKS <- process_and_save_top10(degs_SkinKS, "SkinKS")
top10_GIKS <- process_and_save_top10(degs_GIKS, "GIKS")
top10_UVEAL <- process_and_save_top10(degs_UVEAL, "UVEAL")
top10_LEUK <- process_and_save_top10(degs_LEUK, "LEUK")
```

```{r}
# modify the g:Profiler data frame
TNBC_gp_mod = ORA_gp_TNBC$result[,c("query", "source", "term_id",
                                "term_name", "p_value", "query_size", 
                                "intersection_size", "term_size", 
                                "effective_domain_size", "intersection_size")]
TNBC_gp_mod$GeneRatio = paste0(TNBC_gp_mod$intersection_size,  "/", TNBC_gp_mod$query_size)
TNBC_gp_mod$BgRatio = paste0(TNBC_gp_mod$term_size, "/", TNBC_gp_mod$effective_domain_size)
names(TNBC_gp_mod) = c("Cluster", "Category", "ID", "Description", "p.adjust", 
                    "query_size", "Count", "term_size", "effective_domain_size", 
                    "geneID", "GeneRatio", "BgRatio")
TNBC_gp_mod$geneID = gsub(",", "/", TNBC_gp_mod$geneID)
row.names(TNBC_gp_mod) = TNBC_gp_mod$ID

# define as compareClusterResult object
TNBC_gp_mod_cluster = new("compareClusterResult", compareClusterResult = TNBC_gp_mod)

# define as enrichResult object
TNBC_gp_mod_enrich  = new("enrichResult", result = TNBC_gp_mod)

my_plot <- enrichplot::dotplot(TNBC_gp_mod_cluster)
ggsave(filename = "TNBC_dotplot.png", plot = my_plot, width = 8, height = 6, dpi = 300)

barplot(TNBC_gp_mod_enrich, showCategory = 30, font.size = 16) + 
  ggplot2::facet_grid(~Cluster) +
  ggplot2::ylab("Intersection size")

```

```{r}
HER2_gp_mod = ORA_gp_HER2$result[,c("query", "source", "term_id",
                                "term_name", "p_value", "query_size", 
                                "intersection_size", "term_size", 
                                "effective_domain_size", "intersection_size")]
HER2_gp_mod$GeneRatio = paste0(HER2_gp_mod$intersection_size,  "/", HER2_gp_mod$query_size)
HER2_gp_mod$BgRatio = paste0(HER2_gp_mod$term_size, "/", HER2_gp_mod$effective_domain_size)
names(HER2_gp_mod) = c("Cluster", "Category", "ID", "Description", "p.adjust", 
                    "query_size", "Count", "term_size", "effective_domain_size", 
                    "geneID", "GeneRatio", "BgRatio")
HER2_gp_mod$geneID = gsub(",", "/", HER2_gp_mod$geneID)
HER2_gp_mod <- HER2_gp_mod[!duplicated(HER2_gp_mod$ID), ]
row.names(HER2_gp_mod) = HER2_gp_mod$ID

# define as compareClusterResult object
HER2_gp_mod_cluster = new("compareClusterResult", compareClusterResult = HER2_gp_mod)

# define as enrichResult object
HER2_gp_mod_enrich  = new("enrichResult", result = HER2_gp_mod)

HER2my_plot <- enrichplot::dotplot(HER2_gp_mod_cluster)
ggsave(filename = "HER2_dotplot.png", plot = HER2my_plot, width = 8, height = 6, dpi = 300)

barplot(HER2_gp_mod_enrich, showCategory = 30, font.size = 16) + 
  ggplot2::facet_grid(~Cluster) +
  ggplot2::ylab("Intersection size")
```
```{r}
TNBC_downregulated_df <- res_gp_TNBC %>% 
  filter(query == "downregulated") %>%     # Filter for downregulated terms
  arrange(source, p_value)
table(TNBC_downregulated_df$source)
```
```{r}
TNBC_upregulated_df <- res_gp_TNBC %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(TNBC_upregulated_df$source)
```
```{r}
HER2_downregulated_df <- res_gp_HER2 %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(HER2_downregulated_df$source)
```
```{r}
HER2_upregulated_df <- res_gp_HER2 %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(HER2_upregulated_df$source)
```
```{r}
KRAS_downregulated_df <- res_gp_KRAS %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(KRAS_downregulated_df$source)
```
```{r}
KRAS_upregulated_df <- res_gp_KRAS %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(KRAS_upregulated_df$source)
```
```{r}
EGFR_downregulated_df <- res_gp_EGFR %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(EGFR_downregulated_df$source)
```

```{r}
EGFR_upregulated_df <- res_gp_EGFR %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(EGFR_upregulated_df$source)
```
```{r}
SKINKS_downregulated_df <- res_gp_SKINKS %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(SKINKS_downregulated_df$source)
```
```{r}
SKINKS_upregulated_df <- res_gp_SKINKS %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(SKINKS_upregulated_df$source)
```
```{r}
GIKS_downregulated_df <- res_gp_GIKS %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(GIKS_downregulated_df$source)
```

```{r}
GIKS_upregulated_df <- res_gp_GIKS %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(GIKS_upregulated_df$source)
```

```{r}
UVEAL_downregulated_df <- res_gp_UVEAL %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(UVEAL_downregulated_df$source)
```

```{r}
UVEAL_upregulated_df <- res_gp_UVEAL %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(UVEAL_upregulated_df$source)
```
```{r}
LEUK_downregulated_df <- res_gp_LEUK %>% 
  filter(query == "downregulated") %>%     
  arrange(source, p_value)
table(LEUK_downregulated_df$source)
```

```{r}
LEUK_upregulated_df <- res_gp_LEUK %>% 
  filter(query == "upregulated") %>%     
  arrange(source, p_value)
table(LEUK_upregulated_df$source)
```
### Obtain the HTS count data from each file generated with STR HTS count 
#   and export it as a common table for all files in the same folder. Besides it adds
#  a column with the corresponding gene symbols. All data are sorted by the gene ens.ID and
# it keeps only genes in standard chromosomes common to all samples (indepndently of their level of expression)
###
install.packages(c("rstudioapi", "dplyr", "DESeq2", "ggplot2", "pheatmap", "VennDiagram", "msigdbr", "clusterProfiler", 
                   "enrichplot", "org.Hs.eg.db", "openxlsx", "treemapify", "ggrepel", "treemap", "tibble"))
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("AnnotationHub")
BiocManager::install("ensembldb")
BiocManager::install("EnhancedVolcano")
BiocManager::install("apeglm")
BiocManager::install("rrvgo")
BiocManager::install("tidyr")
BiocManager::install(c("clusterProfiler", "GOSemSim","AnnotationDbi", "org.Hs.eg.db"), update = TRUE, ask = FALSE)

### Load required libraries
library(rstudioapi)
library(AnnotationHub)
library(ensembldb)
library(dplyr)
library(DESeq2)
library(ggplot2)
library(EnhancedVolcano)   # for volcano plots
library(pheatmap)
library(apeglm)
library(VennDiagram)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(openxlsx)
library(treemapify)
library(ggrepel)
library(treemap)
library(rrvgo)
library(tibble)
library(readxl)
library(tidyr)
library(GOSemSim)
library(AnnotationDbi)
#NUEVA ANOTACION P14 DESCARGADA DE ALL. https://www.gencodegenes.org/human/?utm_source=chatgpt.com
# ----------------------------
# I. PREPARATION
# ----------------------------

## set the folder were the script is located as working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path) )

# Load GTF annotations and gene names
gtf_file <- "gencode.v49.annotation.gtf/gencode.v49.annotation.p14.all.gtf"
gtf <- rtracklayer::import(gtf_file)
gtf_genes <- gtf[gtf$type == "gene"]
genes_table <- as.data.frame(gtf_genes)# 3️⃣ Convert to data frame
genes_table <- genes_table[!duplicated(genes_table$gene_id), ]# Remove duplicates
standard_chr <- c(paste0("chr", 1:22), "chrX", "chrY")
genes_table <- genes_table[genes_table$seqnames %in% standard_chr, ]# 4️⃣ Keep only standard chromosomes
genes_table <- genes_table %>%# 5️⃣ Extract gene_id and gene_name from GTF attributes
  transmute(
    gene_id = gene_id,                    # GTF gene_id column
    gene_name = ifelse(is.na(gene_name) | gene_name == "", gene_id, gene_name)
  ) %>%
  arrange(gene_id)
genes_table$gene_id <- sub("\\..*$", "", genes_table$gene_id) # remove everything after the dot



## import file manually (counts folder) from pre-done excel
counts_file <- read_excel("counts.xlsx", col_types = c("text", 
                                                       "text", "numeric", "numeric", "numeric", "numeric", 
                                                       "numeric", "numeric", "numeric", "numeric", "numeric", 
                                                       "numeric", "numeric", "numeric", "numeric", "numeric", 
                                                       "numeric", "numeric", "numeric", "numeric", "numeric", 
                                                       "numeric", "numeric", "numeric", "numeric", "numeric"))
counts_file$gene_name <- gsub("'", "", counts_file$gene_name)
nrow(counts_file)
colSums(is.na(counts_file)) # to know how many NA there are and if they are the same in all samples
counts_file <- counts_file[complete.cases(counts_file[, 2:26]), ]
nrow(counts_file)
counts_file <- counts_file %>% distinct(gene_id, .keep_all = TRUE) # remove duplicate gene_id rows
nrow(counts_file)

HTS_table<-counts_file
write.table(HTS_table, file="HTStable.txt",  sep="\t", row.names=F, col.names=TRUE, quote=F) #export HTS_table as txt

counts=as.data.frame(HTS_table[,3:length(colnames(HTS_table))])
counts <- as.data.frame(round(counts))
rownames(counts)=HTS_table$gene_id

#-------------------------------------------------------------
# II. PERFORM DIFFERENTIAL GENE EXPRESSION ANALYSIS
#-------------------------------------------------------------
# ----------------------------
# 1. Prepare a metada table with information of sample conditions and replicates
# ----------------------------
# NOT USED: col_data=data.frame(condition=c(rep("EX14", 3), rep("EX5", 3), rep("WT", 3)), replicate=rep(1:3, times = 3), batch=rep(c("batch1","batch2","batch3"), times=3))
#NOT USED rownames(col_data)=file_names
#NOT USED: col_data$condition <- factor(col_data$condition, levels = c("WT","EX14","EX5"))  # you can choose the reference levelcol_data <- read_excel("batch.table.xlsx", range = "A1:D25")
col_data<-read_excel("batch.table.xlsx", range = "A1:D25")
col_data <- column_to_rownames(col_data, var = "files")
col_data$batch <- factor(col_data$batch)
print(col_data)

#Hago que la matrix de counts coincida en orden con la metadata
counts <- counts[, match(rownames(col_data), colnames(counts))]
# Verificar que ahora coincidan en orden y mismo nombre. Debe devolver TRUE.
all(colnames(counts) == rownames(col_data))
#export counts table
write.table(counts, file="counts.txt",  sep="\t", row.names=T, col.names=TRUE, quote=F) #export counts as txt

# -----------------------------
# 2. Run DESeq2
# -----------------------------
#CON BATCH CORRECTION.dds <- DESeqDataSetFromMatrix(countData = counts, colData = col_data, design = ~ batch + condition)
dds <- DESeqDataSetFromMatrix(countData = counts, colData = col_data, design = ~ condition)
# Prefilter (optional, recommended) # this  filters out genes with no (or very low) expression across all conditions
keep <- rowSums(counts(dds)) >= 10
dds2 <- dds[keep, ]
dds2 <- DESeq(dds2)   # runs estimation, dispersion, Wald tests

# perform omnibus test (LRT) for any condition effect controlling for batch
#ddsLRT <- DESeq(dds, test="LRT", reduced = ~ batch)
#resLRT <- results(ddsLRT)
#write.csv(as.data.frame(resLRT), "res_condition_LRT_vs_batch.csv")
#head(resLRT[order(resLRT$padj), ])

## this tells which genes are impacted by your experimental condition
## after "deducting" the batch effect. If you have multiple

#print(paste0(sum(resLRT$padj < 0.05, na.rm = TRUE)," genes are diffetially expressed due to experimental condition"))

#plotMA(resLRT, alpha = 0.05)

# -----------------------------
# 3. PCA plot
# -----------------------------

# Transform counts
rld <- vst(dds2, blind = TRUE) #variance stabilizing transformation (VST)
# Extract PCA data
pcaData <- plotPCA(rld, intgroup = c("condition"), returnData = TRUE)
pcaData$replicate <- col_data$replicate[match(rownames(pcaData), rownames(col_data))]
# Variance explained
percentVar <- round(100 * attr(pcaData, "percentVar"))
# PCA plot with color = condition, shape = replicate
PCA=ggplot(pcaData, aes(PC1, PC2, color = condition, shape=factor(replicate))) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw()

pdf("PCA_plot_expansion phase.pdf", , width = 7, height = 7)
PCA
dev.off()
PCA
# ---------------------------------------------------------------------------
# PAULA EXTRA. RE-PLOT PCA
# ---------------------------------------------------------------------------

pcaData$condition <- factor(
  pcaData$condition,
  levels = c("FIPS", "SLI", "DEL1","DEL2", "DEL3", "DUP1", "DUP2", "DUP3"))
my_colors <- c(
  "turquoise4","#48D1CC","tomato4","#e31a1c", "#fb9a99", "#ff7f00", "#fdd0a2","#eedc83")
PCA1 <- ggplot(pcaData, aes(PC1, PC2, color = condition)) +
  geom_point(size = 5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  scale_color_manual(values = my_colors) +  theme_bw()+
  theme(
    panel.grid.major = element_blank())
PCA1
ggsave("pca.pdf", plot = PCA1, width = 4.67, height = 3.5)

pcaData$condition <- factor(
  pcaData$condition,
  levels = c("FIPS", "SLI", "DEL1","DEL2", "DEL3", "DUP1", "DUP2", "DUP3"))
my_colors <- c(
  "lightgray","#9AA2A3","tomato4","#e31a1c", "#fb9a99", "turquoise4","#48D1CC","#A1D5D2")
PCA1 <- ggplot(pcaData, aes(PC1, PC2, color = condition)) +
  geom_point(size = 5) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  scale_color_manual(values = my_colors) +  theme_bw()+
  theme(
    panel.grid.major = element_blank())
PCA1
ggsave("pca.pdf", plot = PCA1, width = 4.67, height = 3.5)
# ---------------------------------------------------------------------------
# SAMPLE DISTANCES HEATMAP
# ---------------------------------------------------------------------------
sampleDists <- dist(t(assay(rld))) # computes Euclidean distances between samples.
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- colnames(rld)
colnames(sampleDistMatrix) <- colnames(rld)

#Mismo heatmap pero con las muestras ordenadas. By Paula
HM=pheatmap(sampleDistMatrix,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         main = "Sample-to-sample distances")
pdf("Heatmap_sample correlation_expansion phase1.pdf", , width = 4, height = 4)
HM
dev.off()
HM


# ------------------------------------------------------------------------------------
# 5. NOOOOOOOOOOOOO. Perform pair-wise differential expression contrasts. USO LA DE LA SEGUNDA PARTE. #2!!!!
# -------------------------------------------------------------------------------------

# 1️⃣ All comparisons vs original reference (WT)
resultsWALD_vs_ctrl <- list()
#--------------------------------------------------
dds2$condition <- relevel(dds2$condition, ref = "FIPS")
# 2️⃣ Ejecutar DESeq de nuevo
dds2 <- DESeq(dds2)
# 3️⃣ Verificar los coeficientes disponibles
resultsNames(dds2)
#----------------------------------
conds <- levels(dds2$condition)
control <- "FIPS"  ## set the name of tour control condition so that it coincides with he name of the col_data$condition column
treatments <- setdiff(conds, control)

for (treat in treatments) {
  name <- paste0(treat, "_vs_", control)
  message("Processing: ", name)
  
  coef_name <- paste0("condition_", treat, "_vs_", control)
  res <- lfcShrink(dds2, coef = coef_name, type = "apeglm")
  
  df_res <- as.data.frame(res)
  df_res <- df_res[order(rownames(df_res)), ]
  # match gene names
  df_res$gene_name <- genes_table$gene_name[match(rownames(df_res), genes_table$gene_id)]
  # replace missing gene names with gene_id
  df_res$gene_name[is.na(df_res$gene_name)] <- rownames(df_res)[is.na(df_res$gene_name)]
  # order by adjusted p-value and log2FC
  df_res <- df_res[order(df_res$padj, df_res$log2FoldChange), ]

  out_file <- paste0("res_", name, "_batchControlled.xlsx")
  write.xlsx(df_res, file = out_file, rowNames = TRUE)
  
  resultsWALD_vs_ctrl[[name]] <- df_res
}

#----------------------------------BY PAULA.GRAFICO DE Nº DE GENES DIFERENCIALMENTE EXPRESADOS--------------
#-----------------------------------------------------------------------------------------------------------
DE_counts <- lapply(names(resultsWALD_vs_ctrl), function(name) {
  df <- resultsWALD_vs_ctrl[[name]]
  n_up <- sum(df$padj < 0.01 & df$log2FoldChange >= 1, na.rm = TRUE)   # genes up
  n_down <- sum(df$padj < 0.01 & df$log2FoldChange <= -1, na.rm = TRUE) # genes down
  data.frame(comparison = name,
             up = n_up,
             down = n_down,
             total = n_up + n_down)
}) %>% bind_rows()
DE_counts
DE_long <- DE_counts %>%
  select(comparison, up, down) %>%
  pivot_longer(cols = c("up","down"), names_to = "direction", values_to = "n_genes")
# Gráfico
ggplot(DE_long, aes(x = comparison, y = n_genes, fill = direction)) +
  geom_bar(stat = "identity") +
  theme_bw() +
  labs(title = "Número de genes diferencialmente expresados por comparación",
       x = "Comparación",
       y = "Número de genes") +
  scale_fill_manual(values = c("up" = "red", "down" = "blue")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#---------------------------------------------------------------------------------------------------
#---------------------------------------------------------------------------------------------------
#--------------------PAULA: COMBINAR SLI+FIPS-------------------------------------------------------------
dds3<-dds2
dds3$condition <- as.character(dds3$condition)  # convert factor to character
dds3$condition[dds3$condition %in% c("FIPS", "SLI")] <- "Controls"
dds3$condition <- factor(dds3$condition)

#------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------

# 2️⃣ All comparisons vs a chosen reference (excluding WT)
new_reference <- "Controls" ## set the name of the new sample you want to use as reference so that it coincides with what is in the col_data$condition column

dds_newRef <- dds3
dds_newRef$condition <- relevel(dds_newRef$condition, ref = new_reference)
# Recompute DESeq model for new reference
dds_newRef <- DESeq(dds_newRef)

# Compare all other experimental conditions (excluding WT and new reference)
conds <- levels(dds_newRef$condition)
other_conditions <- setdiff(conds, new_reference)

list_name <- paste0("DGE")
assign(list_name, list())  # empty list

for (treat in other_conditions) {
  name <- paste0(treat, "_vs_", new_reference)
  message("Processing: ", name)
  
  coef_name <- paste0("condition_", treat, "_vs_", new_reference)
  res <- lfcShrink(dds_newRef, coef = coef_name, type = "apeglm")
  
  df_res <- as.data.frame(res)
  df_res <- df_res[order(rownames(df_res)), ]
  # match gene names
  df_res$gene_name <- genes_table$gene_name[match(rownames(df_res), genes_table$gene_id)]
  # replace missing gene names with gene_id
  df_res$gene_name[is.na(df_res$gene_name)] <- rownames(df_res)[is.na(df_res$gene_name)]
  # order by adjusted p-value and log2FC
  df_res <- df_res[order(df_res$padj, df_res$log2FoldChange), ]
  
  out_file <- paste0("DGE_", name, ".xlsx")
  write.xlsx(df_res, file = out_file, rowNames = TRUE)
  
  # Store in dynamically named list
  tmp_list <- get(list_name)
  tmp_list[[name]] <- df_res
  assign(list_name, tmp_list)
}

# Combine all of them into a single list
resultsDGE <- do.call(c, mget("DGE"))

#----------------------------------BY PAULA.GRAFICO DE Nº DE GENES DIFERENCIALMENTE EXPRESADOS--------------
#-----------------------------------------------------------------------------------------------------------
DE_counts1 <- lapply(names(resultsDGE), function(name) {
  df <- resultsDGE[[name]]
  n_up   <- sum(df$padj < 0.01 & df$log2FoldChange >= 1, na.rm = TRUE)
  n_down <- sum(df$padj < 0.01 & df$log2FoldChange <= -1, na.rm = TRUE)
  data.frame(
    comparison = name,
    up = n_up,
    down = n_down,
    total = n_up + n_down
  )
}) %>% bind_rows()

# Ver resultado. Grafico. 
DE_counts1
DE_counts1$comparison <- gsub("DGE\\.", "", DE_counts1$comparison)
DE_counts1
DE_counts2<-rbind(DE_counts[7,],DE_counts1)
DE_long <- DE_counts2 %>%
  select(comparison, up, down) %>%
  pivot_longer(cols = c("up", "down"), names_to = "direction", values_to = "n_genes")

p<-ggplot(DE_long, aes(x = comparison, y = n_genes, fill = direction)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = c("up" = "#fb9a99", "down" = "turquoise4")) +
  theme_bw(base_size = 14) +
  scale_x_discrete(labels = c("Del1", "Del2", "Del3","Dup1", "Dup2", "Dup3", "Controls"))+
  labs(
    title = "Number of DEG",
    fill = "Direction"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5),
    legend.title = element_blank()
  )+ labs(x = NULL, y = NULL)

ggsave("DEG-plot.pdf", plot = p, width = 4, height = 3)
print(p)  # necesario para dibujar el ggplot dentro del dispositivo gráfico
dev.off()  # cierra el archivo y lo guarda
p
# ----------------------------------------------------------
# PAULA 1Q21 DEG BY FOLD CHANGE
# -----------------------------------------------------------
genes_of_interest <- c("NBPF10","NOTCH2NLA", "NUDT4B","PDE4DIP",
                       "NBPF9","NOTCH2NLB","NBPF14","PPIAL4G",
                       "NBPF11","GPR89B","GJA8","GJA5","ACP6",
                       "BCL9", "CHD1L","FMO5",
                       "PRKAB2","NBPF12","PPIAL4H","NOTCH2NLC", 
                       "NBPF19")
# Subset each dataframe in the list for your genes
subset_list <- lapply(resultsDGE, function(df) {
  df %>% filter(gene_name %in% genes_of_interest) %>%
    select(gene_name, log2FoldChange,padj)
})
# Add sample names (assuming resultsDGE is a named list)
subset_combined <- bind_rows(
  lapply(names(subset_list), function(name) {
    df <- subset_list[[name]]
    df$sample <- name
    df
  })
)

library(RColorBrewer)
# Colors following your pattern:
gene_colors <- c(
  rep("#66a61e", 3),       # first 3 genes
  rep("#63c5da", 3),       # next 3
  rep("#fb9a99", 3),          # next 3
  rep("#710193", 3),             # next 3
  rep("gray", 3),
  rep("#fff44f",3),
  rep("#ff7f00", 3)
)
gene_shapes <- rep(c(16,17,15), 6)
subset_combined$gene_name <- factor(subset_combined$gene_name,
                                    levels = genes_of_interest)
plot<-ggplot(subset_combined, aes(x = sample, y = log2FoldChange)) +
  geom_boxplot(outlier.shape = NA, fill = "lightgrey", alpha = 0.5) +
  geom_jitter(aes(color = gene_name, shape = gene_name), width = 0.2, size = 4) +
  scale_color_manual(values = gene_colors) +
  scale_shape_manual(values = gene_shapes) +
  scale_x_discrete(labels = c("Del1", "Del2", "Del3","Dup1", "Dup2", "Dup3")) +
  theme_bw() +
  labs(color = "Genes", shape = "Genes") +
  labs(x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
)
ggsave("genes1q21DGE.pdf", plot = plot, width = 8, height = 6)

#To see if a gene is present in the list
sapply(resultsDGE, function(df) {
  "NOTCH2NLC" %in% df$gene_name})
# ---------------------------------------------------------------------------------------------------
# PAULA 1Q21 PLOT BY TPM
# --------------------------------------------------------------------------------------------------
gene_lengths <- gtf_genes %>%
  as.data.frame() %>%
  dplyr::select(gene_id, width) %>%
  distinct(gene_id, .keep_all = TRUE)

gene_lengths$gene_id <- sub("\\..*$", "", gene_lengths$gene_id)  # remove version
rownames(gene_lengths) <- gene_lengths$gene_id

# Make sure counts and gene lengths match
counts <- counts[rownames(counts) %in% gene_lengths$gene_id, ]
gene_lengths <- gene_lengths[rownames(counts), , drop = FALSE]

# ----------------------------
# Compute TPM
# ----------------------------
# TPM = (read counts / gene length in kb) / sum(counts/gene_length_kb) * 1e6
gene_length_kb <- gene_lengths$width / 1000
rpk <- counts / gene_length_kb
tpm <- sweep(rpk, 2, colSums(rpk), FUN = "/") * 1e6

# ----------------------------
# Subset for genes of interest
# ----------------------------
# Map gene names to gene_ids
gene_ids_of_interest <- genes_table$gene_id[genes_table$gene_name %in% genes_of_interest]

# Subset TPM by gene_id
tpm_subset <- tpm[rownames(tpm) %in% gene_ids_of_interest, ]

# Add gene_name column for plotting
tpm_subset$gene_name <- genes_table$gene_name[match(rownames(tpm_subset), genes_table$gene_id)]

# Convert to long format
tpm_long <- tpm_subset %>%
  pivot_longer(
    cols = -gene_name,
    names_to = "sample",
    values_to = "TPM"
  ) %>%
  mutate(log2TPM = log2(TPM + 1))

# ----------------------------
# Add condition info
# ----------------------------
tpm_long$condition <- col_data$condition[match(tpm_long$sample, rownames(col_data))]
condition_levels <- c("FIPS", "SLI", setdiff(unique(tpm_long$condition), c("FIPS","SLI")))
tpm_long$condition <- factor(tpm_long$condition, levels = condition_levels)

# ----------------------------
# Plot
# ----------------------------
gene_colors <- c(
  rep("#66a61e", 3), rep("lightblue", 3), rep("#fb9a99", 3),
  rep("#7570b3", 3), rep("gray", 3), rep("#eedc83", 3), rep("#ff7f00", 3)
)
gene_shapes <- rep(c(16,17,15), length.out = length(genes_of_interest))

tpm_long$gene_name <- factor(tpm_long$gene_name, levels = genes_of_interest)
output_folder <- "tpmlog1q21"
if (!dir.exists(output_folder)) {
  dir.create(output_folder)
}

for (gene in levels(tpm_long$gene_name)) {
  
  gene_data <- tpm_long[tpm_long$gene_name == gene, ]
  
  p <- ggplot(gene_data, aes(x = condition, y = log2TPM)) +
    geom_boxplot(outlier.shape = NA, fill = "lightgrey", alpha = 0.5) +
    geom_jitter(aes(color = condition), width = 0.2, size = 2) +
    theme_bw() +
    labs(title = gene, x = NULL, y = "log2(TPM + 1)") +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
      plot.title = element_text(hjust = 0.5, size = 14),
      legend.position = "none"
    ) +
    scale_color_brewer(palette = "Set2")
  
  pdf_filename <- file.path(output_folder, paste0("log2TPM_", gene, ".pdf"))
  pdf(pdf_filename, width = 3, height = 2.5)
  print(p)
  dev.off()
}
#-----------------------------------------------------------------------------------
#IN DOTPLOT ANTERIOR POSTERIOR GENES
#---------------------------------------------------------------------------------
genes_of_interest2 <- c(
  "SIX3","OTX2","OTX1","LHX5","LHX3","HESX1","FEZF1","EMX2","WIF1",
  "PAX8","PAX7","PAX2","FGF17","EN1","MAFB","HOXA2","EGR2","CRABP1",
  "ARID5B","HOXC8","HOXB9","HOXA7","HOXA6","HOXA5","HOXA4","HOXA3","HOXA1"
)

# ----------------------------
# Subset TPM
# ----------------------------
gene_ids_of_interest2 <- genes_table$gene_id[genes_table$gene_name %in% genes_of_interest2]
tpm_subset2 <- tpm[rownames(tpm) %in% gene_ids_of_interest2, ]
tpm_subset2$gene_name <- genes_table$gene_name[match(rownames(tpm_subset2), genes_table$gene_id)]

# Convert to long format
tpm_long2 <- tpm_subset2 %>%
  pivot_longer(
    cols = -gene_name,
    names_to = "sample",
    values_to = "TPM"
  ) %>%
  mutate(log2TPM = log2(TPM + 1))

# Add condition info
tpm_long2$condition <- col_data$condition[match(tpm_long2$sample, rownames(col_data))]

# ----------------------------
# Reorder conditions and genes
# ----------------------------
# FIPS and SLI first
condition_levels <- c("FIPS", "SLI", setdiff(unique(tpm_long2$condition), c("FIPS","SLI")))
tpm_long2$condition <- factor(tpm_long2$condition, levels = condition_levels)

# Gene order as provided, top-down
tpm_long2$gene_name <- factor(tpm_long2$gene_name, levels = rev(genes_of_interest2))

# ----------------------------
# Dot plot
# ----------------------------
library(viridis)

p_dot2 <- ggplot(tpm_long2, aes(x = condition, y = gene_name)) +
  geom_point(aes(size = log2TPM, color = log2TPM)) +
  scale_size_continuous(range = c(3, 10)) +
  scale_color_viridis(option = "C", direction = -1) +
  theme_bw(base_size = 14) +
  labs(
    x = NULL,
    y = "Gene",
    size = "log2(TPM + 1)",
    color = "log2(TPM + 1)"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

# ----------------------------
# Save plot
# ----------------------------
pdf("tpmlog1q21/tpm_dotplot_genes2.pdf", width = 12, height = 8)
print(p_dot2)
dev.off()
#-----------------------------------------------------------------------------------
#SAME IN HEATMAP
#---------------------------------------------------------------------------------
# Map gene names to gene IDs
gene_ids_of_interest2 <- genes_table$gene_id[match(genes_of_interest2, genes_table$gene_name)]

# Subset TPM
tpm_subset2 <- tpm[rownames(tpm) %in% gene_ids_of_interest2, ]
tpm_subset2$gene_name <- genes_table$gene_name[match(rownames(tpm_subset2), genes_table$gene_id)]

# Make sure rows follow the desired order
tpm_subset2 <- tpm_subset2 %>%
  arrange(factor(gene_name, levels = genes_of_interest2))

# Create a matrix for pheatmap (genes x samples)
heatmat <- tpm_subset2 %>%
  select(-gene_name) %>%
  as.matrix()
rownames(heatmat) <- tpm_subset2$gene_name

# Log2 transform
heatmat_log2 <- log2(heatmat + 1)

# Optional: order samples (conditions) with FIPS and SLI first
sample_order <- rownames(col_data)
heatmat_log2 <- heatmat_log2[, sample_order]

# ----------------------------
# Create folder if it doesn't exist
# ----------------------------
if(!dir.exists("tpmlog1q21")) dir.create("tpmlog1q21")

# ----------------------------
# Plot heatmap with viridis
# ----------------------------
pdf("tpmlog1q21/heatmap_second_gene_set_viridis.pdf", width = 10, height = 8)
pheatmap(
  heatmat_log2,
  cluster_rows = FALSE,   # keep gene order
  cluster_cols = FALSE,   # keep sample order
  scale = "none",
  color = viridis(100, option = "C"),
  fontsize_row = 10,
  fontsize_col = 10,
  main = "log2(TPM + 1) Heatmap - Developmental Genes"
)
dev.off()

# -----------------------------
# 8. OPTIONAL: VENN plots Comparison up/downregulated genes among ex14 and 15 -Venn plots
# -----------------------------
# Extract up- and down-regulated genes into a list
get_DE_genes_list <- function(res_list, log2FC_thr = 1, padj_thr = 0.01) {
  
  # Initialize the list to store results
  DE_lists <- list()
  # Loop through each element in the list
  for(name in names(res_list)) {
    
    res <- as.data.frame(res_list[[name]])
    
    # Ensure gene names exist
    if(!"gene_name" %in% colnames(res)) {
      stop(paste("No 'gene_name' column found in element:", name))
    }
    
    # Upregulated genes
    up_genes <- res$gene_name[res$log2FoldChange >= log2FC_thr & res$padj <= padj_thr]
    DE_lists[[paste0("upreg_", name)]] <- up_genes
    
    # Downregulated genes
    down_genes <- res$gene_name[res$log2FoldChange <= -log2FC_thr & res$padj <= padj_thr]
    DE_lists[[paste0("downreg_", name)]] <- down_genes
  }
  
  return(DE_lists)
}

DEG_list=get_DE_genes_list(resultsDGE)
DEG_list <- lapply(DEG_list, na.omit)
summary(DEG_list)

#output folder for Venn diagrams
if (!dir.exists("venn_diagrams")) {
  dir.create("venn_diagrams")
}
#Deletions
# Upregulated genes (log2FC >= 1 & padj <= 0.01)
venn.plot.up <- venn.diagram(
  x = list(
    Del1 = DEG_list$upreg_DGE.DEL1_vs_Controls,
    Del2 = DEG_list$upreg_DGE.DEL2_vs_Controls,
    Del3 = DEG_list$upreg_DGE.DEL3_vs_Controls
  ),
  filename = NULL,      # Do NOT save automatically
  fill = c("#48D1CC","#fbec5d", "#fb9a99"),
  alpha = 0.5,
  cat.cex = 2,
  cex = 2,
  main.cex = 2,
  main = "Upregulated Genes"
)

# Save to PDF explicitly
pdf("venn_diagrams/venn_plot_up_deletions.pdf", width = 7, height = 7)
grid.draw(venn.plot.up)
dev.off()

# Downregulated genes (log2FC <= -1 & padj <= 0.01)
venn.plot.down <- venn.diagram(
  x = list(
    Del1 = DEG_list$downreg_DGE.DEL1_vs_Controls,
    Del2 = DEG_list$downreg_DGE.DEL2_vs_Controls,
    Del3 = DEG_list$downreg_DGE.DEL3_vs_Controls
  ),
  filename = NULL,      # Do NOT save automatically
  fill = c("#48D1CC","#fbec5d", "#fb9a99"),
  alpha = 0.5,
  cat.cex = 2,
  cex = 2,
  main.cex = 2,
  main = "Downregulated Genes"
)
# Save to PDF explicitly
pdf("venn_diagrams/venn_plot_down_deletions.pdf", width = 7, height = 7)
grid.draw(venn.plot.down)
dev.off()

#Duplications
# Upregulated genes (log2FC >= 1 & padj <= 0.01)
venn.plot.up.dup <- venn.diagram(
  x = list(
    Dup1 = DEG_list$upreg_DGE.DUP1_vs_Controls,
    Dup2 = DEG_list$upreg_DGE.DUP2_vs_Controls,
    Dup3 = DEG_list$upreg_DGE.DUP3_vs_Controls
  ),
  filename = NULL,      # Do NOT save automatically
  fill = c("#48D1CC","#fbec5d", "#fb9a99"),
  alpha = 0.5,
  cat.cex = 2,
  cex = 2,
  main.cex = 2,
  main = "Upregulated Genes"
)

# Save to PDF explicitly
pdf("venn_diagrams/venn_plot_up_duplications.pdf", width = 7, height = 7)
grid.draw(venn.plot.up.dup)
dev.off()

# Downregulated genes (log2FC <= -1 & padj <= 0.01)
venn.plot.down.dup <- venn.diagram(
  x = list(
    Dup1 = DEG_list$downreg_DGE.DUP1_vs_Controls,
    Dup2 = DEG_list$downreg_DGE.DUP2_vs_Controls,
    Dup3 = DEG_list$downreg_DGE.DUP3_vs_Controls
  ),
  filename = NULL,      # Do NOT save automatically
  fill = c("#48D1CC","#fbec5d", "#fb9a99"),
  alpha = 0.5,
  cat.cex = 2,
  cex = 2,
  main.cex = 2,
  main = "Downregulated Genes"
)
# Save to PDF explicitly
pdf("venn_diagrams/venn_plot_down_duplications.pdf", width = 7, height = 7)
grid.draw(venn.plot.down.dup)
dev.off()


#OTHER VENNS
input_sets <- list(
  Del1down = DEG_list$downreg_DGE.DEL1_vs_Controls,
  Del2down = DEG_list$downreg_DGE.DEL2_vs_Controls,
  Del3down = DEG_list$downreg_DGE.DEL3_vs_Controls,
  Dup1up   = DEG_list$upreg_DGE.DUP1_vs_Controls
)

# Create Venn diagram object (no auto-save)
venn.plot <- venn.diagram(
  x = input_sets,
  filename = NULL,
  fill = c("#48D1CC", "#fbec5d", "#fb9a99", "#a6cee3"),
  alpha = 0.5,
  cat.cex = 1.5,
  cex = 1.5,
  main = "Del Downregulated + Dup1 Upregulated",
  main.cex = 2
)

# Save to PDF
pdf("venn_diagrams/venn_Del123down_Dup1up.pdf", width = 8, height = 8)
grid.draw(venn.plot)
dev.off()

input_sets <- list(
  Del1up   = DEG_list$upreg_DGE.DEL1_vs_Controls,
  Del2up   = DEG_list$upreg_DGE.DEL2_vs_Controls,
  Del3up   = DEG_list$upreg_DGE.DEL3_vs_Controls,
  Dup1down = DEG_list$downreg_DGE.DUP1_vs_Controls
)

# Create Venn diagram object
venn.plot <- venn.diagram(
  x = input_sets,
  filename = NULL,
  fill = c("#48D1CC", "#fbec5d", "#fb9a99", "#a6cee3"),
  alpha = 0.5,
  cat.cex = 1.5,
  cex = 1.5,
  main = "Del Upregulated + Dup1 Downregulated",
  main.cex = 2
)

# Save to PDF
pdf("venn_diagrams/venn_Del123up_Dup1down.pdf", width = 8, height = 8)
grid.draw(venn.plot)
dev.off()


# Extract common gene vectors Del1 down and Dup1 up
del1_down_genes <- DEG_list$downreg_DGE.DEL1_vs_Controls
dup1_up_genes   <- DEG_list$upreg_DGE.DUP1_vs_Controls
common_genes <- intersect(del1_down_genes, dup1_up_genes)# Find genes present in both sets
print(common_genes)# Show the result

#-----------------------------------------------------------------------------------------------------
#COMPARISON TO SINGLE CELL DATASET
#-----------------------------------------------------------------------------------------------------
Deletions_singleCell <- read_excel("comparison_single_cell/Deletions_singleCell.xlsx", 
                                        col_types = c("numeric", "numeric", "text", 
                                                                "text"))
Duplications_singleCell <- read_excel("comparison_single_cell/Duplications_singleCell.xlsx", 
                                   col_types = c("numeric", "numeric", "text", 
                                                 "text"))
#CREATE A LIST WITH ONE DATA FRAME PER CELL TYPE
celltype_list_del <- split(Deletions_singleCell, Deletions_singleCell$celltype)
celltype_list_dup <- split(Duplications_singleCell, Duplications_singleCell$celltype)

# Function to extract up- and down-regulated genes from your new list
get_DE_genes_list_new <- function(res_list, log2FC_thr = 1, padj_thr = 0.01) {
  
  # Initialize the list to store results
  DE_lists <- list()
  
  # Loop through each element in the list
  for(name in names(res_list)) {
    
    res <- as.data.frame(res_list[[name]])
    
    # Ensure gene names exist
    if(!"gene.name" %in% colnames(res)) {
      stop(paste("No 'gene.name' column found in element:", name))
    }
    
    # Upregulated genes
    up_genes <- res$gene.name[res$logFC >= log2FC_thr & res$adj.P.Val <= padj_thr]
    DE_lists[[paste0("upreg_", name)]] <- up_genes
    
    # Downregulated genes
    down_genes <- res$gene.name[res$logFC <= -log2FC_thr & res$adj.P.Val <= padj_thr]
    DE_lists[[paste0("downreg_", name)]] <- down_genes
  }
  
  return(DE_lists)
}
# Apply the function to your new list
DEG_list_del <- get_DE_genes_list_new(celltype_list_del)
DEG_list_del <- lapply(DEG_list_del, na.omit)# Remove any NA values just in case
summary(DEG_list_del)# Check summary

DEG_list_dup <- get_DE_genes_list_new(celltype_list_dup)
DEG_list_dup <- lapply(DEG_list_dup, na.omit)# Remove any NA values just in case
summary(DEG_list_dup)# Check summary

# Extract common gene vectors Del1 down and Dup1 up
common_genes_SC.Del.Astro.Down_DEL1.DOWN <- intersect(DEG_list$downreg_DGE.DEL1_vs_Controls, DEG_list_del$downreg_Astrocyte)
print(common_genes_SC.Del.Astro.Down_DEL1.DOWN)# Show the result
common_genes_SC.Del.Astro.Down_DEL2.DOWN <- intersect(DEG_list$downreg_DGE.DEL2_vs_Controls, DEG_list_del$downreg_Astrocyte)
print(common_genes_SC.Del.Astro.Down_DEL2.DOWN)# Show the result

commonSC<-intersect(intersect(DEG_list_del$downreg_Astrocyte,DEG_list_del$downreg_Inhibitory_CGE),DEG_list_del$downreg_Inhibitory_MGE)


#REST OF THE CELL TYPES---DOWNREG DELETION-----------------------------------
celltypes <- c(
  "Astrocyte",
  "Inhibitory_CGE",
  "Inhibitory_MGE",
  "L2_3Excitatory",
  "L5_6Excitatory",
  "Microglia",
  "Oligodendrocytes",
  "OPC",
  "VLMC_Endo"
)

# Create output folder if missing
if(!dir.exists("venn_diagrams")) dir.create("venn_diagrams")

# Loop through each cell type
for (ct in celltypes) {
  
  message("Processing: ", ct)
  
  # Build the input list for this cell type
  input_sets <- list(
    Del1down = DEG_list$downreg_DGE.DEL1_vs_Controls,
    Del2down = DEG_list$downreg_DGE.DEL2_vs_Controls,
    Del3down = DEG_list$downreg_DGE.DEL3_vs_Controls,
    SC = DEG_list_del[[paste0("downreg_", ct)]]
  )
  
  # Generate venn object
  venn.plot <- venn.diagram(
    x = input_sets,
    filename = NULL,
    fill = c("#48D1CC", "#fbec5d", "#fb9a99", "#a6cee3"),
    alpha = 0.5,
    cat.cex = 2.5,
    cex = 2.5,
    main = paste("Del Downregulated +", ct),
    main.cex = 3
  )
  
  # Save PDF
  pdf(paste0("comparison_single_cell/Single-cell-down-del.", ct, ".pdf"), 
      width = 8, height = 8)
  grid.draw(venn.plot)
  dev.off()
}
#REST OF THE CELL TYPES---UPREG DELETION-----------------------------------
# Loop through each cell type
for (ct in celltypes) {
  
  message("Processing: ", ct)
  
  # Build the input list for this cell type
  input_sets <- list(
    Del1up = DEG_list$upreg_DGE.DEL1_vs_Controls,
    Del2up = DEG_list$upreg_DGE.DEL2_vs_Controls,
    Del3up = DEG_list$upreg_DGE.DEL3_vs_Controls,
    SC = DEG_list_del[[paste0("upreg_", ct)]]
  )
  
  # Generate venn object
  venn.plot <- venn.diagram(
    x = input_sets,
    filename = NULL,
    fill = c("#48D1CC", "#fbec5d", "#fb9a99", "#a6cee3"),
    alpha = 0.5,
    cat.cex = 2.5,
    cex = 2.5,
    main = paste("Del Upregulated +", ct),
    main.cex = 3
  )
  
  # Save PDF
  pdf(paste0("comparison_single_cell/Single-cell-up-del.", ct, ".pdf"), 
      width = 8, height = 8)
  grid.draw(venn.plot)
  dev.off()
}

#REST OF THE CELL TYPES---UPREG DUPLICATION-----------------------------------
#NO BECAUSE THERE ARE NOT UPREG GENES IN THE SINGLE CELL DUPLICATIONS

#------------------------------------------------------------------------------------------------
#GO ANALYSIS
#---------------------------------------------------------------------------------------------
# Extract up- and down-regulated genes into a list
get_DE_genes_list <- function(res_list, log2FC_thr = 1, padj_thr = 0.01) {
  
  # Initialize the list to store results
  DE_lists <- list()
  # Loop through each element in the list
  for(name in names(res_list)) {
    
    res <- as.data.frame(res_list[[name]])
    
    # Ensure gene names exist
    if(!"gene_name" %in% colnames(res)) {
      stop(paste("No 'gene_name' column found in element:", name))
    }
    
    # Upregulated genes
    up_genes <- res$gene_name[res$log2FoldChange > log2FC_thr & res$padj < padj_thr]
    DE_lists[[paste0("upreg_", name)]] <- up_genes
    
    # Downregulated genes
    down_genes <- res$gene_name[res$log2FoldChange < -log2FC_thr & res$padj < padj_thr]
    DE_lists[[paste0("downreg_", name)]] <- down_genes
  }
  
  return(DE_lists)
}

DEG_list=get_DE_genes_list(resultsDGE)
DEG_list <- lapply(DEG_list, na.omit)
summary(DEG_list)

run_GO_workflow <- function(gene_vector, condition_name = NULL, outdir = "./GO_results", pvalueCutoff = 0.05) {
  
  if (is.null(condition_name)) {
    condition_name <- deparse(substitute(gene_vector))
  }
  
  if(!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  ### 1. enrichGO
  go_res <- enrichGO(
    gene          = gene_vector,
    OrgDb        = "org.Hs.eg.db",
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = pvalueCutoff
  )
  
  go_df <- as.data.frame(go_res)
  go_df <- go_df[!is.na(go_df$FoldEnrichment), ]
  # Export GO table
  write.xlsx(go_df, file = file.path(outdir, paste0(condition_name, "_GOterm.xlsx")), rowNames = FALSE)
  
  ### 2. FoldEnrichment vs adjusted p-value plot
  FE_plot <- ggplot(go_df[1:min(20, nrow(go_df)), ], 
                    aes(x = reorder(Description, FoldEnrichment), y = FoldEnrichment, 
                        size = Count, color = p.adjust)) +
    geom_point() +
    coord_flip() +
    scale_color_gradient(low="red", high="blue") +
    labs(x = "GO Term", y = "Fold Enrichment", 
         title = paste("Top Enriched GO Terms -", condition_name),
         color = "Adjusted p-value",
         size = "Gene Count") +
    theme_minimal()
  
  ggsave(file.path(outdir, paste0(condition_name, "_FE_plot.pdf")), plot = FE_plot, width = 8, height = 6)
  
  ### 3. Volcano-style plot
  if(nrow(go_df) > 0){
    go_df$logQ <- -log10(go_df$qvalue)
    top_terms <- go_df[order(go_df$qvalue), ][1:min(20, nrow(go_df)), ]
    
    VP_plot <- ggplot(top_terms, aes(x = FoldEnrichment, y = logQ, size = Count, color = qvalue)) +
      geom_point(alpha = 0.8) +
      geom_text_repel(aes(label = Description), size = 3, max.overlaps = 25) +
      scale_color_gradient(low = "red", high = "blue", name = "q-value") +
      labs(x = "Fold Enrichment", y = "-log10(q-value)", 
           title = paste("GO Term Enrichment Volcano Plot -", condition_name),
           size = "Gene Count") +
      theme_minimal()
    
    ggsave(file.path(outdir, paste0(condition_name, "_VP_plot.pdf")), plot = VP_plot, width = 8, height = 6)
  } else {
    VP_plot <- NULL
    warning(paste("No GO terms for Volcano plot:", condition_name))
  }
  
  ### 4. RRVGO processing
  scores <- -log10(go_df$qvalue)
  names(scores) <- go_df$ID
  scores <- scores[!is.na(scores)]
  scores <- scores[!duplicated(names(scores))]
  
  if(length(scores) >= 2){
    simMatrix <- calculateSimMatrix(names(scores),
                                    orgdb = "org.Hs.eg.db",
                                    ont = "BP",
                                    method = "Rel")
    
    reducedTerms <- reduceSimMatrix(simMatrix,
                                    scores = scores,
                                    threshold = 0.7,
                                    orgdb = "org.Hs.eg.db")
    
    # Clean reduced terms
    reducedTerms$score <- as.numeric(reducedTerms$score)
    reducedTerms$size  <- as.numeric(reducedTerms$size)
    reducedTerms_clean <- reducedTerms[!is.na(reducedTerms$score) & !is.na(reducedTerms$size) & !is.na(reducedTerms$term), ]
    
    write.xlsx(reducedTerms_clean, file = file.path(outdir, paste0(condition_name, "_GO_SIM.xlsx")), rowNames = FALSE)
    
    ### 5. Treemap plot
    Tree_plot <- ggplot(reducedTerms_clean, aes(area = size, fill = score, label = term)) +
      geom_treemap() +
      geom_treemap_text(fontface = "italic", colour = "white", place = "centre", grow = TRUE) +
      scale_fill_gradient(low = "red", high = "blue", name = "-log10(q-value)") +
      labs(title = paste("GO Terms Treemap -", condition_name)) +
      theme_minimal()
    
    ggsave(file.path(outdir, paste0(condition_name, "_Tree_plotRV.pdf")), plot = Tree_plot, width = 10, height = 8)
    
    ##tremap2
    pdf(file.path(outdir, paste0(condition_name, "_TreeRV.pdf")), width = 8, height = 6)
    on.exit(dev.off())
    
    tryCatch({
      treemap(
        reducedTerms_clean,
        index = "term",
        vSize = "size",
        vColor = "score",
        type = "value",
        palette = "RdBu",
        title = "RRVGO GO Terms Treemap",
        fontsize.labels = 12,
        fontcolor.labels = "white",
        bg.labels = 0
      )
    }, error = function(e) {
      message("Error in treemap(): ", e$message)
    })
    
    ### 6. Scatter plot FoldEnrichment vs -log10(qvalue)
    reducedTerms_clean$FoldEnrichment <- go_df$FoldEnrichment[match(reducedTerms_clean$go, go_df$ID)]
    reducedTerms_clean$logQ <- reducedTerms_clean$score
    
    RVSP_plot <- ggplot(reducedTerms_clean[!is.na(reducedTerms_clean$FoldEnrichment), ],
                        aes(x = FoldEnrichment, y = logQ, size = size, color = logQ)) +
      geom_point(alpha = 0.8) +
      geom_text_repel(aes(label = term), size = 3, max.overlaps = 30) +
      scale_color_gradient(low = "red", high = "blue", name = "-log10(q-value)") +
      labs(x = "Fold Enrichment", y = "-log10(q-value)",
           title = paste("GO Term Enrichment (RRVGO Reduced) -", condition_name),
           size = "Gene Count") +
      theme_minimal()
    
    ggsave(file.path(outdir, paste0(condition_name, "_RVSP_plot.pdf")), plot = RVSP_plot, width = 8, height = 6)
    
  } else {
    warning(paste("Skipping RRVGO for", condition_name, "- not enough GO terms"))
    reducedTerms_clean <- data.frame()
    Tree_plot <- NULL
    RVSP_plot <- NULL
  }
  
  ### 7. Return list
  result_list <- list(
    go_df = go_df,
    FE_plot = FE_plot,
    VP_plot = VP_plot,
    reduced_table = reducedTerms_clean,
    Tree_plot = Tree_plot,
    RVSP_plot = RVSP_plot
  )
  
  return(result_list)
}

GO_results_list <- list()

for (name in names(DEG_list)) {
  cat("Processing:", name, "\n")
  
  gene_vector <- DEG_list[[name]]
  
  if(length(gene_vector) == 0) next
  
  GO_results_list[[name]] <- tryCatch(
    run_GO_workflow(
      gene_vector = gene_vector,
      condition_name = name,
      outdir = "./GO_results"
    ),
    error = function(e) {
      message("Error in ", name, ": ", e$message)
      return(NULL)
    }
  )
}

#--------------------------------------------------------------------------------------
#VOLCANO PLOTS
#-------------------------------------------------------------------------------------
output_folder <- "volcano_plot"
if(!dir.exists(output_folder)) dir.create(output_folder)

volcano_plots <- list()
for(name in names(resultsDGE)) {
  res <- resultsDGE[[name]]
  df_res <- as.data.frame(res)
  name_short <- sub(".*\\.", "", name)
  ### Volcano plot
  vp <- EnhancedVolcano(res,
                        lab = df_res$gene_name,
                        x = 'log2FoldChange',
                        y = 'padj',
                        pCutoff = 0.01,
                        FCcutoff = 1,
                        pointSize = 1,
                        labSize = 1,
                        title = paste(name),
                        subtitle = 'Differential Expression Volcano Plot. Fold change 1, pval 0.01',
                        colAlpha = 0.8)
  vp <- vp + xlim(-10, 10) + ylim(0, 50) +
    theme_classic() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  # Store in list
  volcano_plots[[paste0("plots_", name)]] <- vp
  # Export to PDF
  pdf(file.path(output_folder,paste0("volcano_", name, ".pdf")), width = 7, height = 7)
  print(vp)
  dev.off()
}  

vp <- EnhancedVolcano(resultsDGE$DGE.DEL1_vs_Controls,
                      lab = resultsDGE$DGE.DEL1_vs_Controls$gene_name,
                      x = 'log2FoldChange',
                      y = 'padj',
                      pCutoff = 0.01,
                      FCcutoff = 1,
                      pointSize = 1,
                      labSize = 1,
                      title = paste(name),
                      subtitle = 'Differential Expression Volcano Plot. Fold change 1, pval 0.01',
                      colAlpha = 0.8,
                      col=c("gray","gray","gray","red"))
vp <- vp + xlim(-10, 10) + ylim(0, 50) +
  theme_classic() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
# Store in list
volcano_plots[[paste0("plots_", name)]] <- vp
# Export to PDF
pdf(file.path(output_folder,paste0("volcano1_", name, ".pdf")), width = 7, height = 7)
print(vp)
dev.off()

#-------------------------------------------------------------
#VOLCANO WITH NEW COLORS
#---------------------------------------------------------------
# Initialize list to store plots
volcano_plots <- list()

# Loop over all DGE results
for(cnv_name in names(resultsDGE)) {
  res <- resultsDGE[[cnv_name]]
  # Skip if result is NULL or empty
  if(is.null(res) || nrow(res) == 0) next
  # Custom colors: blue = downregulated, red = upregulated, gray = not significant
  keyvals <- ifelse(
    res$log2FoldChange < -1 & res$padj < 0.01, 'royalblue',
    ifelse(res$log2FoldChange > 1 & res$padj < 0.01, 'orange', 'gray') )
  names(keyvals)[keyvals == 'royalblue'] <- 'down'
  names(keyvals)[keyvals == 'orange'] <- 'up'
  names(keyvals)[keyvals == 'gray'] <- 'ns'
  # Volcano plot
  vp <- EnhancedVolcano(
    res,
    lab = res$gene_name,
    x = 'log2FoldChange',
    y = 'padj',
    selectLab = res$gene_name[which(names(keyvals) %in% c('up','down'))],
    pCutoff = 0.01,
    FCcutoff = 1,
    pointSize = 1,
    labSize = 1,
    title = cnv_name,
    subtitle = 'Differential Expression Volcano Plot. Fold change 1, pval 0.01',
    colAlpha = 0.8,
    colCustom = keyvals)
  vp <- vp + xlim(-10, 10) + ylim(0, 50) +
    theme_classic() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  # Store in list
  volcano_plots[[paste0("plots_", cnv_name)]] <- vp
  # Export to PDF with correct name
  pdf(file.path(output_folder, paste0("volcano1_", cnv_name, ".pdf")), width = 7, height = 7)
  print(vp)
  dev.off()
}
#-------------------------------------------------------------
#VOLCANO without GENE NAMES ON TOP
#---------------------------------------------------------------
for(cnv_name in names(resultsDGE)) {
  res <- resultsDGE[[cnv_name]]
  # Skip if result is NULL or empty
  if(is.null(res) || nrow(res) == 0) next
  # Custom colors: blue = downregulated, red = upregulated, gray = not significant
  keyvals <- ifelse(
    res$log2FoldChange < -1 & res$padj < 0.01, 'royalblue',
    ifelse(res$log2FoldChange > 1 & res$padj < 0.01, 'orange', 'gray') )
  names(keyvals)[keyvals == 'royalblue'] <- 'down'
  names(keyvals)[keyvals == 'orange'] <- 'up'
  names(keyvals)[keyvals == 'gray'] <- 'ns'
  # Volcano plot
  vp <- EnhancedVolcano(
    res,
    lab = NA,
    x = 'log2FoldChange',
    y = 'padj',
    selectLab = res$gene_name[which(names(keyvals) %in% c('up','down'))],
    pCutoff = 0.01,
    FCcutoff = 1,
    pointSize = 1,
    labSize = 1,
    title = cnv_name,
    subtitle = 'Differential Expression Volcano Plot. Fold change 1, pval 0.01',
    colAlpha = 0.8,
    colCustom = keyvals)
  vp <- vp + xlim(-10, 10) + ylim(0, 50) +
    theme_classic() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  # Store in list
  volcano_plots[[paste0("plots_", cnv_name)]] <- vp
  # Export to PDF with correct name
  pdf(file.path(output_folder, paste0("volcanoNO.GENES_", cnv_name, ".pdf")), width = 7, height = 7)
  print(vp)
  dev.off()
}
#----------------------------------------------------------------------------------------------------
#GO
#------------------------------------------------------------------------------------------------------
get_DE_genes_list <- function(res_list, log2FC_thr = 1, padj_thr = 0.01) {
  DE_lists <- list()
  for(name in names(res_list)) {
    res <- as.data.frame(res_list[[name]])
    if(!"gene_name" %in% colnames(res)) {
      stop(paste("No 'gene_name' column found in element:", name))
    }
    up_genes   <- res$gene_name[res$log2FoldChange >  log2FC_thr & res$padj < padj_thr]
    down_genes <- res$gene_name[res$log2FoldChange < -log2FC_thr & res$padj < padj_thr]
    DE_lists[[paste0("upreg_",   name)]] <- na.omit(up_genes)
    DE_lists[[paste0("downreg_", name)]] <- na.omit(down_genes)
  }
  return(DE_lists)
}

DEG_list <- get_DE_genes_list(resultsDGE)
summary(DEG_list)


# 2. Simple GO function for BP / CC / MF + FE plot only
run_GO <- function(genes, ont, condition_name, outdir, pvalueCutoff = 0.05) {
  
  go <- enrichGO(
    gene          = genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = ont,
    pAdjustMethod = "BH",
    pvalueCutoff  = pvalueCutoff,
    readable      = TRUE
  )
  
  go_df <- as.data.frame(go)
  go_df <- go_df[!is.na(go_df$FoldEnrichment), ]
  
  # Export table
  write.xlsx(go_df,
             file = file.path(outdir, paste0(condition_name, "_", ont, "_GO.xlsx")),
             rowNames = FALSE)
  
  # Make FE plot (top 20)
  if(nrow(go_df) > 0){
    top_df <- go_df[1:min(20, nrow(go_df)), ]
    
    fe_plot <- ggplot(top_df,
                      aes(x = reorder(Description, FoldEnrichment),
                          y = FoldEnrichment,
                          size = Count,
                          color = p.adjust)) +
      geom_point() +
      coord_flip() +
      scale_color_gradient(low = "red", high = "blue") +
      labs(title = paste("GO", ont, "- Fold Enrichment:", condition_name),
           x = "GO Term",
           y = "Fold Enrichment",
           size = "Count",
           color = "Adj. p") +
      theme_minimal()
    
    ggsave(file.path(outdir, paste0(condition_name, "_", ont, "_FEplot.pdf")),
           fe_plot, width = 6, height = 6)
  }
  
  return(go_df)
}


# 3. Wrapper to run BP + CC + MF
run_GO_all_ontologies <- function(genes, condition_name, outdir) {
  if(!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
  
  list(
    BP = run_GO(genes, "BP", condition_name, outdir),
    CC = run_GO(genes, "CC", condition_name, outdir),
    MF = run_GO(genes, "MF", condition_name, outdir)
  )
}


# 4. Process each DEG set (UP and DOWN)
GO_results_list <- list()

for (name in names(DEG_list)) {
  cat("Processing:", name, "\n")
  
  gene_vector <- DEG_list[[name]]
  if(length(gene_vector) == 0) next
  
  GO_results_list[[name]] <- tryCatch(
    run_GO_all_ontologies(
      genes = gene_vector,
      condition_name = name,
      outdir = "./GO_results"
    ),
    error = function(e) {
      message("Error in ", name, ": ", e$message)
      return(NULL)
    }
  )
}


#-------------------------------------------------------------------------------
#GO IN COMMON SEG FROM VENNS
#------------------------------------------------------------------------------
# 1️⃣ Extract vectors of DEGs
del1_down <- DEG_list$downreg_DGE.DEL1_vs_Controls
del2_down <- DEG_list$downreg_DGE.DEL2_vs_Controls
del3_down <- DEG_list$downreg_DGE.DEL3_vs_Controls
del1_up <- DEG_list$upreg_DGE.DEL1_vs_Controls
del2_up <- DEG_list$upreg_DGE.DEL2_vs_Controls
del3_up <- DEG_list$upreg_DGE.DEL3_vs_Controls

dup1_up <- DEG_list$upreg_DGE.DUP1_vs_Controls
dup3_up <- DEG_list$upreg_DGE.DUP3_vs_Controls

# 2️⃣ Identify common genes
common_del1_del2_down <- intersect(del1_down, del2_down)
write.csv(common_del1_del2_down, "common_Del1_Del2_down.csv")
common_del2_del3_down <- intersect(del2_down, del3_down)
write.csv(common_del2_del3_down, "common_Del2_Del3_down.csv")
common_del1_del3_down <- intersect(del1_down, del3_down)
write.csv(common_del1_del3_down, "common_Del1_Del3_down.csv")
common_del1_del2_del3_down <- intersect(intersect(del1_down, del2_down), del3_down)
write.csv(common_del1_del2_del3_down, "common_del1_del2_del3_down.csv")

common_del2_del3_up <- intersect(del2_up, del3_up)
write.csv(common_del2_del3_up, "common_del2_del3_up.csv")
common_del1_del2_up <- intersect(del1_up, del2_up)
write.csv(common_del1_del2_up, "common_del1_del2_up.csv")
common_dup1_dup3_up <- intersect(dup1_up, dup3_up)
write.csv(common_dup1_dup3_up, "common_dup1_dup3_up.csv")
common_del1_del3_up <- intersect(del1_up, del3_up)
write.csv(common_del1_del3_up, "common_Del1_Del3_up.csv")

# Check results
length(common_del1_del2_down)
length(common_del2_del3_down)
length(common_del2_del3_up)
length(common_dup1_dup3_up)

# 3️⃣ Run GO analysis on these common sets- less strict p value 0,09
run_GO_workflow <- function(gene_vector, condition_name) {
  if (length(gene_vector) < 3) {
    message(paste("Skipping", condition_name, ": not enough genes."))
    return(NULL)
  }
  
  # Convert gene symbols → Entrez IDs
  gene_ids <- bitr(gene_vector,
                   fromType = "SYMBOL",
                   toType = "ENTREZID",
                   OrgDb = org.Hs.eg.db)$ENTREZID
  
  # Run GO with relaxed threshold p < 0.09
  ego <- enrichGO(
    gene          = gene_ids,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.09,        # relaxed p-value
    qvalueCutoff  = 0.2,         # keep default or adjust if needed
    readable      = TRUE
  )
  
  # If no result
  if (is.null(ego) || nrow(ego) == 0) {
    message(paste("No GO terms for", condition_name))
    return(NULL)
  }
  
  # Save table
  write.csv(as.data.frame(ego),
            file = file.path("GO_results",
                             paste0("GO_", condition_name, ".csv")),
            row.names = FALSE)
  
  # Treemap
  pdf(file.path("GO_results",
                paste0("Treemap_", condition_name, ".pdf")), width = 9, height = 7)
  print(
    treemapplot(ego, showCategory = 25)
  )
  dev.off()
  
  # Dotplot
  pdf(file.path("GO_results",
                paste0("Dotplot_", condition_name, ".pdf")), width = 9, height = 7)
  print(
    dotplot(ego, showCategory = 20)
  )
  dev.off()
  
  return(ego)
}
GO_results_common <- list()

GO_results_common[["DEL1_DEL2_down"]] <- run_GO_workflow(common_del1_del2_down, "DEL1_DEL2_down")
GO_results_common[["DEL2_DEL3_down"]] <- run_GO_workflow(common_del2_del3_down, "DEL2_DEL3_down")
GO_results_common[["DEL2_DEL3_up"]]   <- run_GO_workflow(common_del2_del3_up, "DEL2_DEL3_up")
GO_results_common[["DUP1_DUP3_up"]]   <- run_GO_workflow(common_dup1_dup3_up, "DUP1_DUP3_up")


#---------------------------------------------------------------------------------------------------
#GOOOOO TERMS OF INTERSECTION DELETIONS OF 2 LINES
#-----------------------------------------------------------------------------------------------------

library(clusterProfiler)
library(GOSemSim)
gene_list <- read_excel("C:/Users/Usuario/Downloads/gene_list.xlsx", 
                             col_names = FALSE)

colnames(gene_list)<-"genes"
# Convert gene symbols to Entrez IDs
gene_entrez <- bitr(gene_list$genes, fromType="SYMBOL",
                    toType="ENTREZID", OrgDb=org.Hs.eg.db)

# Check result
gene_entrez
# Extract only Entrez IDs
gene_list2 <- gene_entrez$ENTREZID
ego <- enrichGO(
  gene = gene_list2,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",         # Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE     # Converts back to gene symbols for easy reading
)
# See top enriched GO terms
head(ego)
# Convert to dataframe
ego_df <- as.data.frame(ego)
ego_df
# Dotplot
dotplot(ego, showCategory=20)

# Barplot
barplot(ego, showCategory=20, title="GO BP of DEG in more than 2 lines (up and downreg)")

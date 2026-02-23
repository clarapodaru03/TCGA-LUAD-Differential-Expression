# PROJECT: Translational Bioinformatics Pipeline for Biomarker Discovery in LUAD
# AUTHOR: Clara Podaru
# DESCRIPTION: RNA-seq analysis of TCGA-LUAD data including Differential Gene 
# Expression (DESeq2), Functional Enrichment (clusterProfiler), and Survival.
#################################################

# -- 0. ENRICHMENT SETUP AND DATA DOWNLOAD --
# If you have not installed the dependencies, run 
#source("install_dependencies.R")

library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(survival)
library(survminer)


# 1. Search for the data on the TCGA portal.
# Request Lung Adenocarcinoma (LUAD), RNA-seq, and clinical data.
query_luad <- GDCquery(
  project = "TCGA-LUAD",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

# 2. Download the files
# (A folder called 'GDCdata' will be created in your project)
GDCdownload(query_luad)

# 3. Put everything into an R object to start working
#data_luad <- GDCprepare(query_luad)
#saveRDS(data_luad, file = "data_luad_raw.rds")

# Load existing data
data_luad <- readRDS("TCGA_LUAD_data.rds")

# 1. DATA PREPROCESSING AND DESeq2 SETUP
# See how many samples we have of each type
table(data_luad$definition)

'''
We have:
Primary solid Tumor: 540
Recurrent Solid Tumor: 2
Solid Tissue Normal: 59
'''
# Transform the TCGA object into a DESeq2 format
# We use 'definition' as the variable that we want to compare
dds <- DESeqDataSet(data_luad, design = ~ definition)

# Eliminate the genes with low read count
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

# -- 2. Differential Gene Expression (DGE) Analysis  -- 
# 1. Perform the DGE with DESeq2
dds <- DESeq(dds)

# 2. Extract the results forcing the contrast -> Tumor (Case) vs Normal (Control)
res <- results(dds, contrast = c("definition", "Primary solid Tumor", "Solid Tissue Normal"))
#sum(is.na(res$padj))
res_df <- as.data.frame(res)

# -- 3. VISUALIZATION

# Create one column to paint
res_df$diffexpressed <- "NS"
res_df$diffexpressed[res_df$log2FoldChange > 2 & res_df$padj < 0.05] <- "Up-regulated"
res_df$diffexpressed[res_df$log2FoldChange < -2 & res_df$padj < 0.05] <- "Down-regulated"
# Volcano plot
p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), col = diffexpressed)) +
  geom_point(alpha = 0.4, size = 1.5) + # alpha gives it a bit of transparency 
  theme_minimal() + 
  scale_color_manual(values = c("blue","red", "grey" ),
                     breaks = c ("Up-regulated", "Down-regulated", "NS")) + #order of the legend
  labs(title="Lung Adenocarcinoma versus Normal Tissue",
       subtitle = "TCGA-LUAD Differential Expression Analysis",
       x = "log2(Fold Change)",
       y = "-log10(Adjusted P-value)",
       color = "Expression Status") + #legend title
  geom_vline(xintercept = c(-2, 2), col = "black", linetype = "dashed") + # fold change threshold
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") # p-val threshold

print(p_volcano)

# -- 4. GENE ANNOTATION AND FILTERING --
# 1. Extract the information from the initial download of data
gene_info <- as.data.frame(rowData(data_luad))

# 2. Join the statistical results with the gene names
res_annotated <- merge(res_df, gene_info[, c("gene_name", "gene_type")], by = "row.names")
names(res_annotated)[1] <- "Ensembl_ID"

# 3. Filter only by significative genes and order them from the most up-regulated in TUMOR
top_cancer <- res_annotated[!is.na(res_annotated$padj) & res_annotated$padj < 0.05, ]
top_cancer <- top_cancer[order(top_cancer$log2FoldChange, decreasing = TRUE), ]

# -- 5. FUNCTIONAL ENRICHMENT ANALYSIS (ORA) --
# The goal is to translate a gene list into biological signaling pathways
genes_tumor <- top_cancer$gene_name[top_cancer$log2FoldChange > 1.5] # Strong up-regulated

# Convert Gene Symbols to Entrez IDs for database compatibility
gene_conv <- bitr(genes_tumor, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Over-Representation Analysis for Biological Processes (GO)
ego_tumor <- enrichGO(gene          = gene_conv$ENTREZID,
                      OrgDb         = org.Hs.eg.db,
                      ont           = "BP", 
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05,
                      readable      = TRUE)

# Visualize Top Activated Pathways
p_dotplot <- dotplot(ego_tumor, showCategory = 10) + 
  ggtitle("Top Biological Pathways Activated in LUAD")
print(p_dotplot)

# -- 6. CLINICAL VALIDATION: SURVIVAL ANALYSIS --
# The goal is to asses wether the oncogene impacts patient overall survival
target_gene <- "CDK1" # Using a classic cell cycle driver as an example

# Extract expression for the target gene
gene_id_target <- res_annotated$Ensembl_ID[res_annotated$gene_name == target_gene][1]
exp_target <- assay(data_luad)[gene_id_target, ]

# Prepare clinical dataframe
clin <- as.data.frame(colData(data_luad))
df_surv <- data.frame(
  time = ifelse(clin$vital_status == "Dead", clin$days_to_death, clin$days_to_last_follow_up) / 30.44, # to months
  event = ifelse(clin$vital_status == "Dead", 1, 0),
  expression = exp_target
)

# Clean NAs and stratify patients by Median expression
df_surv <- df_surv[!is.na(df_surv$time) & df_surv$time > 0, ]
df_surv$group <- ifelse(df_surv$expression > median(df_surv$expression), "High Expression", "Low Expression")

# Kaplan-Meier Fit
fit <- survfit(Surv(time, event) ~ group, data = df_surv)

# Plot Survival Curve
p_surv <- ggsurvplot(fit, data = df_surv, pval = TRUE, risk.table = TRUE,
                     palette = c("#E41A1C", "#377EB8"),
                     title = paste("Survival Analysis for", target_gene),
                     xlab = "Time (Months)", legend.title = target_gene)
print(p_surv)














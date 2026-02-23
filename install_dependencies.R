# SETUP SCRIPT: Dependencies for TCGA-LUAD PIPELINE
# Please run this script one before executing the main pipeline

message("Checking and installing dependencies...")

# 1. Install BiocManager if not already present
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# 2. Define the lists of required packages
# CRAN Packages (General stats and plots)
cran_packages <- c("ggplot2", "survival", "survminer")

# Bioconductor Packages (Genomic analysis and annotation)
bioc_packages <- c(
  "TCGAbiolinks", 
  "SummarizedExperiment", 
  "DESeq2", 
  "clusterProfiler", 
  "org.Hs.eg.db"
)

# 3. Installation Logic for CRAN
new_cran <- cran_packages[!(cran_packages %in% installed.packages()[,"Package"])]
if(length(new_cran)) {
  message("Installing missing CRAN packages: ", paste(new_cran, collapse = ", "))
  install.packages(new_cran)
} else {
  message("All CRAN packages are already installed.")
}

# 4. Installation Logic for Bioconductor
new_bioc <- bioc_packages[!(bioc_packages %in% installed.packages()[,"Package"])]
if(length(new_bioc)) {
  message("Installing missing Bioconductor packages: ", paste(new_bioc, collapse = ", "))
  BiocManager::install(new_bioc, ask = FALSE)
} else {
  message("All Bioconductor packages are already installed.")
}

message("The setup is complete! All libraries are ready for the pipeline.")




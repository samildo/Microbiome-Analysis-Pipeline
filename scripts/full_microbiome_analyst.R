# ==========================================================
# Description: Prepares raw Novogene files for MicrobiomeAnalyst
# ==========================================================
# ==========================================================
# 📦 PACKAGE SETUP (Do not change)
# ==========================================================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, readr, dplyr, tidyr, stringr)
# ==========================================================
# 🛑 USER CONTROL PANEL - CHANGE THESE SETTINGS ONLY
# ==========================================================

raw_tax_file <- "data/feature.tax_assignments.txt"
metadata<-read.csv( "data/metadata.csv")
raw_abundance <- readr::read_delim("data/featureTable.sample.total.absolute.txt", 
                            delim = "\t", 
                            show_col_types = FALSE)

# ==========================================================
# ⚙️ SYSTEM START (Do not change below this line)
# ==========================================================

# 1. Load Functions
source("R/taxonomy_table.R")
source("R/Extent_of_classification.R")
source("R/GCN_normalizer.R")
source("R/taxonomic_filling.R")
source("R/abundance_prep.R")

# 2. Paths 
cp_db_file  <- "docs/16S_copy_numbers_v2.csv" # The Pan-taxa file

novogene_tax_table <- "results/raw_novogene_tax_table_do_not_use.csv"
novogene_tax_table_filled <- "results/Taxonomy_Table_MicrobiomeaAnalyst.csv"
asv_cn_map_path <- "results/ASV_CopyNumber_Mapping.csv"
asv_output_path <- "results/Normalized_ASV_Table_MicrobiomeAnalyst.csv"

# 3. Clean the Taxonomy Table
tax_table_raw<- generate_clean_taxonomy(raw_tax_file, novogene_tax_table)

# Run the report on the final filled table
novogene_report <- get_taxonomy_extent(tax_table_raw)

# Fill out the taxonomic table with unclassified_last_known_taxonomic_rank
# FILL NAs BEFORE MAPPING (To ensure Kingdom/Domain matches work)
tax_table <- fill_taxonomy_nas(tax_table_raw, novogene_tax_table_filled) 

# 4. Map Copy Numbers to respective ASVs
asv_cn_map <- get_asv_copy_numbers_fast(tax_table, cp_db_file)

#Save the Map (Useful for later normalization)
write_csv(asv_cn_map, asv_cn_map_path)

#Mini report
head(asv_cn_map)

# 5. Prepares abundance table (making sure only metadata samples are keep in abundance table)
abundance_clean <- prepare_abundance_table(raw_abundance, metadata)

# 6. Run GCN normalizaition and Total sum Scalling 
normalized_abundance <- normalize_abundance_by_gcn(abundance_clean, asv_cn_map)

# 7. EXPORT FOR MICROBIOMEANALYST
# Creating the specialized CSV with the #NAME header
sample_names <- colnames(normalized_abundance)[-1]

con <- file(asv_output_path, open = "wt")
# Write the header required by MicrobiomeAnalyst
writeLines(paste(c("#NAME", sample_names), collapse = ","), con)
# Append the data
write.table(normalized_abundance, con, 
            sep = ",", 
            row.names = FALSE, 
            col.names = FALSE, 
            append = TRUE, 
            quote = FALSE)
close(con)

message(paste("✅ Success! Normalized table saved for MicrobiomeAnalyst at:", asv_output_path))


# ==========================================================
# 8. FINAL DATA INTEGRITY CHECK
# ==========================================================

# Check 1: Do the ASV IDs in the Abundance Table match the Taxonomy Table?
asvs_match <- all(normalized_abundance[[1]] %in% tax_table[[1]])

# Check 2: Do the Sample IDs match the Metadata?
# (Excluding the ID column)
abundance_samples <- colnames(normalized_abundance)[-1]
metadata_samples <- as.character(metadata[[1]])
samples_match <- all(abundance_samples %in% metadata_samples)

# Check 3: TSS Normalization check (Should be 1.0)
avg_sum <- mean(colSums(normalized_abundance[, -1]))

message("--- FINAL SUMMARY ---")
message(paste("Total ASVs:", nrow(normalized_abundance)))
message(paste("Total Samples:", length(abundance_samples)))
message(paste("ASVs align with Taxonomy:", asvs_match))
message(paste("Samples align with Metadata:", samples_match))
message(paste("Average Sample Sum (TSS check):", round(avg_sum, 4)))
message("----------------------")

if(asvs_match & samples_match & round(avg_sum, 2) == 1.0){
  message("🚀 Pipeline Complete. Data is 100% verified for MicrobiomeAnalyst.")
} else {
  warning("⚠️ Potential mismatch detected. Please check the summary above.")
}

#library(dplyr)
#library(stringr)
#library(readr)

prepare_abundance_table <- function(raw_abundance_df, metadata_df) {
  
  # 1. COLUMN FILTERING (Sample IDs)
  # Get all Sample IDs from the first column of metadata
  samples_in_metadata <- as.character(metadata_df[[1]])
  
  # Identify the fixed columns in the abundance table
  tax_col_idx <- ncol(raw_abundance_df)
  id_col_name <- colnames(raw_abundance_df)[1]
  tax_col_name <- colnames(raw_abundance_df)[tax_col_idx]
  
  # Find which sample IDs exist in BOTH the metadata and the abundance table
  valid_samples <- intersect(colnames(raw_abundance_df), samples_in_metadata)
  
  # Select: ID column + the valid samples + Taxonomy column
  abundance_subset <- raw_abundance_df %>%
    dplyr::select(all_of(id_col_name), all_of(valid_samples), all_of(tax_col_name))
  
  message(paste("-> Match Found: Keeping", length(valid_samples), "samples from metadata."))
  
  # 2. ROW FILTERING (Unassigned ASVs)
  abundance_filtered_rows <- abundance_subset %>%
    dplyr::filter(!stringr::str_detect(tolower(!!sym(tax_col_name)), "unassigned"))
  
  message(paste("-> Taxonomy Filter: Removed", 
                nrow(abundance_subset) - nrow(abundance_filtered_rows), 
                "unassigned ASVs."))
  
  # 3. FINAL CLEANUP
  final_tax_idx <- ncol(abundance_filtered_rows)
  abundance_clean <- abundance_filtered_rows[, -final_tax_idx]
  
  return(abundance_clean)
}
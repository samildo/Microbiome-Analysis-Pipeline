#' @title Normalizes abundance table  via Gene Copy Number (GNC) and Total Sum 
#' Scaling (TSS)
#' 
#' @description Normalizes abundance table values with gene copy numbers extracted 
#' from rrNDB then performs a total sum scaling on the dataset so that all are
#' equal to one. 
#' 
#' @details Values will be divided by the copy number. If there is no classification 
#' at a certain taxnomic level then the deafult value 1 will remain. Meaning 
#' that it will not suffer correction via GCN 
#' 
#' The number of total ASVs that had the correction implemented will be shown at
#' the end so that the user can define it's value for the continuation of the 
#' project
#' 
#' 
#' @param ASV/OTU_table ASV or OTU table that comes as a default in Novogene folder
#' 
#' @return Corrected ASV table (found in data folder)
#' 

#library(dplyr)
#library(tidyr)

normalize_abundance_by_gcn <- function(abundance_df, asv_cn_map) {
  
  # 1. IDENTIFY COLUMNS
  # Assuming Col 1 is ASV_ID/OTU_ID
  all_cols <- colnames(abundance_df)
  asv_col_name <- all_cols[1]
  sample_cols <- all_cols[-1]
  
  message(paste("-> Normalizing", length(sample_cols), "samples..."))
  
  # 2. ALIGN COPY NUMBERS
  # We match the CopyNumber from the map to the rows in the abundance table
  # This ensures the math happens on the correct ASV even if the order changed
  alignment <- data.frame(ASV_ID = abundance_df[[1]]) %>%
    left_join(asv_cn_map[, c("ASV_ID", "CopyNumber")], by = "ASV_ID")
  
  # If any ASV is missing from the map, default to 1.0
  alignment$CopyNumber[is.na(alignment$CopyNumber)] <- 1.0
  cn_vector <- alignment$CopyNumber
  
  # 3. STEP 1: GENE COPY NUMBER CORRECTION
  # Divide every count by the copy number
  counts_matrix <- as.matrix(abundance_df[, sample_cols])
  
  # sweep(matrix, 1, vector, "/") divides each row i by vector[i]
  corrected_counts <- sweep(counts_matrix, 1, cn_vector, "/")
  
  # 4. STEP 2: TOTAL SUM SCALING (TSS)
  # Divide each column by its sum so the sample total = 1.0
  # sweep(matrix, 2, vector, "/") divides each column j by vector[j]
  normalized_counts <- sweep(corrected_counts, 2, colSums(corrected_counts), "/")
  
  # Handle potential NAs if a sample had zero total counts
  normalized_counts[is.na(normalized_counts)] <- 0
  
  # 5. REASSEMBLE TABLE
  normalized_df <- cbind(abundance_df[, 1, drop = FALSE], as.data.frame(normalized_counts))
  
  # Verification
  sample_sums <- colSums(normalized_counts)
  message(paste("-> Check: Average sample sum is now", round(mean(sample_sums), 2)))
  
  return(normalized_df)
}
#library(dplyr)

get_taxonomy_extent <- function(tax_table) {
  # 1. Identify taxonomy columns (assuming columns 2 to 8)
  tax_cols <- tax_table[, 2:8]
  total_asvs <- nrow(tax_table)
  
  # 2. Calculate metrics
  extent_summary <- data.frame(
    Rank = colnames(tax_cols),
    
    # Count non-NA values
    Total_Classified = colSums(!is.na(tax_cols)),
    
    # Count NA values
    Total_NAs = colSums(is.na(tax_cols)),
    
    # Count unique names (ignoring NAs)
    Unique_Taxa = sapply(tax_cols, function(x) n_distinct(x, na.rm = TRUE))
  ) %>%
    mutate(
      # Percentage of total ASVs identified at this specific level
      Percent_Classified = round((Total_Classified / total_asvs) * 100, 2)
    )
  
  # 3. Print a clean report to the console
  cat("\n============================================\n")
  cat("     TAXONOMY CLASSIFICATION EXTENT         \n")
  cat("============================================\n")
  cat(paste("Total ASVs processed:", total_asvs, "\n\n"))
  print(extent_summary, row.names = FALSE)
  cat("============================================\n")
  
  return(invisible(extent_summary))
}
#library(dplyr)
#library(tidyr)
#library(readr)

fill_taxonomy_nas <- function(tax_table, output_path = NULL) {
  
  # 1. Identify columns (assuming #TAXONOMY is col 1, then Kingdom...Species are 2:8)
  tax_cols <- colnames(tax_table)[2:8]
  
  # We work row by row to find the last known level
  filled_tax <- tax_table
  
  message("-> Filling empty taxonomic levels with 'unclassified_last_known'...")
  
  for (i in 1:nrow(filled_tax)) {
    # Get the 7 ranks for the current row
    row_data <- as.character(filled_tax[i, tax_cols])
    
    # Find the index of the last non-NA value
    # Handle rows that might be completely empty by adding a safety check
    valid_indices <- which(!is.na(row_data) & row_data != "" & row_data != "NA")
    
    if (length(valid_indices) > 0) {
      last_known_idx <- max(valid_indices)
      
      # If the last known is not Species (index 7), we fill the downstream ranks
      if (last_known_idx < 7) {
        last_known_name <- row_data[last_known_idx]
        
        # Loop through the empty ranks after the last known
        for (j in (last_known_idx + 1):7) {
          filled_tax[i, tax_cols[j]] <- paste0("unclassified ", last_known_name)
        }
      }
    }
  }
  
  # 2. SAVE TO CSV
  if (!is.null(output_path)) {
    write_csv(filled_tax, output_path)
    message(paste("✅ Success! Filled taxonomy table saved to:", output_path))
  }
  
  return(filled_tax)
}
#library(stringr)
#library(dplyr)

generate_clean_taxonomy <- function(input_path, output_path) {
  
  # 1. READ DATA
  data <- read_delim(input_path, delim = NULL, show_col_types = FALSE)
  
  # 2. FILTER OUT "UNASSIGNED"
  tax_col_name <- colnames(data)[2]
  
  data_filtered <- data %>%
    filter(!str_detect(tolower(!!sym(tax_col_name)), "unassigned"))
  
  message(paste("-> Removed", nrow(data) - nrow(data_filtered), "unassigned rows."))
  
  # 3. EXTRACT COMPONENTS
  asv_ids <- as.character(data_filtered[[1]])
  raw_taxonomy <- as.character(data_filtered[[2]])
  
  # 4. SPLIT INTO 7 RANKS
  tax_split <- str_split_fixed(raw_taxonomy, ";", 7)
  tax_df <- as.data.frame(tax_split, stringsAsFactors = FALSE)
  
  # Define standard rank names
  colnames(tax_df) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  
  # 5. CLEANING
  tax_df <- tax_df %>%
    # Remove prefixes (k__, p__, etc.)
    mutate(across(everything(), ~ str_remove(., "^[a-z]__"))) %>%
    # Trim whitespace
    mutate(across(everything(), trimws)) %>%
    # FIX: Replace underscores with spaces in Species column for rrnDB matching
    # Example: "Escherichia_coli" becomes "Escherichia coli"
    mutate(Species = str_replace_all(Species, "_", " "))
  
  # Convert empty strings to NA
  tax_df[tax_df == ""] <- NA
  
  # 6. ASSEMBLE FINAL TABLE
  taxonomy_table <- cbind(`#TAXONOMY` = asv_ids, tax_df)
  
  # 7. SAVE
  write_csv(taxonomy_table, output_path)
  
  message(paste("✅ Success! Clean taxonomy saved to:", output_path))
  return(taxonomy_table)
}


library(dplyr)
library(readr)

get_asv_copy_numbers_fast <- function(taxonomy_df, copy_number_path) {
  
  # 1. LOAD AND PREPARE DATABASE
  # We create a unique "Key" by combining Rank and Name
  # Example: "genus_akkermansia" -> 2.8
  copy_db <- read_csv(copy_number_path, show_col_types = FALSE) %>%
    rename(rank = 1, Taxon = 2, CopyNumber = 3) %>%
    mutate(
      rank = trimws(tolower(rank)),
      Taxon = trimws(tolower(Taxon)),
      LookupKey = paste0(rank, "_", Taxon)
    )
  
  # Convert to a named vector for instant lookup (Hashing)
  cn_lookup <- copy_db$CopyNumber
  names(cn_lookup) <- copy_db$LookupKey
  
  # 2. DEFINE RANK MAPPING
  rank_map <- c(
    "Kingdom" = "domain",
    "Phylum"  = "phylum",
    "Class"   = "class",
    "Order"   = "order",
    "Family"  = "family",
    "Genus"   = "genus",
    "Species" = "species"
  )
  
  # 3. INITIALIZE RESULTS
  n_asvs <- nrow(taxonomy_df)
  asv_ids <- as.character(taxonomy_df[[1]])
  
  # Pre-allocate vectors (much faster than building a dataframe row-by-row)
  matched_ranks <- rep(NA_character_, n_asvs)
  matched_names <- rep(NA_character_, n_asvs)
  copy_numbers  <- rep(1.0, n_asvs)
  
  message("-> Matching ASVs using Fast Lookup Map...")
  
  # 4. FAST LOOP
  # We extract the taxonomy matrix once
  tax_matrix <- as.matrix(taxonomy_df[, 2:8])
  
  for (i in 1:n_asvs) {
    asv_ranks <- tolower(trimws(tax_matrix[i, ]))
    
    # REVERSE SEARCH
    for (j in rev(seq_along(asv_ranks))) {
      current_name <- asv_ranks[j]
      
      if (is.na(current_name) || current_name == "" || current_name == "na") next
      
      # Generate the key to look for
      rrndb_rank <- rank_map[j]
      search_key <- paste0(rrndb_rank, "_", current_name)
      
      # Instant lookup in our named vector
      val <- cn_lookup[search_key]
      
      if (!is.na(val)) {
        matched_ranks[i] <- names(rank_map)[j]
        matched_names[i] <- current_name
        copy_numbers[i]  <- as.numeric(val)
        break 
      }
    }
  }
  
  # 5. ASSEMBLE FINAL OBJECT
  results <- data.frame(
    ASV_ID = asv_ids,
    Matched_Rank = ifelse(is.na(matched_ranks), "No Match", matched_ranks),
    Matched_Name = matched_names,
    CopyNumber = copy_numbers,
    stringsAsFactors = FALSE
  )
  
  cat("\n--- Assignment Summary (Optimized) ---\n")
  print(table(results$Matched_Rank, useNA = "ifany"))
  
  return(results)
}

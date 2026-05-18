# Check the first few rows and columns
head(abundance_clean[, 1:5]) 

# Verify the last column is a sample and NOT the taxonomy string
colnames(abundance_clean)[ncol(abundance_clean)]

# 1. Calculate sums for all sample columns (everything except the first ID column)
final_sums <- colSums(normalized_abundance[, -1])

# 2. Check if all sums are approximately 1
# Note: We use 'all.equal' or round because computers have tiny rounding errors (e.g., 0.99999999999)
is_normalized <- all(round(final_sums, 8) == 1)

if (is_normalized) {
  message("✅ Verification Passed: All samples sum to 1.0.")
} else {
  warning("⚠️ Verification Failed: Sample sums are not equal to 1.0. Check the normalization step.")
  print(final_sums)
}

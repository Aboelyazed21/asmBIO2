# ==============================================================================
#  BIOINFORMATICS PIPELINE: ALIGNMENT & EXPRESSION ANALYSIS
# ==============================================================================

# Load necessary libraries
library(Biostrings)
library(pwalign)

# ------------------------------------------------------------------------------
# STEP 1: Global Sequence Alignment
# ------------------------------------------------------------------------------
# Define Reference (Wild Type) and Mutated DNA sequences
wild_type_dna <- DNAString("ATGCGTACGGT")
mutant_dna    <- DNAString("ATGCCTACGGT")

# Perform global pairwise alignment
seq_alignment <- pwalign::pairwiseAlignment(wild_type_dna, mutant_dna, type = "global")
print(seq_alignment)

# ------------------------------------------------------------------------------
# STEP 2: Generate Simulated Gene Expression Matrix
# ------------------------------------------------------------------------------
set.seed(42) # Set seed for reproducible presentations

# Simulate raw counts for 12 genes across 4 biological samples
raw_expr_matrix <- matrix(sample(0:20, 12 * 4, replace = TRUE), nrow = 12, ncol = 4)

# Apply descriptive names to genes and samples
rownames(raw_expr_matrix) <- paste0("Gene_", 1:12)
colnames(raw_expr_matrix) <- c("Healthy_Rep1", "Healthy_Rep2", "Tumor_Rep1", "Tumor_Rep2")

# Induce artificial missing values (NA) for demonstration
raw_expr_matrix[3, 1] <- NA
raw_expr_matrix[8, 4] <- NA

print(raw_expr_matrix)

# ------------------------------------------------------------------------------
# STEP 3: Quality Control - Filter Low-Expression Genes
# ------------------------------------------------------------------------------
# Retain genes with a total transcript count strictly greater than 10
robust_genes_mask   <- rowSums(raw_expr_matrix, na.rm = TRUE) > 10
filtered_expr_matrix <- raw_expr_matrix[robust_genes_mask, ]

print(filtered_expr_matrix)

# ------------------------------------------------------------------------------
# STEP 4: Data Imputation (Handling Missing NAs)
# ------------------------------------------------------------------------------
# Impute missing values using the mean expression of that specific gene
gene_mean_values <- apply(filtered_expr_matrix, 1, function(row) mean(row, na.rm = TRUE))

for(i in 1:nrow(filtered_expr_matrix)) {
  filtered_expr_matrix[i, is.na(filtered_expr_matrix[i, ])] <- gene_mean_values[i]
}

print(filtered_expr_matrix)

# ------------------------------------------------------------------------------
# STEP 5: Normalization - Counts Per Million (CPM)
# ------------------------------------------------------------------------------
# Adjust for sequencing depth (library size)
library_sizes <- colSums(filtered_expr_matrix)

# Calculate CPM
cpm_matrix <- t(t(filtered_expr_matrix) / library_sizes) * 1e6

# ------------------------------------------------------------------------------
# STEP 6: Log2 Transformation
# ------------------------------------------------------------------------------
# Transform to stabilize variance (adding pseudo-count of 1)
log2_expr_matrix <- log2(cpm_matrix + 1)

# ------------------------------------------------------------------------------
# STEP 7: Z-Score Scaling
# ------------------------------------------------------------------------------
# Standardize features (genes) to have Mean = 0 and SD = 1
z_score_matrix <- t(scale(t(log2_expr_matrix)))

print(z_score_matrix)

# ------------------------------------------------------------------------------
# STEP 8: Presentation-Ready Visualization
# ------------------------------------------------------------------------------
# Configure layout for side-by-side comparison
par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + 0.1)

# Plot 1: Raw Data Distribution (Log transformed for scale visibility)
boxplot(log2(raw_expr_matrix + 1), 
        main = "Before: Raw Counts", 
        col  = "#FF9999",       # Soft Professional Red
        las  = 2,               # Rotate X labels for presentation
        ylab = "Log2(Counts + 1)")

# Plot 2: Fully Processed Data Distribution
boxplot(z_score_matrix, 
        main = "After: Normalized & Scaled", 
        col  = "#99CCFF",       # Soft Professional Blue
        las  = 2, 
        ylab = "Z-Score")

# Reset layout
par(mfrow = c(1, 1))


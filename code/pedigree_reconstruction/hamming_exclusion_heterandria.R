library(sequoia)
library(tidyverse)
library(e1071)
library(pheatmap)


# Function to calculate hamming distance
# (adapted from Vinogradov 2025 nature paper)
hamming_distance <- function(geno1, geno2) {
  # Convert -9 to NA
  geno1[geno1 < 0] <- NA
  geno2[geno2 < 0] <- NA
  
  # Find positions where both are genotyped
  valid_pos <- !is.na(geno1) & !is.na(geno2)
  
  # If no valid positions, return NA
  if (sum(valid_pos) == 0) {
    return(list(
      distance = NA,
      n_compared = 0,
      proportion = NA,
      hamming_distance = NA
    ))
  }
  
  # Count differences at valid positions
  differences <- sum(geno1[valid_pos] != geno2[valid_pos])
  n_compared <- sum(valid_pos)
  
  # Calculate hamming distance using e1071 package
  hamming_dist <- e1071::hamming.distance(
    geno1[valid_pos], 
    geno2[valid_pos]
  )
  
  return(list(
    distance = differences,
    n_compared = n_compared,
    proportion = differences / n_compared,
    hamming_distance = hamming_dist
  ))
}

# loading filtered genomic data and other associated metadata

GenoM <- GenoConvert(InFile = "0.4maf_sequoia.raw", 
                     InFormat = "raw")

# Associated life history data for heterandria
lifehistory <- read.csv("processed_data.csv") 

# Reformating with tidyverse to adjust the sex column for lifehistory file
lifehistory <- lifehistory %>%
  mutate(Sex = recode(Sex,
                      "U" = 3,
                      "M" = 2,
                      .default = as.numeric(Sex)
  ))

# running sequoia (bayesian pedigree inference)

SeqOUT <- sequoia(
  GenoM          = GenoM,
  LifeHistData   = lifehistory,
  Err            = 0.01,   # estimated genotyping error rate
  Module         = "ped"
)

# Check the output
summary(SeqOUT)  


# ===== HAMMING DISTANCE APPROACH =====
# Following Vinogradov et al 2025 (https://doi.org/10.1038/s41559-025-02645-3)
# Hamming distance of pairwise comparisons between each fry (n=572) and each father (n=15)

metadata <- read.csv("metadata.csv")

father_ids <- metadata %>% 
  filter(Type == "Father") %>% 
  pull(ID)

offspring_ids <- metadata %>% 
  filter(Type == "Offspring") %>% 
  pull(ID)

# Extract genotype matrices
fathers_geno <- GenoM[rownames(GenoM) %in% father_ids, ]
offspring_geno <- GenoM[rownames(GenoM) %in% offspring_ids, ]

dim(fathers_geno)    # Should be 15 x nSNPs
dim(offspring_geno)  # Should be 572 x nSNPs


# Nested for loop to do pairwise comparisons between all offsprings and all fathers
hamming_results <- data.frame()
pb <- txtProgressBar(min = 0, max = nrow(offspring_geno), style = 3)

for (i in 1:nrow(offspring_geno)) {
  offspring_id <- rownames(offspring_geno)[i]
  offspring_genotype <- offspring_geno[i, ]
  
  for (j in 1:nrow(fathers_geno)) {
    father_id <- rownames(fathers_geno)[j]
    father_genotype <- fathers_geno[j, ]
    
    # Calculate Hamming distance
    hd <- hamming_distance(offspring_genotype, father_genotype)
    
    # Store result
    hamming_results <- rbind(hamming_results, data.frame(
      offspring_id = offspring_id,
      father_id = father_id,
      distance = hd$distance,
      n_snps_compared = hd$n_compared,
      proportion_different = hd$proportion,
      hamming_distance = hd$hamming_distance
    ))
  }
  
  setTxtProgressBar(pb, i)
}
close(pb)

# ===== CREATE DISTANCE MATRIX =====
# Creating distance matrix for plotting and visualizations
# (offsprings [rows] X fathers [columns])
hamming_matrix <- hamming_results %>%
  select(offspring_id, father_id, hamming_distance) %>%
  pivot_wider(names_from = father_id, 
              values_from = hamming_distance) %>%
  column_to_rownames("offspring_id") %>%
  as.matrix()

dim(hamming_matrix)  # Should be 572 x 15

# View first few rows and columns
hamming_matrix[1:10, 1:5]

# ===== VISUALIZE RESULTS =====
# Basic heatmap
pheatmap(
  hamming_matrix,
  main = "Hamming Distance: Offspring vs Fathers",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  fontsize_row = 4,  # Small font for 572 rows
  fontsize_col = 10,
  show_rownames = FALSE,  # Too many offspring to show all names
  show_colnames = TRUE,   # Show father IDs
  border_color = NA
)

# pedigreeing and finding the most likely fathers based on calculated hammings distance matrix

# Function to find top N most likely fathers for a specific offspring
find_best_fathers <- function(hamming_matrix, offspring_id, n_best = 4) {
  
  # Check if offspring_id exists in the matrix
  if (!offspring_id %in% rownames(hamming_matrix)) {
    stop(paste("Offspring ID '", offspring_id, "' not found in matrix rownames", sep = ""))
  }
  
  # Get distances for this offspring
  distances <- hamming_matrix[offspring_id, ]
  
  # Remove NAs
  valid_distances <- distances[!is.na(distances)]
  
  # Check if we have any valid distances
  if (length(valid_distances) == 0) {
    warning(paste("No valid distances found for offspring", offspring_id))
    return(data.frame(
      rank = integer(0),
      father_id = character(0),
      hamming_distance = numeric(0)
    ))
  }
  
  # Sort by distance (ascending - lower is better)
  sorted_distances <- sort(valid_distances)
  
  # Get top N (or fewer if not enough fathers)
  n_available <- min(n_best, length(sorted_distances))
  best_n <- sorted_distances[1:n_available]
  
  # Create result dataframe
  result <- data.frame(
    rank = 1:n_available,
    father_id = names(best_n),
    hamming_distance = as.numeric(best_n),
    stringsAsFactors = FALSE
  )
  
  return(result)
}

# ===== USAGE EXAMPLES =====

# Example 1: Get top 4 fathers for given offspring_id
offspringid  <- "H11_18A_3_S214_L005_snp_calls"
best_4_fathers <- find_best_fathers(
  hamming_matrix = hamming_matrix,
  offspring_id = offspringid,
  n_best = 4
)

cat("\n=== Top 4 fathers for", offspringid, "===\n")
print(best_4_fathers)
# Example 2: Loop through multiple offspring
offspring_of_interest <- rownames(hamming_matrix)[1:50]

for (offspring in offspring_of_interest) {
  cat("\n=== Offspring:", offspring, "===\n")
  result <- find_best_fathers(hamming_matrix, offspring, n_best = 4)
  print(result)
}

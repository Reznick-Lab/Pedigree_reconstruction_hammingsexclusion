library(sequoia)
library(tidyverse)
library(e1071)
library(pheatmap)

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


#loading data
GenoM <- GenoConvert(InFile = "merged_all_chrs_maf0.4.ped", 
                     InFormat = "ped")

#life_history file for sequoia analysis 

life_history <- data.frame(
  ID = rownames(GenoM),
  Sex = ifelse(startsWith(rownames(GenoM), "P"), 3, 2),  # 3=Unknown babies, 2=Male parents
  BirthYear = ifelse(startsWith(rownames(GenoM), "P"), 2023, 2022)
)

# running sequoia (bayesian pedigree analysis)
SeqOUT <- sequoia(
  GenoM          = GenoM,
  LifeHistData   = life_history,
  Err            = 0.01,   # estimated genotyping error rate
  Module         = "ped"
)

# sequoia gives dummy father and mother assignments without fine tuned age priors and other input parameters in the model
# hammings distance approach 

# formatting metadata
metadata <- data.frame(
  ID = life_history$ID,
  Type = ifelse(life_history$BirthYear == 2023, "Offspring", "Father")
)

# using hammings distance custom fucntion adapted from Vinogradov et al 2025 (https://doi.org/10.1038/s41559-025-02645-3)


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

hamming_matrix <- hamming_results %>%
  select(offspring_id, father_id, hamming_distance) %>%
  pivot_wider(names_from = father_id, 
              values_from = hamming_distance) %>%
  column_to_rownames("offspring_id") %>%
  as.matrix()

dim(hamming_matrix)  # Should be 257 x 19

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
offspringid  <- "P12_24A_10_S90_L005_snp_calls"
best_4_fathers <- find_best_fathers(
  hamming_matrix = hamming_matrix,
  offspring_id = offspringid,
  n_best = 4
)

cat("\n=== Top 4 fathers for", offspringid, "===\n")
print(best_4_fathers)


# Example 2: Loop through multiple offspring
offspring_of_interest <- rownames(hamming_matrix)[212:257]

for (offspring in offspring_of_interest) {
  cat("\n=== Offspring:", offspring, "===\n")
  result <- find_best_fathers(hamming_matrix, offspring, n_best = 4)
  print(result)
}

# Example 4: Get results for all offspring and combine
all_offspring_results <- lapply(rownames(hamming_matrix), function(offspring) {
  result <- find_best_fathers(hamming_matrix, offspring, n_best = 4)
  result$offspring_id <- offspring
  return(result)
})

# Combine into single dataframe
all_results_df <- bind_rows(all_offspring_results)

# Reorder columns
all_results_df <- all_results_df %>%
  select(offspring_id, rank, father_id, hamming_distance)

# View results
head(all_results_df, 20)  # First 5 offspring x 4 fathers

# Save to CSV
write.csv(all_results_df, 
          "all_offspring_top4_fathers.csv", 
          row.names = FALSE)
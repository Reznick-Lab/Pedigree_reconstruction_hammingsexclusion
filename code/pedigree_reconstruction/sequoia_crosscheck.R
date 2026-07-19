library(sequoia)
library(tidyverse)
GenoM <- GenoConvert(InFile = "0.4maf_sequoia.raw", 
                     InFormat = "raw")

#associated life history data for heterandria
lifehistory <- read.csv("processed_data.csv") 
  
#sequoia output   
SeqOUT <- sequoia(
  GenoM          = GenoM,
  LifeHistData   = lifehistory,
  Err            = 0.01,   # estimated genotyping error rate
  Module         = "ped"
)

#reformating with tidyverse to adjust the sex column for lifehistory file
lifehistory <- lifehistory %>%
  mutate(Sex = recode(Sex,
                      "U" = 3,
                      "M" = 2,
                      .default = as.numeric(Sex)
  ))

# Check the output
summary(eqOUT)



# sequoia gives likelihood based estimates so you will need to optimize age priors and mother-father breeding pairings before you can actual parent assignments

# therefore we will follow the appraoch laid out by Vinogradov et al 2025 (https://doi.org/10.1038/s41559-025-02645-3). Hamming distance of pairwise comparisons between each fry (n=572) and each father (n=15) will be calculated. Following this we will compare hamming's distance between all the potential sires based on our breeding design. Additionaly we will follow all the criteria laid out in the cited Michael jennions lab paper to determine siring success for each male. 

# code for hammings distance approach

library("tidyverse")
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



#nested for loop to do pairwise comparisons between all offsprings and all fathers

#calculate hamming distance for input data (and associated metadata) in line 5 - 20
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
      hamming_distance = hd$distance,
      n_snps_compared = hd$n_compared,
      proportion_different = hd$proportion
    ))
  }
  
  setTxtProgressBar(pb, i)
}
close(pb)


# creating and distance matrix for plotting and visualizations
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




######==========================
#hamming distance custom function copied over from Vinogradov 2025 nature paper

#function to calculate hammings distance
hamming_distance <- function(geno1, geno2) {
  # Convert -9 to NA
  geno1[geno1 < 0] <- NA
  geno2[geno2 < 0] <- NA
  
  # Find positions where both are genotyped
  valid_pos <- !is.na(geno1) & !is.na(geno2)
  
  # If no valid positions, return NA
  if (sum(valid_pos) == 0) {
    return(list(distance = NA, n_compared = 0))
  }
  
  # Count differences at valid positions
  differences <- sum(geno1[valid_pos] != geno2[valid_pos])
  n_compared <- sum(valid_pos)
  
  return(list(
    distance = differences,
    n_compared = n_compared,
    proportion = differences / n_compared
  ))
}



library(pheatmap)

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



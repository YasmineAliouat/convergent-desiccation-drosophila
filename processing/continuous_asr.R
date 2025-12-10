# ====== REQUIREMENTS ===== #

library('ape')
library('dplyr')

if (!require("here", quietly = TRUE)) install.packages("here")
library(here)

project_root <- here()

if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("treeio", update = FALSE)
library('treeio')

# ===== LOAD DATA =====

tree_path <- here("quanti_pruned.nwk")
phenotype_path <- here("standardized_phenotypes.csv") 

plot_path <- here("results", "asr_plot.pdf")

tree <- read.tree(tree_path)

dat <- read.csv(phenotype_path, 
                stringsAsFactors = FALSE, header = FALSE)

phenotype_vec <- setNames(dat$V2, dat$V1)

# ===== PERFORM ANCESTRAL STATE RECONSTRUCTION =====
asr <- ace(phenotype_vec, tree, type = "continuous")

# ===== UNIFIED RESULTS =====
# Combine tip observed values and internal predicted values
all_node_names <- c(tree$tip.label, tree$node.label)
all_values <- c(phenotype_vec[tree$tip.label], asr$ace)

asr_results <- data.frame(
  node_name = all_node_names,
  phenotype = all_values,
  stringsAsFactors = FALSE
)

# ===== EXPORT RESULTS =====
dir.create("results", showWarnings = FALSE, recursive = TRUE)
print(asr_results)
write.table(asr_results, "results/asr_results.tsv", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

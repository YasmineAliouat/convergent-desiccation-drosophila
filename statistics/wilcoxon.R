## Lire les fichiers
counts <- read.table("count_table_normalised_filtered_20.tsv",
                     h = TRUE,
                     sep = "\t", stringsAsFactors = FALSE,
                     row.names = 1
) 


phenos <- read.table("species_pheno.tsv", sep = "\t", header = TRUE)

# Réordonner counts selon l’ordre des espèces dans le fichier phenos
counts <- counts[match(phenos$Species, rownames(counts)), ]

# Vérifier que tout est aligné
all(phenos$Species == rownames(counts))

phenos <- factor(phenos$phenos)  

### retirer les colonnes constantes
colonnes_constantes <- names(counts)[sapply(counts, function(x) length(unique(x)) == 1)]
cat("Colonnes ignorées (constantes) :", colonnes_constantes, "\n")

counts <- counts[, !(colnames(counts) %in% colonnes_constantes)]  #On carde que les colonnes qui ne sont pas contantes

families <- colnames(counts)  # pour qu'on puisse lié la p-value à la famille plus tard


wilcox_by_col <- function(i) {
  K <- counts[, i]
  K_0 <- K[phenos=="s"]
  K_1 <- K[phenos=="R"]
  res.wilcox <- wilcox.test(K_0, K_1)$p.value
  return(res.wilcox)
}

## Test Wilcoxon
pvals_wilcox <- sapply(seq_len(ncol(counts)), function(i) wilcox_by_col(i))

pvals_df <- data.frame(Family = families, P_value = pvals_wilcox)

# Correction FDR (Benjamini-Hochberg) 
pvals_df$P_value_FDR <- p.adjust(pvals_df$P_value, method = "BH")

# Trier par la p-value 
pvals_df_sorted <- pvals_df[order(pvals_df$P_value), ]

# Afficher les résultats triés
head(pvals_df_sorted, 10)

#################
# Calcul du pourcentage de p-values significatives
significant_pvals <- sum(pvals_df$P_value < 0.05)
total_pvals <- length(pvals_df$P_value)
percentage_significant <- (significant_pvals / total_pvals) * 100

# Afficher le pourcentage de p-values significatives
print(paste("Pourcentage de p-values significatives (< 0.05) :", percentage_significant, "%"))

###################
#Visualiser les p-values:

# Afficher les p-values initiales avant l'ajustement
summary(pvals_wilcox)
hist(pvals_wilcox, main = "Distribution des p-values Wilcoxon", xlab = "p-value", ylab="Fréquence")

# Vérification des p-values ajustées après FDR
summary(pvals_df$P_value_FDR)

# Visualiser les p-values ajustées
hist(pvals_df$P_value_FDR, main = "Distribution des p-values ajustées (FDR)", xlab = "p-value ajustée", ylab = "Fréquence")


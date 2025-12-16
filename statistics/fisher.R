library(ggplot2)


# Charger le tableau de comptage
counts <- read.table("count_table_normalised_filtered_20.tsv", 
                     header = TRUE, 
                     sep = "\t", 
                     stringsAsFactors = FALSE, 
                     row.names = 1)

# Charger le tableau des phénotypes
phenos <- read.table("species_pheno.tsv", 
                     header = TRUE, 
                     sep = "\t", 
                     stringsAsFactors = FALSE)


# Transformer le tableau de comptage en présence/absence
counts_bin <- counts  # créer une copie pour garder l'original
counts_bin[counts_bin >= 1] <- 1
counts_bin[counts_bin == 0] <- 0


phenos <- phenos[match(rownames(counts_bin), phenos$Species), ]

# Vérifier que l'ordre correspond
all(rownames(counts_bin) == phenos$Species)  # doit retourner TRUE

# S'assurer que Phenotype est un facteur avec les bons niveaux
phenos$Phenotype <- factor(phenos$phenos, levels = c("R", "s"))

# Créer un data.frame pour stocker les résultats
fisher_results <- data.frame(Family = colnames(counts_bin),
                             p_value = NA,
                             odds_ratio = NA)

# Boucle sur chaque famille
for (i in 1:ncol(counts_bin)) {
  
  # Extraire la colonne binaire
  g <- counts_bin[, i]
  
  # Construire le tableau 2x2
  tab <- table(Phenotype = phenos$Phenotype,
               Gene = factor(g, levels = c(0,1)))
  
  # Faire le test exact de Fisher
  ft <- fisher.test(tab)
  
  # Stocker les résultats
  fisher_results$p_value[i] <- ft$p.value
  fisher_results$odds_ratio[i] <- ft$estimate
}
# Ajouter une colonne pour les p-values ajustées
fisher_results$p_adjusted <- p.adjust(fisher_results$p_value, method = "BH")

# Trier le tableau par p-value croissante
fisher_results <- fisher_results[order(fisher_results$p_value), ]

# Vérifier les premières lignes
head(fisher_results, 10)

signif_families <- fisher_results[fisher_results$p_value < 0.05, ]
n_signif <- sum(fisher_results$p_value < 0.05)
# Pourcentage
percent_signif <- n_signif / nrow(fisher_results) * 100
print(paste("Pourcentage de p-values significatives (< 0.05) :", percent_signif, "%"))


##############Présentation graphique:

# Histogramme des p-values brutes de toutes les familles:

ggplot(fisher_results, aes(x = p_value)) +
  geom_histogram(binwidth = 0.01, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed") +
  labs(title = "Distribution des p-values du test de fisher",
       x = "p-value",
       y = "Nombre de familles") +
  theme_minimal()

# Histogramme des p-values brutes des familles significatives
ggplot(signif_families, aes(x = p_value)) +
  geom_histogram(binwidth = 0.01, fill = "orange", color = "black") +
  labs(title = "Distribution des p-values (brutes) des familles significatives",
       x = "p-value",
       y = "Nombre de familles") +
  theme_minimal()









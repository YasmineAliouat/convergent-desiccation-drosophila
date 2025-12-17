library(ggplot2)

# Vérifier les arguments
args <- commandArgs(trailingOnly = TRUE)
if(length(args) < 3) {
  stop("Usage: Rscript fisher.R <counts_file> <phenos_file> <output_dir>\n")
}

counts_file <- args[1]
phenos_file <- args[2]
output_dir <- args[3]

# Créer le dossier de sortie s'il n'existe pas
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Charger le tableau de comptage
counts <- read.table(counts_file, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, row.names = 1)

# Charger le tableau des phénotypes
phenos <- read.table(phenos_file, header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE)

# Transformer le tableau de comptage en présence/absence
counts_bin <- counts
counts_bin[counts_bin >= 1] <- 1
counts_bin[counts_bin == 0] <- 0

# Réordonner phenos pour correspondre à counts_bin
phenos <- phenos[match(rownames(counts_bin), phenos$Species), ]

# Vérification
if(!all(rownames(counts_bin) == phenos$Species)) stop("Les espèces ne sont pas alignées!")

phenos$Phenotype <- factor(phenos$phenos, levels = c("R", "s"))

# Créer le data.frame des résultats
fisher_results <- data.frame(Family = colnames(counts_bin),
                             p_value = NA,
                             odds_ratio = NA)

# Boucle sur chaque famille
for (i in 1:ncol(counts_bin)) {
  g <- counts_bin[, i]
  tab <- table(Phenotype = phenos$Phenotype,
               Gene = factor(g, levels = c(0,1)))
  ft <- fisher.test(tab)
  fisher_results$p_value[i] <- ft$p.value
  fisher_results$odds_ratio[i] <- ft$estimate
}

# Ajouter les p-values ajustées
fisher_results$p_adjusted <- p.adjust(fisher_results$p_value, method = "BH")

# Trier par p-value croissante
fisher_results <- fisher_results[order(fisher_results$p_value), ]

# Sauvegarder le tableau
write.table(fisher_results, file = file.path(output_dir, "fisher_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Statistiques sur les familles significatives
signif_families <- fisher_results[fisher_results$p_value < 0.05, ]
percent_signif <- nrow(signif_families) / nrow(fisher_results) * 100
cat("Pourcentage de p-values significatives (<0.05) :", round(percent_signif,1), "%\n")

# Graphiques
# Histogramme des p-values brutes de toutes les familles
p1 <- ggplot(fisher_results, aes(x = p_value)) +
  geom_histogram(binwidth = 0.01, fill = "skyblue", color = "black") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed") +
  labs(title = "Distribution des p-values du test de Fisher",
       x = "p-value",
       y = "Nombre de familles") +
  theme_minimal()+
  theme(plot.title = element_text(hjust = 0.5))

ggsave(filename = file.path(output_dir, "hist_pvalues_all.png"), plot = p1,
       width = 8, height = 6, dpi = 120)

# Histogramme des p-values brutes des familles significatives
p2 <- ggplot(signif_families, aes(x = p_value)) +
  geom_histogram(binwidth = 0.01, fill = "orange", color = "black") +
  labs(title = "Distribution des p-values (brutes) des familles significatives",
       x = "p-value",
       y = "Nombre de familles") +
  theme_minimal()+
  theme(plot.title = element_text(hjust = 0.5))

ggsave(filename = file.path(output_dir, "hist_pvalues_signif.png"), plot = p2,
       width = 8, height = 6, dpi = 120)

cat("Analyse Fisher terminée. Résultats et graphiques sauvegardés dans :", output_dir, "\n")

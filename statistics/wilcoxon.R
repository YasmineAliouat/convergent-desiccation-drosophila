args <- commandArgs(trailingOnly = TRUE)

# Vérifier les arguments
if (length(args) < 3) {
  stop("Usage: Rscript wilcoxon.R <counts_file> <phenos_file> <output_dir>\n")
}

counts_file <- args[1]
phenos_file <- args[2]
output_dir   <- args[3]

# Créer le répertoire de sortie s'il n'existe pas
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# Lire les fichiers
counts <- read.table(counts_file,
                     h = TRUE, sep = "\t",
                     stringsAsFactors = FALSE,
                     row.names = 1)
phenos <- read.table(phenos_file, sep = "\t", header = TRUE)

# Réordonner counts
counts <- counts[match(phenos$Species, rownames(counts)), ]

phenos <- factor(phenos$phenos)

# Retirer colonnes constantes
colonnes_constantes <- names(counts)[sapply(counts, function(x) length(unique(x)) == 1)]
counts <- counts[, !(colnames(counts) %in% colonnes_constantes)]

# Préparer tableau de résultats Wilcoxon
wilcox_results <- data.frame(
  Family  = colnames(counts),
  p_value = NA
)

# Boucle sur les familles
for (i in seq_along(colnames(counts))) {
  K <- counts[, i]
  K_0 <- K[phenos == "s"]
  K_1 <- K[phenos == "R"]
  
  test <- wilcox.test(K_0, K_1)
  wilcox_results$p_value[i] <- test$p.value
}

# Ajustement et tri
wilcox_results$p_value_FDR <- p.adjust(wilcox_results$p_value, method="BH")
wilcox_results <- wilcox_results[order(wilcox_results$p_value), ]

# Sauvegarde du tableau
write.table(wilcox_results,
            file = file.path(output_dir, "wilcox_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Histogrammes
png(filename = file.path(output_dir, "hist_pvalues.png"),
    width = 800, height = 600, res = 120)

hist(
  wilcox_results$p_value,
  breaks = 30,
  col = "grey",
  border = "white",
  main = "Distribution des p-values (test de Wilcoxon)",
  xlab = "p-value",
  ylab = "Nombre de familles",
  xlim = c(0, 1)
)

# Ligne de seuil de significativité
abline(v = 0.05, col = "red3", lwd = 2, lty = 2)

# Zone significative (fond léger)
rect(
  xleft = 0, ybottom = 0,
  xright = 0.05, ytop = par("usr")[4],
  col = rgb(1, 0, 0, 0.08),
  border = NA
)

legend(
  "topright",
  legend = c("p < 0.05 ", "Seuil α = 0.05"),
  lwd = c(8, 2),
  col = c(rgb(1, 0, 0, 0.3), "red3"),
  lty = c(1, 2),
  bty = "n"
)

dev.off()


png(filename = file.path(output_dir, "hist_pvalues_ajusted.png"))
hist(wilcox_results$p_value_FDR,
     main = "Histogramme des p-values ajustées",
     xlab = "p-value ajustée", ylab="Nombre de familles", col = "salmon")
dev.off()

cat("Analyse Wilcoxon terminée. Résultats dans:", output_dir, "\n")

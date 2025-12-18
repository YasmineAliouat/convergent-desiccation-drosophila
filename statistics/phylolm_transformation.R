### Phylogenetic linear model avec log1p  ###

library(phylolm)
library(ape)

## Scripts 

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript phylolm_analysis.R <counts.tsv> <tree.nhx> <pheno.tsv> <out_dir>")
}

counts_file <- args[1]
tree_file   <- args[2]
pheno_file  <- args[3]
out_dir     <- args[4]
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

## Lecture des données 

counts <- read.table(
  counts_file,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  row.names = 1
)

tree <- read.tree(tree_file)

df <- read.table(pheno_file, header = TRUE, sep = "\t")
if (!all(c("phenos","Species") %in% colnames(df))){
  stop("df doit contenir les colonnes 'phenos' et 'Species'")
}
phenos <- factor(df$phenos)
names(phenos) <- df$Species 


## Conditions d'application de base 

# Vérifier que toute les espèces présentes dans le tableau sont bien présentent dans l'arbre

missing_in_tree <- setdiff(rownames(counts), tree$tip.label)

if (length(missing_in_tree) > 0) {
  stop(
    "Espèces présentes dans counts mais absentes de l'arbre :\n",
    paste(missing_in_tree, collapse = ", ")
  )
}

# Réordonner le vecteur phénotype
phenos <- phenos[rownames(counts)]

# Supprimer familles à variance nulle
counts <- counts[, apply(counts, 2, var) != 0]


## Fonction phylolm 

phylolm_by_col <- function(counts_col, phenos) {
  
  pred_trans <- log1p(counts_col) # Transformation log1p pour réduire l'asymétrie des distributions
  
  data_tmp <- data.frame(
    trait = phenos,
    pred  = pred_trans
  )
  
  fit <- phylolm(pred ~ trait, data = data_tmp, phy = tree)
  
  coefs <- summary(fit)$coefficients
  coef_name <- setdiff(rownames(coefs), "(Intercept)")[1] # Extraction du coefficient associé à l'effet du phénotype
  list(
    p_trait = coefs[coef_name, "p.value"],
    p_norm  = shapiro.test(residuals(fit))$p.value,
    resid   = residuals(fit)
  )
}


## Lancement du modèle sur toutes les familles 

# 1) Fit une fois par famille
res_models <- lapply(counts, phylolm_by_col, phenos = phenos)

# 2) Reconstruire une matrice avec p_trait et p_norm
res_phylolm <- t(sapply(res_models, function(x) c(p_trait = x$p_trait, p_norm = x$p_norm)))


## Correction des tests multiples (BH) pour contrôler le taux de faux positifs

phylolm.pval <- res_phylolm[, "p_trait"]
pvals_BH <- p.adjust(phylolm.pval, method = "BH")


## Tableau récap
tab_res <- data.frame(
  p_trait  = res_phylolm[, "p_trait"],
  p_adj_BH = pvals_BH,
  p_norm   = res_phylolm[, "p_norm"],
  row.names = rownames(res_phylolm)
)

tab_res <- tab_res[order(tab_res$p_trait), ]

## Normalité globale 

all_residuals <- unlist(lapply(res_models, `[[`, "resid"))
png(
  filename = file.path(out_dir, "qqplot_residuals.png"),
  width = 1600,
  height = 1600,
  res = 200
)
qqnorm(all_residuals)
qqline(all_residuals, col = "red", lwd = 2)
dev.off()

### Visualisation des p-values avant et après ajustement

## Scatter plot
png(
  filename = file.path(out_dir, "scatter_pvalues_BH.png"),
  width = 1600,
  height = 1600,
  res = 200
)

plot(
  tab_res$p_trait,
  tab_res$p_adj_BH,
  pch = 16,
  cex = 0.6,
  xlab = "P-values brutes",
  ylab = "P-values après correction BH",
  main = "Comparaison des p-values avant et après correction BH"
)

abline(0, 1, col = "red", lwd = 2)
abline(v = 0.05, col = "blue", lty = 2)
abline(h = 0.05, col = "blue", lty = 2)

legend(
  "bottomright",
  legend = c("Familles de gènes", "y = x", "Seuil 0,05"),
  pch = c(16, NA, NA),
  lty = c(NA, 1, 2),
  col = c("black", "red", "blue"),
  bty = "n",
  cex = 0.8
)

dev.off()
### Histogrammes : avant vs après BH

png(
  filename = file.path(out_dir, "hist_pvalues_before_after_BH.png"),
  width = 2000,
  height = 1200,
  res = 200
)

par(mfrow = c(1, 2))

hist(
  phylolm.pval,
  breaks = 50,
  col = "grey",
  border = "white",
  main = "P-values brutes",
  xlab = "p-value"
)

hist(
  pvals_BH,
  breaks = 50,
  col = "grey",
  border = "white",
  main = "P-values après BH",
  xlab = "p-value ajustée"
)

par(mfrow = c(1, 1))
dev.off()

## Sauvegarde des résultats 

write.table(
  tab_res,
  file = file.path(out_dir, "phylolm_results.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

saveRDS(
  list(
    tab_res = tab_res,
    res_phylolm = res_phylolm,
    residuals = all_residuals
  ),
  file = file.path(out_dir, "phylolm_objects.rds")
)

message("Phylogenetic analysis completed successfully.")

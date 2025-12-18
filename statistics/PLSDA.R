# Interactve code to perform PLSDA

library(mixOmics)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript plsda_analysis.R <counts.tsv> <pheno.tsv> <out_dir>")
}

counts_file <- args[1]
pheno_file  <- args[2]
out_dir     <- args[3]

if (!all(sapply(counts, is.numeric))) {
  stop("La table de comptage doit contenir uniquement des valeurs numériques.")
}

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}


## Read data
counts <- read.table(counts_file,header = TRUE, sep = "\t", stringsAsFactors = FALSE, row.names = 1
) 

df <- read.table(pheno_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
if (!all(c("phenos","Species") %in% colnames(df))){
  stop("le fichier des phénotypes doit contenir les colonnes 'phenos' et 'Species'")
}
phenos.names <- df$Species
phenos <- factor(df$phenos)
names(phenos) <- phenos.names

missing_in_counts <- setdiff(names(phenos), rownames(counts))

if (length(missing_in_counts) > 0) {
  stop(
    "Espèces présentes dans le fichier de phénotypes mais absentes de la table de comptage :\n",
    paste(missing_in_counts, collapse = ", ")
  )
}

# Réordonner le vecteur phénotype pour correspondre à la table de comptage
phenos <- phenos[rownames(counts)]


## Test PLSDA
res.plsda <- plsda(X = counts, Y = phenos)

png(
  filename = file.path(out_dir, "plsda_individuals.png"),
  width = 1600,
  height = 1600,
  res = 200
)
plotIndiv(res.plsda)
dev.off()
# On affiche nos espèces sur un graphe dont les axes sont les composantes qu'on a trouvées


best_family <- selectVar(res.plsda, comp=1)
# On récupère ici les familles triées de celle qui contribue le plus de la composante 1 à celle qui y contribue le moins
write.table(
  best_family$value,
  file = file.path(out_dir, "plsda_comp1_loadings.tsv"),
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

### Validation croisée

set.seed(123)
perf.plsda <- perf(res.plsda,
                   validation = "Mfold",
                   folds = 5,
                   nrepeat = 50)

write.table(
  perf.plsda$error.rate,
  file = file.path(out_dir, "plsda_error_rates.tsv"),
  sep = "\t",
  quote = FALSE
)

# Représentation graphique
png(
  filename = file.path(out_dir, "plsda_performance.png"),
  width = 1600,
  height = 1600,
  res = 200
)
plot(perf.plsda)
dev.off()

# Sauvegarde 
saveRDS(
  list(
    res.plsda = res.plsda,
    best_family = best_family,
    perf = perf.plsda
  ),
  file = file.path(out_dir, "plsda_objects.rds")
)

message("PLS-DA analysis completed successfully.")


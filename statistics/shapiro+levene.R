library(ggplot2)
library(car)

#Préparation des données
phenos <- read.table("species_pheno.tsv",
                     header = TRUE, sep = "\t", stringsAsFactors = FALSE)
families <- read.table("count_table_normalised_filtered_20.tsv",
                       header = TRUE, sep = "\t", stringsAsFactors = FALSE)
families <- families[match(phenos$Species, families$Species), ]
y_pheno <- factor(phenos$phenos)
fam_data <- families[, setdiff(colnames(families), "Species")]
fam_data[] <- lapply(fam_data, as.numeric)

#Comptage des catégories
familles_shapiro_non <- c()
familles_levene_non <- c()
familles_valide <- c()

for(i in seq_along(fam_data)){
  fam_name <- colnames(fam_data)[i]
  K <- fam_data[[i]]
  
  mod <- lm(K ~ y_pheno)
  res <- residuals(mod)
  
  p_shapiro <- shapiro.test(res)$p.value
  p_levene <- leveneTest(K ~ y_pheno)$`Pr(>F)`[1]
  
  if(!is.na(p_shapiro) && p_shapiro <= 0.05) familles_shapiro_non <- c(familles_shapiro_non, fam_name)
  if(!is.na(p_levene) && p_levene <= 0.05) familles_levene_non <- c(familles_levene_non, fam_name)
  if(!is.na(p_shapiro) && !is.na(p_levene) && p_shapiro > 0.05 && p_levene > 0.05) familles_valide <- c(familles_valide, fam_name)
}

# Préparer le tableau pour ggplot
total_fam <- ncol(fam_data)
df_plot <- data.frame(
  Category = c("Passent les 2 tests", "Échouent Levene", "Échouent Shapiro"),
  Count = c(length(familles_valide),
            length(familles_levene_non),
            length(familles_shapiro_non))
)
df_plot$Percent <- df_plot$Count / total_fam * 100

# Ordre des catégories
df_plot$Category <- factor(df_plot$Category, levels=c("Passent les 2 tests", "Échouent Levene", "Échouent Shapiro"))

ggplot(df_plot, aes(x=Category, y=Count, fill=Category)) +
  geom_bar(stat="identity") +
  geom_text(aes(label=paste0(Count, " (", round(Percent,1), "%)")), vjust=-0.5) +
  theme_minimal() +
  labs(title="Résumé des tests de normalité et d'homoscédasticité",
       y="Nombre de familles",
       x="Catégorie") +
  scale_fill_brewer(palette="Set2") +
  theme(legend.position="none",
        plot.title = element_text(hjust = 0.5))








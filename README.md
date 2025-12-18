# Projet 7 - M1S1 Bio-Informatique

## Détection d’adaptation convergente à la dessication chez les drosophiles

---

# Pipeline d’Analyse des Séquences et Phénotypes

Ce dépôt contient un ensemble de scripts pour le traitement de séquences orthologues, l’analyse de phénotypes (qualitatifs et quantitatifs), la reconstruction d’états ancestraux (ASR), et l’intégration avec l’outil Pelican pour la détection de sites sous sélection.

## Table des matières

- [Installation des dépendances](#installation-des-dépendances)
- [Scripts Python](#scripts-python)
- [Scripts Bash](#scripts-bash)
- [Scripts R](#scripts-r)
- [Exécution des pipelines](#exécution-des-pipelines)

---

## Installation des dépendances

Ce projet nécessite l’installation de dépendances système (via APT) et Python (via pip).

### Pelican

L'analyse de séquences orthologues nécessite l'installation de l'outil Pelican. Les informations relatives à son installation peuvent-être retrouvés sur le dépôt dédié :

https://gitlab.in2p3.fr/phoogle/pelican

### Dépendances système (APT)

Les paquets système nécessaires sont listés dans `apt-requirements.txt`.  
Pour les installer automatiquement :

```bash
xargs -a apt-requirements.txt sudo apt-get install -y
```

### Dépendances Python (pip)

Les dépendances Python sont listées dans `pip-requirements.txt`.  
Installez-les avec :

```bash
pip install -r pip-requirements.txt
```

### Dépendances R

Liste des dépendances R :

- ggplot2
- carData
- car
- BiocManager
- mixOmics
- phylolm
- ape

**Exemple d'installation :**

Lancez la commande suivante sur R :

```R
install.packages("<nom_du_package>")
```

---

## Scripts Python

### `sequence_processing.py`

Ce script filtre des fichiers de séquences pour ne conserver que les espèces d’intérêt, en supprimant les doublons et en harmonisant les noms. Il génère également des fichiers listant les espèces présentes dans chaque alignement filtré.

**Utilisation :**

```bash
python sequence_processing.py -s <dossier_sequences> -e <fichier_especes.csv>
```

- `<dossier_sequences>` : dossier contenant les fichiers de séquences à filtrer.
- `<fichier_especes.csv>` : fichier CSV listant les espèces d’intérêt (une par ligne, colonne 1).

---

### `tree_processing.py`

Ce script permet de prétraiter, élaguer, annoter et visualiser un arbre phylogénétique (format Newick), en fonction d’un fichier de phénotypes ou d’une liste d’espèces. Il peut également standardiser les noms des feuilles et exporter l’arbre annoté.

**Utilisation :**

```bash
python tree_processing.py -t <arbre.nwk> -p <phenotypes.csv/tsv> -o <arbre_sortie.nwk> [--annotate] [--internal] [--show-tree] [--filter-by <liste_especes>]
```

- `-t` : arbre phylogénétique d’entrée.
- `-p` : fichier de phénotypes sans header (CSV ou TSV).
- `-o` : chemin de sortie pour l’arbre traité.
- `--annotate` : ajoute les phénotypes aux feuilles.
- `--internal` : nomme les nœuds internes.
- `--show-tree` : affiche l’arbre.
- `--filter-by` : élagage selon une liste d’espèces.

---

### `quantitative_phenotypes.py`

Ce script extrait et structure les phénotypes quantitatifs à partir d’un fichier CSV, pour chaque espèce (valeurs femelle, mâle, moyenne). Il permet de choisir la valeur à extraire (femelle, mâle ou moyenne).

**Utilisation :**
À importer dans un script Python ou un notebook :

```python
from quantitative_phenotypes import quantiPheno, quantiPhenoChoice
dico = quantiPheno("fichier.csv", isheader=True)
choix = quantiPhenoChoice("fichier.csv", isheader=True, sexe="female")
```

---

### `processing_pelican_results.py`

Ce script permet d’analyser et de visualiser les résultats concaténés de Pelican, ainsi que d’extraire les meilleurs gènes associés aux familles d’intérêt.

#### Fonctionnalités principales

- **Visualisation** : Génère un graphique montrant le nombre cumulatif de familles et de gènes en fonction du nombre de sites analysés, ainsi que la distribution des p-values (échelle logarithmique).
- **Extraction** : Produit une liste des meilleurs gènes à partir des familles les plus fréquentes ou ayant les meilleures p-values, selon vos critères.

#### Utilisation

Le script propose deux sous-commandes : `plot` et `genes`.

**Générer un graphique de synthèse :**

Utilisez la sous-commande `plot` pour créer un graphique à partir d’un fichier de résultats Pelican concaténé et d’un fichier de mapping famille/gène.

Arguments principaux :

- `-i` ou `--input` : fichier de résultats Pelican concaténé (trié par p-value)
- `-m` ou `--mapping` : fichier TSV de correspondance famille/gène
- `-o` ou `--output` : nom du fichier image de sortie (par défaut : output.png)
- `-n` ou `--nsites` : nombre de sites à visualiser (défaut : 20 000)
- `-c` ou `--col` : indice de la colonne contenant la p-value (4 pour analyse quantitative, 5 pour analyse qualitative)

Exemple :

```
python processing_pelican_results.py plot -i concat_pelican.tsv -m fam_gene_mapping.tsv -o synthese.png -n 10000 -c 4
```

**Extraire les meilleurs gènes :**

Utilisez la sous-commande `genes` pour générer une liste des meilleurs gènes selon la fréquence ou la p-value.

Arguments principaux :

- `-i` ou `--input` : fichier de résultats Pelican concaténé (trié par p-value)
- `-m` ou `--mapping` : fichier TSV de correspondance famille/gène
- `-o` ou `--outname` : nom de base du fichier de sortie (dans le dossier freqgenes/)
- `-d` ou `--mode` : méthode de sélection des familles (`freq` pour fréquence, `pval` pour p-value)
- `-t` ou `--threshold` : nombre de meilleurs sites à considérer (0 = tous)
- `--top` : nombre de familles à garder (défaut : 50)
- `--pval-col` : indice de la colonne p-value (4 pour analyse quantitative, 5 pour analyse qualitative)

Exemple :

```
python processing_pelican_results.py genes -i concat_pelican.tsv -m fam_gene_mapping.tsv -o top_genes -d pval -t 100 --top 30 --pval-col 4
```

Le fichier de sortie sera créé dans le dossier `freqgenes/`.

---

### `count_table.py`

Ce script permet de construire et exporter un tableau de comptage des copies de gènes, par espèce et par famille, à partir d’un répertoire d’alignements multiples au format FASTA. Il identifie les espèces à partir des en-têtes, agrège le nombre de séquences par famille de gènes et produit un fichier TSV prêt à être utilisé dans des analyses comparatives ou statistiques.

**Utilisation :**

```bash
python count_table.py <input_dir> <output_table.tsv>
```

- `<input_dir>` : répertoire contenant les fichiers d’alignements multiples au format FASTA.
- `<output_table.tsv>` : fichier de sortie.

**Remarque :**
Le répertoire d'entrée ne doit contenir que des fichiers d'alignements. Les sous-répertoires sont ignorés.

---

### `execute_filter.py`

Ce script permet de filtrer et préparer un tableau de comptage de familles de gènes, en se limitant aux espèces d’intérêt et en appliquant un seuil minimal de présence par famille. Il génère également une visualisation sous forme d’histogramme cumulatif illustrant la proportion de familles de gènes en fonction du nombre d’espèces dans lesquelles elles sont présentes.

**Utilisation :**

```bash
python execute_filter.py -p <phenotype_file.tsv> -c <count_table.tsv> -m <nb_sp> -n <filtered_by_name.tsv> -s <filtered_by_nb_species.tsv> -o <hitogramme.png>
```

- `-p`, `--phenotypes` : fichier TSV contenant les phénotypes des espèces.
- `-c`, `--count_table` : tableau de comptage des familles de gènes.
- `-m`, `--nb_species` : seuil minimal du nombre d’espèces par famille de gènes (par défaut : 20).
- `-n`, `--output_filter_name` : fichier de sortie après filtrage selon les noms des espèces.
- `-s`, `--output_filter_nb_species` : fichier de sortie après filtrage selon le seuil du nombre d’espèces par famille.
- `-o`, `--phenotypes` : fichier de sortie correspondant à l’histogramme.

---

## Scripts Bash

### `asr.sh`

Ce script exécute la reconstruction d’états ancestraux (ASR) pour des phénotypes discrets à partir d’un arbre et d’un fichier de phénotypes. Il utilise un script Python pour élaguer l’arbre, puis PastML pour l’ASR, et enfin annote l’arbre avec les résultats.

**Utilisation :**

```bash
./asr.sh <arbre.nwk> <phenotypes.csv>
```

- `<arbre.nwk>` : arbre phylogénétique.
- `<phenotypes.csv>` : fichier de phénotypes.

---

### `pelican-quali.sh`

Pipeline complet pour l’analyse qualitative :

1. Filtre les séquences selon les espèces d’intérêt.
2. Lance la reconstruction d’états ancestraux (ASR) via `asr.sh`.
3. Elague et annote les arbres pour chaque alignement.
4. Lance Pelican en mode discret sur chaque alignement.

**Utilisation :**

```bash
./pelican-quali.sh <dossier_sequences> <fichier_especes.csv> <arbre.nwk>
```

**Remarque**
Le dossier des séquences doit se trouver à la racine du projet et tous les fichiers donnés par un chemin relatif. Aussi, les phénotypes doivent être fournis dans un fichier CSV/TSV sans header.

---

### `pelican-quanti.sh`

Pipeline complet pour l’analyse quantitative :

1. Filtre les séquences selon les espèces d’intérêt.
2. Elague et annote l’arbre avec les phénotypes quantitatifs.
3. Lance la reconstruction d’états ancestraux (ASR) continue via R.
4. Elague et annote les arbres pour chaque alignement.
5. Lance Pelican en mode continu sur chaque alignement.

**Utilisation :**

```bash
./pelican-quanti.sh <dossier_sequences> <fichier_especes.csv> <arbre.nwk>
```

**Remarque**
Le dossier des séquences doit se trouver à la racine du projet et tous les fichiers donnés par un chemin relatif. Aussi, les phénotypes doivent être founris dans un fichier CSV/TSV sans header.

---

### `concat_results.sh`

Concatène les résultats Pelican de plusieurs alignements, filtre selon certains critères, puis trie le résultat par p-value.

**Utilisation :**

```bash
./concat_results.sh <chemin_vers_dossiers_pelican>
```

---

### `approche_paralogue.sh`

Pipeline complet pour l’analyse des familles de gènes :

1. Élagage et annotation de l’arbre phylogénétique.
2. Génération du tableau de comptage des copies de gènes par espèce et par famille à partir des alignements FASTA.
3. Filtrage du tableau de comptage selon les espèces d’intérêt et un seuil minimal de présence par famille.
4. Application d’un modèle linéaire phylogénétique pour tester l’association entre familles de gènes et phénotypes.
5. Vérification des conditions statistiques (normalité et homoscédasticité) des données.
6. Tests d’association présence/absence (Fisher) et de comparaison de distributions (Wilcoxon) entre groupes phénotypiques.
7. Analyse multivariée complémentaire (PLS-DA).

**Utilisation :**

```bash
./approche_paralogue.sh <sequences_dir> <phenotypes_file> <tree_file>
```

- `<sequences_dir>` : répertoire contenant les fichiers d’alignements multiples au format FASTA.
- `<phenotypes.tsv>` : fichier de phénotypes au format CSV/TSV sans header.
- `<tree_file>` : arbre phylogénétique des espèces.

---

## Scripts R

### `continuous_asr.R`

Ce script réalise la reconstruction d’états ancestraux pour des phénotypes quantitatifs (valeurs continues) à partir d’un arbre et d’un fichier de phénotypes. Il exporte les résultats pour intégration dans le pipeline Pelican.

**Utilisation :**

```bash
Rscript continuous_asr.R
```

Les chemins d’entrée/sortie sont définis en début de script. Le script se veut d'être inclu dans les script de pipeline complet, où le chemins des fichiers ne pose pas d'ambiguité.

---

### `shapiro+levene.R`

Ce script évalue la normalité des résidus et l’homoscédasticité pour des familles de gènes à partir d’un tableau de comptage et d’un fichier de phénotypes. Il classe les familles selon leur conformité à ces conditions et produit un graphique récapitulatif illustrant les proportions de familles passant ou échouant chaque test.

**Utilisation :**

```bash
Rscript shapiro+levene.R <families_file.tsv> <phenos_file.tsv> <output_dir>
```

- `<families_file.tsv>` : tableau de comptage des familles de gènes (format TSV) contenant obligatoirement une colonne `Species`.
- `<phenos_file.tsv>` : fichier des phénotypes des espèces (format TSV) contenant obligatoirement les colonnes `species` et `phenotype`.
- `<output_dir>` : rèpertoire de sortie.

---

### `wilcoxon.R`

Ce script effectue une comparaison des familles de gènes entre deux groupes phénotypiques à l’aide du test de Wilcoxon. Il exporte les p-values brutes et ajustées ainsi qu’un tableau récapitulatif, et génère des histogrammes des p-values pour une intégration dans le pipeline d’analyse.

**Utilisation :**

```bash
Rscript wilcoxon.R <families_file.tsv> <phenos_file.tsv> <output_dir>
```

- `<families_file.tsv>` : tableau de comptage des familles de gènes (format TSV).
- `<phenos_file.tsv>` : fichier des phénotypes des espèces (format TSV) contenant obligatoirement les colonnes `species` et `phenotype`.
- `<output_dir>` : rèpertoire de sortie.

---

### `fisher.R`

Ce script teste l’association entre la présence/absence de familles de gènes et un phénotype binaire à l’aide du test exact de Fisher. Il génère un tableau de résultats comprenant p-values, odds ratios et p-values ajustées, et produit des histogrammes pour visualiser la distribution des p-values avant et après correction pour tests multiples.

**Utilisation :**

```bash
Rscript fisher.R <families_file.tsv> <phenos_file.tsv> <output_dir>
```

- `<families_file.tsv>` : tableau de comptage des familles de gènes (format TSV).
- `<phenos_file.tsv>` : fichier des phénotypes des espèces (format TSV).
- `<output_dir>` : rèpertoire de sortie.

---

### `phylolm_transformation.R`

Ce script teste l’association entre le nombre de copies de familles de gènes et un phénotype à l’aide d’un modèle linéaire phylogénétique. Il contrôle la normalité des résidus, ajuste les p-values pour tests multiples, et exporte les résultats ainsi que des visualisations diagnostiques pour intégration dans le pipeline d’analyse.

**Utilisation :**

```bash
Rscript phylolm_analysis.R <counts.tsv> <tree.nhx> <pheno.tsv> <out_dir>
```

- `<counts.tsv>` : tableau de comptage des familles de gènes (format TSV).
- `<tree.nhx>` : arbre phylogénétique des espèces (format Newick/NHX).
- `<pheno.tsv>` : fichier des phénotypes (format TSV) contenant obligatoirement les colonnes `species` et `phenotype`.
- `<out_dir>` : rèpertoire de sortie.

---

### `PLSDA.R`

Ce script réalise une analyse PLS-DA afin d’identifier les familles de gènes discriminantes associées à un phénotype qualitatif. La méthode maximise la covariance entre le phénotype et les données de comptage, sans prendre en compte la phylogénie. Le script inclut une validation croisée pour évaluer les performances du modèle, génère des visualisations des individus, extrait les variables les plus contributives à la première composante et sauvegarde l’ensemble des résultats.

**Utilisation :**

```bash
Rscript PLSDA.R <counts.tsv> <pheno.tsv> <out_dir>
```

- `<counts.tsv>` : tableau de comptage des familles de gènes (format TSV).
- `<pheno.tsv>` : fichier des phénotypes (format TSV) contenant obligatoirement les colonnes "species" (noms des espèces) et "phenotype" (phénotype associé).
- `<out_dir>` : rèpertoire de sortie.

## Exécution des pipelines

- Pour une analyse qualitative (phénotypes discrets) :  
  Utilisez `pelican-quali.sh` avec vos dossiers de séquences, fichier d’espèces et arbre.
- Pour une analyse quantitative (phénotypes continus) :  
  Utilisez `pelican-quanti.sh` avec les mêmes paramètres.
- Pour une analyse des familles de gènes :  
  Utilisez `approche_paralogue.sh` avec un dossier contenant les séquences, un fichier d’espèces et l'arbre phylogénétique.

---

## Equipe

- **Etudiants** :
  - ALIOUAT Yasmine - yasmine.aliouat@etu.univ-lyon1.fr
  - BIRAFANE Jomanah - jomanah.birafane@etu.univ-lyon1.fr
  - DENIAU Martin - martin.deniau@etu.univ-lyon1.fr
  - DEQUINCEY Louis - louis.dequincey@etu.univ-lyon1.fr
- **Maîtres d'Ouvrage** :
  - BOUSSAU Bastien (LBBE) - bastien.boussau@univ-lyon1.fr
  - GERENTON Pierre (LBBE) - pierre.gerenton@univ-lyon1.fr
  - HAUDRY Annabelle (LBBE) - annabelle.haudry@univ-lyon1.fr
- **Responsable Pédagogique** :
  - GUEGUEN Laurent - laurent.gueguen@univ-lyon1.fr

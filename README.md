# Projet 7 - M1S1 Bio-Informatique

## Détection d’adaptation convergente à la dessication chez les drosophiles

---

# Pipeline d’Analyse des Séquences et Phénotypes

Ce dépôt contient un ensemble de scripts pour le traitement de séquences orthologues, l’analyse de phénotypes (qualitatifs et quantitatifs), la reconstruction d’états ancestraux (ASR), et l’intégration avec l’outil Pelican pour la détection de sites sous sélection.

## Table des matières

- [Installation des dépendances](#installation-des-dépendances)
- [Scripts Python](#scripts-python)
- [Scripts Bash](#scripts-bash)
- [Script R](#script-r)
- [Exécution des pipelines](#exécution-des-pipelines)

---

## Installation des dépendances

Ce projet nécessite l’installation de dépendances système (via APT) et Python (via pip).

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
- `-p` : fichier de phénotypes (CSV ou TSV).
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
Le dossier des séquences doit se trouver à la racine du projet et tous les fichiers donnés par un chemin relatif.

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
Le dossier des séquences doit se trouver à la racine du projet et tous les fichiers donnés par un chemin relatif.

---

### `concat_results.sh`

Concatène les résultats Pelican de plusieurs alignements, filtre selon certains critères, puis trie le résultat par p-value.

**Utilisation :**

```bash
./concat_results.sh <chemin_vers_dossiers_pelican>
```

---

## Script R

### `continuous_asr.R`

Ce script réalise la reconstruction d’états ancestraux pour des phénotypes quantitatifs (valeurs continues) à partir d’un arbre et d’un fichier de phénotypes. Il exporte les résultats pour intégration dans le pipeline Pelican.

**Utilisation :**

```bash
Rscript continuous_asr.R
```

Les chemins d’entrée/sortie sont définis en début de script. Le script se veut d'être inclu dans les script de pipeline complet, où le chemins des fichiers ne pose pas d'ambiguité.

---

## Exécution des pipelines

- Pour une analyse qualitative (phénotypes discrets) :  
  Utilisez `pelican-quali.sh` avec vos dossiers de séquences, fichier d’espèces et arbre.
- Pour une analyse quantitative (phénotypes continus) :  
  Utilisez `pelican-quanti.sh` avec les mêmes paramètres.

---

## Equipe

- **Etudiants** :
  - ALIOUAT Yasmine - yasmine.aliouat@etu.univ-lyon1.fr
  - BIRAFANE Jomanah - jomanah.birafane@etu.univ-lyon1.fr
  - DENIAU Martin - martin.deniau@etu.univ-lyon1.fr
  - DEQUINCEY Louis - louis.dequincey@etu.univ-lyon1.fr
- **Maîtres d'Ouvrage** :
  - BOUSSEAU Bastien (LBBE) - bastien.boussau@univ-lyon1.fr
  - GERENTON Pierre (LBBE) - pierre.gerenton@univ-lyon1.fr
  - HAUDRY Annabelle (LBBE) - annabelle.haudry@univ-lyon1.fr
- **Responsable Pédagogique** :
  - GUEGUEN Laurent - laurent.gueguen@univ-lyon1.fr

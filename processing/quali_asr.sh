#!/bin/bash

# Usage: ./asr.sh <tree_file> <phenotype_file>

# Check du nombre d'arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <tree_file> <phenotype_file>"
    exit 1
fi

TREE_FILE="$1"
PHENO_FILE="$2"

# Check que les fichiers d'entrée existent
if [ ! -f "$TREE_FILE" ]; then
    echo "Error: Tree file '$TREE_FILE' not found!"
    exit 1
fi

if [ ! -f "$PHENO_FILE" ]; then
    echo "Error: Phenotype file '$PHENO_FILE' not found!"
    exit 1
fi

# Elagage de l'arbre
python processing/tree_processing.py -t "$TREE_FILE" -p $PHENO_FILE -o pruned_tree.nwk --annotate
if [ $? -ne 0 ]; then
    echo "Error: Tree pruning failed."
    exit 1
fi

echo 'id,state' > standardized_phenotypes_with_header.csv && cat standardized_phenotypes.csv >> standardized_phenotypes_with_header.csv

# ASR avec PASTML : sortie -> fichier csv avec les phénotypes imputés
pastml --tree pruned_tree.nwk --data standardized_phenotypes_with_header.csv --columns state --prediction_method MAP -o asr_results.tsv --data_sep ,
if [ $? -ne 0 ]; then
    echo "Error: PastML failed."
    exit 1
fi

# Annotation de l'arbre avec les résultats de l'ASR
python processing/tree_processing.py -t pruned_tree.nwk -p asr_results.tsv -o asr_tree.nhx --annotate --internal
if [ $? -ne 0 ]; then
    echo "Error: Annotation failed."
    exit 1
fi

echo "ASR exécutée avec succès."


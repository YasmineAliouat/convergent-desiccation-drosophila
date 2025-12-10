#!/bin/bash

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <sequences_dir> <species_file.csv> <tree_file>"
    exit 1
fi

SEQUENCES=$1
ESPECES=$2
TREE=$3

if [[ ! -d "$SEQUENCES" ]]; then
    echo "Error: Directory '$SEQUENCES' does not exist."
    exit 2
fi
if [[ ! -f "$ESPECES" ]]; then
    echo "Error: File '$ESPECES' does not exist."
    exit 3
fi
if [[ ! -f "$TREE" ]]; then
    echo "Error: File '$TREE' does not exist."
    exit 4
fi

python processing/sequence_processing.py -s $SEQUENCES -e $ESPECES

python processing/tree_processing.py -t root_droso_MF_for_publication -p filtered_resistances_drosophiles.csv -o quanti_pruned.nwk --internal --annotate

Rscript processing/continuous_asr.R

if [ ! -d pruned_trees ]; then
  mkdir pruned_trees/
fi

if [ ! -d pelican_results ]; then
  mkdir pelican_results/
fi

files_to_process=$(ls "$SEQUENCES" | wc -l)

csv_no_ext=$(basename "$ESPECES" .csv)

for file in "$SEQUENCES"/*; do
  file_no_ext=$(basename "$file" .fasta)
  if [ ! -d "pelican_quanti_results/results_${file_no_ext}" ]; then
    python processing/tree_processing.py -t quanti_pruned.nwk -p "results/asr_results.tsv" -f "species_list_filtered_${SEQUENCES}_${csv_no_ext}/list_filtered_${file##*/}" --annotate -o "pruned_trees/tree_${file##*/}"
    pelican scan continuous --alignment "filtered_${SEQUENCES}_${csv_no_ext}/filtered_${file##*/}" --alphabet AA --tree "pruned_trees/tree_${file##*/}" -o "pelican_quanti_results/results_${file_no_ext}"
    count=$(ls pelicant_results | wc -l)#
    echo "${count} / ${files_to_process}"
  fi
done



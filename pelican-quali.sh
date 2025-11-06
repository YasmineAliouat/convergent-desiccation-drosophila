#!/bin/bash

SEQUENCES=$1
ESPECES=$2
TREE=$3

python processing/sequence_processing.py -s $SEQUENCES -e $ESPECES

./asr.sh $TREE $ESPECES

if [ ! -d pruned_trees ]; then
  mkdir pruned_trees/
fi

csv_no_ext=$(basename "$ESPECES" .csv)

for file in "$SEQUENCES"/*; do
  python processing/tree_processing.py -t asr_tree.nhx -p "asr_results.tsv" -f "species_list_filtered_${SEQUENCES}_${csv_no_ext}/list_filtered_${file##*/}" --annotate -o "pruned_trees/tree_${file##*/}"
done



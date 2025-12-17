#!/bin/bash

if [[ $# -ne 3 ]]; then
    echo "Usage: $0 <sequences_dir> <phenotypes.tsv> <tree_file>"
    exit 1
fi

SEQUENCES=$1
PHENO=$2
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

python processing/tree_processing.py -t $TREE -p $ESPECES -o pruned_para_tree.nwk --annotate
echo "Pruned tree."

python count_table/count_table.py $SEQUENCES count_table.tsv
echo "Generated Count Table."

python filters/execute_filter.py --phenotypes $PHENO --count_table count_table.tsv --nb_species 20 --output_filter_name filtered_names.tsv --output_hist hist_nb_species.png --output_filter_nb_species filtered_final.tsv
echo "Filtered Count Table."

Rscript phylolm_transformation.R filtered_final.tsv $TREE $PHENO para_results/ 

Rscript shapiro+levene.R filtered_final.tsv $TREE $PHENO para_results/ 

Rscript fisher.R filtered_final.tsv $TREE $PHENO para_results/ 

Rscript wilcoxon.R filtered_final.tsv $TREE $PHENO para_results/

Rscript PLSDA.R filtered_final.tsv $TREE $PHENO para_results/ 

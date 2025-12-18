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
if [[ ! -f "$PHENO" ]]; then
    echo "Error: File '$PHENO' does not exist."
    exit 3
fi
if [[ ! -f "$TREE" ]]; then
    echo "Error: File '$TREE' does not exist."
    exit 4
fi

python processing/tree_processing.py -t $TREE -p $PHENO -o pruned_para_tree.nwk --annotate
echo "Pruned tree."

PHENO='standardized_phenotypes.csv'

python count_table/count_table.py $SEQUENCES count_table.tsv
echo "Generated Count Table."

python filters/execute_filter.py --phenotypes $PHENO --count_table count_table.tsv --nb_species 20 --output_filter_name filtered_names.tsv --output_hist hist_nb_species.png --output_filter_nb_species filtered_final.tsv
echo "Filtered Count Table."

echo "Species,phenos" > ".tmp" && cat $PHENO >> ".tmp"
sed -i 's/,/\t/g' ".tmp"
Rscript statistics/phylolm_transformation.R filtered_final.tsv $TREE .tmp para_results/ 

Rscript statistics/shapiro+levene.R filtered_final.tsv $TREE .tmp para_results/ 

Rscript statistics/fisher.R filtered_final.tsv $TREE .tmp para_results/ 

Rscript statistics/wilcoxon.R filtered_final.tsv $TREE .tmp para_results/

Rscript statistics/PLSDA.R filtered_final.tsv $TREE .tmp para_results/ 


import argparse
from filter_by_name import *
from final_filter_and_hist import *


def main():
    parser=argparse.ArgumentParser(description="Exécution des filtres sur le tableau de comptage")

    # fichiers d'entrée
    parser.add_argument("--phenotypes", "-p", required=True, help="Fichier TSV contenant les phénotypes des espèces")
    parser.add_argument("--count_table", "-c", required=True, help="Tableau de comptage")
    
    # paramètres
    parser.add_argument("--nb_species", "-m", type=int, default=20, help="Seuil du nombre d'espèces par famille de gènes")

    # fichiers de sortie
    parser.add_argument("--output_filter_name", "-n", required=True, help="Fichier de sortie du filtre selon les noms des espèces")
    parser.add_argument("--output_filter_nb_species", "-s", required=True, help="Fichier de sortie du filtre selon le seuil du nombre d'espèce par famille")
    parser.add_argument("--output_hist", "-o", required=True, help="Histogramme du nombre d'espèces par famille")

    args=parser.parse_args()

    filter_by_name_and_normalised(args.phenotypes, args.count_table, args.output_filter_name)
    plot_hist(args.output_filter_name, args.output_hist)
    filter_by_nb_species(args.output_filter_name, args.output_filter_nb_species,args.nb_species)


if __name__=="__main__":
    main()

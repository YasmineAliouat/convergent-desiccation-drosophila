import argparse
from table_count import table_count

def main ():
    parser=argparse.ArgumentParser(
        prog="Tableau de comptage",
        description="Génère un tableau de comptage au format tsv à partir d'un répertoire contenant uniquement des alignements multiples au format Fasta."
    )

    parser.add_argument("input_dir", help="Chemin vers le répertoire contenant les fichiers d'alignements multiples au format FASTA.")
    parser.add_argument("output_file", help="Chemin vers le fichier tsv de sortie")
    args=parser.parse_args()
    table_count(args.input_dir, args.output_file)
    
if __name__ == "__main__":
    main()
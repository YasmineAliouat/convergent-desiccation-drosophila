import os
import pandas as pd
import re
import argparse

def extract_id_species(directory:str)->list:
	"""
	Extrait tout les noms d'espèces des fichiers.
	"""
	all_files=os.listdir(directory)
	sorted_files = sorted(all_files) # Tri des fichiers pour garantir un ordre reproductible.
	id_species=[]
	for file in sorted_files:
		with open(f"{directory}/{file}") as f:
			for line in f:
				if line.startswith(">"): # Les lignes commençant par '>' correspondent aux entêtes FASTA.
					id_species.append(extract_species_name(line))
						
	return id_species

def extract_species_name(line:str)->str:
	"""
	Extrait le nom de l'espèce de l'entête des séquences.
	"""
	if line.startswith(">FB"): # Cas particulier des entêtes commençant par '>FB' 
		line_space = line.split(" ")
		contig_id=line_space[2].split(":")
		species=contig_id[1].split("_")
		return species[0]
	else : 
		line_underscore = line.split("_")
		species=line_underscore[0].split("|")
		return species[0][1:] # Retourne le nom de l'espèce sans le ">"

def count_copy_for_one_family(files:str,species:list)-> dict :
	"""
	Crée un dictionnaire qui associe le nombre de copies de gène à chaque espèce.
	"""
	copy_count={}
	for specie in species:
		copy_count[specie]=0 # Initialisation du compteur de copies à 0 pour chaque espèce.
	with open (files) as f:
		for line in f: # Parcourt chaque ligne du fichier, et compte combien de fois chaque espèce apparait.
			if line.startswith(">"): # Se base uniquement sur les entêtes.
				my_species=extract_species_name(line) # Récupère le nom de l'espèce.
				if my_species in copy_count:
					copy_count[my_species]+=1
	return copy_count

def from_dict_to_table(count_dict: dict, tsv_table: str, list_files:list[str]):
    """
    Fonction qui transforme le dictionnaire de comptage en tableau tsv.
    """
    family_names = [f.replace("_nuc","") for f in list_files] # Récupére les noms des familles de gènes sans le "nuc_".
    data = pd.DataFrame.from_dict(count_dict, orient="index")
    data.index.name= "Species"
    data.columns=family_names
    data.to_csv(tsv_table, sep="\t", index=True) # Écriture du tableau final au format TSV
    return tsv_table

def table_count(directory:str,file_result:str):
	"""
	Construit un tableau du nombre de copies de gènes par espèce et par famille.
	Pour chaque fichier du répertoire (correspondant chacun à une famille de gènes),
	la fonction compte le nombre de copies présentes pour chaque espèce.
    Les résultats sont stockés dans un dictionnaire puis exportés dans un
    fichier TSV.
	Ce dictionnaire intermédiaire a pour clé le nom de l'espèce et pour valeur une 
	liste avec le nombre de copies pour chaque famille de gènes.
	Exemple:
	{'guanche': [1, 0,...], 'obscura': [1, 0,...], 'Dmiranda': [2, 0,...], 'madeirensis': [3, 7,...]}
	"""
	species=extract_id_species(directory) 
	dict_count={}
	for s in species:
		dict_count[s]=[] # Initialisation du dictionnaire final avec une liste par espèce.
	all_files=os.listdir(directory)
	sorted_files = sorted(all_files) # Tri des fichiers pour garantir l'ordre des familles dans le tableau final.
	for fname in sorted_files: # Compte pour chaque fichier le nombre de copies qu'on trouve de chaque espèce.
		if os.path.isdir(f"{directory}/{fname}"): # Ignorer les sous-répertoires
			print(f"Skipped {directory}/{fname} : Is a directory.")
		else :
			copy_species=count_copy_for_one_family(f"{directory}/{fname}",species)
			for s_name in copy_species: # Ajoute la valeur trouvée au dictionnaire final.
				dict_count[s_name].append(copy_species[s_name])

	return from_dict_to_table(dict_count, file_result,sorted_files) # conversion en fichier tsv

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


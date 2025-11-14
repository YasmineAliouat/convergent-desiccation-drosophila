import os
import pandas as pd
import re

def extract_number(name):
    match = re.search(r"FAM(\d+)", name)
    return int(match.group(1))


sorted_files = sorted(all_files, key=extract_number)

def extract_id_species(directory:str)->list:
	"""
	extrait tout les noms d'espèces des fichiers
	"""
	all_files=os.listdir(directory)
	sorted_files = sorted(all_files, key=extract_number)
	id_species=[]
	for file in sorted_files:
		with open(f"{directory}/{file}") as fil:
			for line in fil:
				if line.startswith(">"): #extrait les entêtes uniquement
					id_species.append(extract_species_name(line))
						
	return id_species

def extract_species_name(line:str):
	"""
	extrait le nom de l'espèce de l'entête des séquences
	"""
	if line.startswith(">FB"):
		line_space = line.split(" ")
		contig_id=line_space[2].split(":")
		species=contig_id[1].split("_")
		return species[0]
	else : 
		line_underscore = line.split("_")
		species=line_underscore[0].split("|")
		return species[0][1:] #retourne le nom de l'espèce sans le ">"

def count_copy_for_one_family(files:str,species:list)-> dict :
	"""
	crée un dictionnaire qui associe le nombre de copie de gène à chaque espèce
	"""
	copy_count={}
	for specie in species:
		copy_count[specie]=0
	with open (files) as fil:
		for line in fil: #parcourt chaque ligne du fichier, et compte combien de fois chaque espèce apparait
			if line.startswith(">"): #extrait uniquement les entêtes
				my_species=extract_species_name(line) #récupère le nom de l'espèce
				if my_species in copy_count:
					copy_count[my_species]+=1
	return copy_count

def from_dict_to_table(count_dict: dict, data_folder: str, tsv_table: str):
    """
    Fonction qui transforme le dictionnaire de comtage en tableau tsv
    """
    family_names = sorted([f.replace("_nuc","") for f in os.listdir(data_folder)]) #Récupérer les noms des familles de gènes sans le "nuc_"
    data = pd.DataFrame.from_dict(count_dict, orient="index")
    data.index.name= "Species"
    data.columns=family_names
    data.to_csv(tsv_table, sep="\t", index=True)
    return tsv_table

def table_count(directory:str,file_result):
	"""
	crée un dictionnaire ayant pour clé le nom de l'espèce et pour valeur une 
	liste avec le nombre de copie pour chaque famille de gène
	Exemple:
	{'guanche': [1, 0,...], 'obscura': [1, 0,...], 'Dmiranda': [2, 0,...], 'madeirensis': [3, 7,...]}
	"""
	species=extract_id_species(directory)
	dict_count={}
	for specie in species:
		dict_count[specie]=[]
	all_files=os.listdir(directory)
	for fname in all_files: #compte pour chaque fichier le nombre de copie qu'on trouve de chaque espèce
		if os.path.isdir(f"{directory}/{fname}"):
			print(f"Skipped {directory}/{fname} : Is a directory.")
		else :
			copy_species=count_copy_for_one_family(f"{directory}/{fname}",species)
			for specie_name in copy_species: #ajoute la valeur trouvée au dictionnaire final
				dict_count[specie_name].append(copy_species[specie_name])

	return from_dict_to_table(dict_count,directory, file_result)




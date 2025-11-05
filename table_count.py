import os
import pandas as pd

def extract_species_name(line_file:str):
	"""
	extrait le nom de l'espèce de l'entête des séquences
	"""
	header=line_file.split("_")
	species_name=header[0][1:] #récupère le nom de l'espèce et supprime le ">"
	return species_name

def extract_species(files_xlsx:str)->dict:
	"""
	à partir d'un fichier xlsx on extrait uniquement les espèces dont on dispose du phénotype
	"""
	catExcel =pd.read_excel(files_xlsx,header=1)
	species_pheno_tab=catExcel[["Espèces ","Dessication "]]
	species_pheno_tab=species_pheno_tab[species_pheno_tab["Dessication "].notna()]
	species_pheno_dict = dict(zip(species_pheno_tab["Espèces "], species_pheno_tab["Dessication "]))
	return species_pheno_dict

def extract_id_species(directory:str)->list:
	"""
	extrait tout les noms d'espèces des fichiers
	"""
	all_files=os.listdir(directory)
	id_species=[]
	for file in all_files:
		with open(f"{directory}/{file}") as fil:
			for line in fil:
				if line.startswith(">"): #extrait les entêtes uniquement
					line_space = line.split(" ")
					line_underscore = line_space[0].split("_")
					line_pipe=line_underscore[0].split("|")
					id_species.append(line_pipe[0][1:]) #extrait le nom de l'espèce sans le ">"
	return id_species
						
def count_copy_for_one_family(files:str,species:list)-> dict :
	"""
	pour chaque fichier, crée un dictionnaire qui associe le nombre de copie de gène à chaque espèce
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

def table_count(directory:str,file_result:str):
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
		copy_species=count_copy_for_one_family(f"{directory}/{fname}",species)
		for specie_name in copy_species: #ajoute la valeur trouvée au dictionnaire final
			dict_count[specie_name].append(copy_species[specie_name])
	return from_dict_to_table(dict_count, directory,file_result)


def count_by_pheno(directory:str,species_pheno:dict):
	"""
	Parcourt tous les fichiers d'un répertoire et compte, pour chaque famille (fichier),
	le nombre de copies de gènes appartenant à des espèces résistantes R ou sensibles S.
	Retourne un dictionnaire ayant pour clé le nom du fichier et pour valeur un autre dictionnaire
	associant à chaque phénotype R ou S une liste de nombre de copie. 
	L'information sur le nom de l'espèce est perdue dans le dictionnaire final.
	Exemple :
	{'fam1': {'R': [1, 1, 0], 'S': [2, 0, 0]}, 'fam2': {'R': [0, 0, 0], 'S': [0, 1, 1]}}
	"""

	all_files=os.listdir(directory)
	species=list(species_pheno.keys())
	family_count_copy={}
	for fname in all_files:
		fam_name=fname.split("_")
		fam_name=fam_name[0] #extraction de l'ID de la famille
		family_count_copy[fam_name]={"R":[],"S":[]}

		count_copy_species = count_copy_for_one_family(f"{directory}/{fname}",species) #compte pour chaque fichier le nombre de copie de chaque espèce
		for species_name in count_copy_species: #ajoute le nombre de copie en regroupant par phénotype 
			if species_pheno[species_name]=="R":
				family_count_copy[fam_name]["R"].append(count_copy_species[species_name])
			elif species_pheno[species_name]=="S":
				family_count_copy[fam_name]["S"].append(count_copy_species[species_name])
	return family_count_copy

def check_name_species(directory:str,species_pheno:dict):
	"""
	vérifie que les noms des espèces sont les mêmes entre les fichiers et le document que nous avons
	"""
	all_files=os.listdir(directory)
	line_entete=0
	stranger_species=[]
	for file in all_files:
		with open (f"{directory}/{file}") as fil:
			for line in fil:
				if line.startswith(">"):
					name=extract_species_name(line)
					if name not in species_pheno and name not in stranger_species:
						stranger_species.append(name)
	return stranger_species



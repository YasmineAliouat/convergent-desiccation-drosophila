import pandas as pd


ABBREVIATIONS = {
    "ana": "ananassae",
    "ere": "erecta",
    "gri": "grimshawi",
    "moj": "mojavensis",
    "per": "persimilis",
    "pse": "pseudoobscura",
    "sec": "sechellia",
    "sim": "simulans",
    "vir": "virilis",
    "yak": "yakuba",
    "wil": "willistoni",
}

NICKNAMES = {
    "BDGP6": "melanogaster",
    "me07rcatorum": "mercatorum",
    "paulistrom": "paulistorum",
    "pstakahashi": "pseudotakahashi",
}


def clean_name(name,list_species):
	""" 
	Fais la correspondance entre les noms des espèces des deux fichiers
	"""
	if name in list_species:
		return name
	if name in ABBREVIATIONS :
		return ABBREVIATIONS[name]
	if name in NICKNAMES :
		return NICKNAMES[name]
	return None

def filter_by_name (species_pheno:str, count_table:str, filtered_count_table:str):

	"""
	Création d'un nouveau fichier filtered
    Conservation des espèces d'intérêt
    Suppression des doublons d'espèce (sources internes priorisées)
	"""
	count=pd.read_csv(count_table, sep="\t",header=0)
	species_pheno=pd.read_csv(species_pheno, sep="\t", header=None)
	col_count=count.columns[0] # nom de la colonne contenant les espèces
	col_pheno=species_pheno.columns[0]
	species_name=species_pheno[col_pheno].tolist()
	keep_species=set()
	d_species=[]

	for s in count[col_count]:
		if s[0] not in "Dd": 
			name=clean_name(s,species_name)
			if name is not None : 
				keep_species.add(s)
		else :
			d_species.append(s)
	for ds in d_species : 
		name_d=clean_name(ds[1:],species_name)
		if name_d is not None and name_d not in keep_species: 
			keep_species.add(ds)
	filtered_count =count[count[col_count].isin(keep_species)]
	filtered_count.columns = count.columns
	filtered_count.to_csv(filtered_count_table, sep="\t", index=False, header=True)

def order_count(species_pheno:str,filtered_count_table:str,order_species_pheno:str):
	"""
	"""

	count=pd.read_csv(filtered_count_table, sep="\t",header=0)
	sp=pd.read_csv(species_pheno, sep="\t", header=None)
	col_sp=sp.columns[0]
	col_count=count.columns[0]
	species_name=sp[col_sp].tolist()
	rows=[]
	for s in count[col_count]:
		if s[0] not in "Dd":
			name=clean_name(s,species_name)
		else :
			name=clean_name(s[1:],species_name)
		for index,s2 in sp[col_sp].items():
			if s2==name:
				rows.append(sp.loc[index])
	df=pd.DataFrame(rows)
	df.to_csv(order_species_pheno,sep="\t", index=False, header=False)


#problème avec ces deux dernières fonction: redondant, je vais prendre la première partie de mes codes et la mettre dans une fonction à part


def normalize_table(count_table: str, species_pheno: str, output_file: str):
    """
    Remplace les noms d'espèces par leur version normalisée
    """

    count = pd.read_csv(count_table, sep="\t", header=0)
    sp = pd.read_csv(species_pheno, sep="\t", header=None)
    species_list = sp[sp.columns[0]].tolist()

    col = count.columns[0]  # colonne contenant les noms d'espèces

    new_names = []
    for name in count[col]:

        if name[0] in "dDSZ":
            name_clean = name[1:]
        else:
            name_clean = name

        normalized = clean_name(name_clean, species_list)

        new_names.append(normalized)

    
    count[col] = new_names 

    count.to_csv(output_file, sep="\t", index=False)

    return count
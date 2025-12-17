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
	"pbipectinata":"parabipectinata",
	"psaltans":"prosaltans"
}


def clean_name(name:str,list_species:str)->str:
	""" 
	Transforme un nom d'espèce en sa version normalisée
	"""
	if name in list_species:
		return name
	if name in ABBREVIATIONS :
		return ABBREVIATIONS[name]
	if name in NICKNAMES :
		return NICKNAMES[name]
	return None

def filter_by_name_and_normalised(species_pheno:str, count_table:str, filtered_count_table:str):

	"""
	Création d'un nouveau fichier filtered
   	Conservation des espèces d'intérêt
    	Suppression des doublons d'espèce (sources internes priorisées)
	Normalisation des noms
	"""
	count=pd.read_csv(count_table, sep="\t",header=0)
	species_pheno=pd.read_csv(species_pheno, sep="\t", usecols=[0],header=None)
	col_count=count.columns[0] # nom de la colonne contenant les espèces
	col_pheno=species_pheno.columns[0]
	species_name=species_pheno[col_pheno].tolist() # liste avec tout les noms d'espèces pour lesquels on dispose d'un phénotype
	keep_species=set()
	new_names=[]
	prefix_flag=[] # pour savoir si l'espère avait d'un préfixe D
	# normalisation
	new_names=[]
	for s in count[col_count]:
		if s[0] in "DdSZ":
			name_clean=s[1:]
			pref = True
		else : 
			name_clean=s
			pref=False
		normalized=clean_name(name_clean,species_name)
		new_names.append(normalized)
		if normalized is not None : 
			keep_species.add(normalized)
		
		prefix_flag.append(pref)
	# filtrage final
	count[col_count]=new_names
	count["__prefixed"]=prefix_flag
	filtered_count= count[count[col_count].isin(keep_species)]
	filtered_count=(
		filtered_count
		.sort_values(by="__prefixed")
		.drop_duplicates(subset=[col_count], keep="first")
	)
	filtered_count=filtered_count.drop(columns=["__prefixed"])
	filtered_count.to_csv(filtered_count_table, sep="\t", index=False, header=True)





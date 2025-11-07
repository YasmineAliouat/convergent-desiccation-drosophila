import pandas as pd

def read_table(input_file:str, separator="\t"):
    """
    Lit un fichier TSV (ou CSV) et retourne le header et les données
    """
    data_frame=pd.read_csv(input_file, sep=separator)
    header=list(data_frame.columns)
    data=data_frame.values.tolist()
    return header, data

def from_data_to_table(data:list, header:list, output_file:str, separator="\t"):
    """
    Transforme une liste de donnée et un header en tableau TSV (ou CSV)
    """
    data_frame=pd.DataFrame(data, columns=header)
    data_frame.to_csv(output_file, sep=separator, index=False)

def genes_presence_rate(input_file:str):
    """
    Lit un tableau de comptage et calcule et renvoie la proportion 
    d'espèces possédant au moins un géne par famille
    """
    header, data= read_table(input_file)
    family_names= header[1:]
    nb_species=len(data)
    presence_rate=[]

    for box in range(len(data)):
        count=0
        for row in data:
            if int(row[box+1])>0:  #+1 comme la première colonne contient le nom des espèces
                count+=1
        proportion=count/nb_species
        presence_rate.append(proportion)
    
    return family_names, presence_rate

def filter_families(input_file:str, output_file:str, pourcentage: float):
    """
    Lit un tableau, filtre les familles selon le seuil puis les 
    sauvegarde dans un nouveau tableau et retourne les familles qui dépassent ce seuil
    """
    header, data= read_table(input_file)
    family_names, presence_rate= genes_presence_rate(input_file)

    selected_families=[] 
    for fam, rate in zip(family_names,presence_rate):
        if rate >= pourcentage:
            selected_families.append(fam)

    filtered_data=[]
    for row in data:
        new_row=[row[0]] # nom de l'espèce
        for i, fam in enumerate(family_names):
            if fam in selected_families:
                new_row.append(row[i+1])
        filtered_data.append(new_row)

    from_data_to_table(filtered_data, ["Species"]+selected_families, output_file)
    return selected_families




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

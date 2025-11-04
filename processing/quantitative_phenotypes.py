def quantiPheno(csv, header=False):
    """
    Création d'un dictionnaire contenant un dictionnaire par espèce avec les valeurs
    quantitatives de résistance des femelles, mâles, et la moyenne des deux
    (s'il manque une donnée, la moyenne est égale à la valeur présente)
    """
    with open(csv) as f:
        if header:
            f.readline() # lecture de la première ligne pour ne pas la prendre en compte dans la boucle
        phenotypes = {}
        for line in f:
            dico = {}
            line = line.split(",")
            dico["female"] = line[1]
            dico["male"] = line[2]
            dico["mean"] = line[3].strip()
            phenotypes[line[0]] = dico
        return phenotypes
    
def quantiPhenoChoice(csv, header=False, sexe: str = "female"):
    """
    A partir d'un csv, ressort un dictionnaire contenant les espèces du csv
    et les valeurs de résistance quantitatives soit des femelles, des mâles 
    ou la moyenne des deux (Cf. quantiPheno())
    """
    allowed = ["female", "male", "mean"]
    if sexe not in allowed:
        raise ValueError(f"le paramètre 'a' doit être parmi {allowed}")

    phenotypes = quantiPheno(csv, header)
    phenoChoice = {}
    for species in phenotypes:
        phenoSpecies = phenotypes[species]
        if phenoSpecies[sexe]:
            phenoChoice[species] = phenoSpecies[sexe]
    return phenoChoice
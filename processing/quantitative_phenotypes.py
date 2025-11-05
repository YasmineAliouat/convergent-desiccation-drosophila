def quantiPheno(csv, isheader=False):
    """
    Création d'un dictionnaire contenant un dictionnaire par espèce avec les valeurs
    quantitatives de résistance des femelles, mâles, et la moyenne des deux
    (s'il manque une donnée, la moyenne est égale à la valeur présente)
    """
    with open(csv) as f:
        if isheader:
            header = f.readline().strip().split(",")
            print(header)
        phenotypes = {}
        for line in f:
            dico = {}
            line = line.strip().split(",")
            for i in range(len(header)):
                dico[header[i]] = line[i]
            phenotypes[line[0]] = dico
        return phenotypes
    
def quantiPhenoChoice(csv, isheader=False, sexe: str = "female"):
    """
    A partir d'un csv, ressort un dictionnaire contenant les espèces du csv
    et les valeurs de résistance quantitatives soit des femelles, des mâles 
    ou la moyenne des deux (Cf. quantiPheno())
    """
    allowed = ["female", "male", "mean"]
    if sexe not in allowed:
        raise ValueError(f"le paramètre 'a' doit être parmi {allowed}")

    phenotypes = quantiPheno(csv, isheader)
    phenoChoice = {}
    for species in phenotypes:
        phenoSpecies = phenotypes[species]
        if phenoSpecies[sexe]:
            phenoChoice[species] = phenoSpecies[sexe]
    return phenoChoice
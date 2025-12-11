import os
import matplotlib

matplotlib.use("QtAgg")
import matplotlib.pyplot as plt
import argparse

PHENOTYPES = {
    "D.affinis": "s",
    "D.americana": "R",
    "D.ananassae": "s",
    "D.arizonae": "R",
    "D.athabasca": "R",
    "D.azteca": "R",
    "D.biarmipes": "R",
    "D.bifasciata": "s",
    "D.bipectinata": "s",
    "D.busckii": "s",
    "D.elegans": "R",
    "D.erecta": "s",
    "D.grimshawi": "s",
    "D.hydei": "R",
    "D.kikkawai": "R",
    "D.lutescens": "R",
    "D.madeirensis": "s",
    "D.malerkotliana": "s",
    "D.mauritiana": "s",
    "D.melanica": "R",
    "D.melanogaster": "R",
    "D.mercatorum": "s",
    "D.mojavensis": "R",
    "D.nasuta": "R",
    "D.navojoa": "R",
    "D.nebulosa": "R",
    "D.novamexicana": "R",
    "D.obscura": "s",
    "D.parabipectinata": "s",
    "D.paulistorum": "s",
    "D.persimilis": "R",
    "D.prosaltens": "s",
    "D.pseudoananassae": "R",
    "D.pseudoobscura": "R",
    "D.pseudotakahashi": "s",
    "D.sechellia": "s",
    "D.serrata": "R",
    "D.simulans": "s",
    "D.subobscura": "s",
    "D.suzukii": "R",
    "D.takahashii": "s",
    "D.teissieri": "s",
    "D.virilis": "R",
    "D.willistoni": "s",
    "D.yakuba": "R",
    "S.lebanonensis": "R",
    "Z.indianus": "R",
}

ABREVIATIONS = {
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


def csvToSpecies(csv: str, isheader=True):
    """
    Création d'une liste contenant les noms des espèces à partir d'un csv
    """
    with open(csv) as f:
        species = []
        if isheader:
            f.readline()
        for line in f:
            line = line.strip().split(",")
            name = line[0]
            if name[1] == ".":
                species.append(name[2:])
            else:
                species.append(name)
        return species


def occurence(folder):
    """
    Création d'un dictionnaire contenant les occurences des noms des espèces
    associés aux séquences
    """
    files = os.listdir(folder)
    dico = {}
    for file in files:
        file = "/".join([folder, file])  # ajout du chemin d'accès du fichier
        with open(file) as f:
            for line in f:
                if line[0] == ">":  # si la ligne correspond au nom d'une espèce
                    name = line[1:].strip()
                    if name in dico:
                        dico[name] += 1
                    else:
                        dico[name] = 1
    return dico


def interExter(dicoA: dict, dicoB: dict):
    """
    Création de deux dictionnaires "inter" et "exter"
    inter : noms en communs entre le dictionnaire PHENOTYPES et celui issu de occurence()
    exter : noms présent uniquement dans l'un ou dans l'autre
    A permit la création des deux dictionnaires ABREVIATIONS et NICKANMES
    """
    setdicoA = set()
    for name in dicoA.keys():  # supression des "D." aux noms des espèces
        if name[1] == ".":
            setdicoA.add(name[2:])
        else:
            setdicoA.add(name)

    setdicoB = set()
    for name in dicoB.keys():
        if name[1] == ".":
            setdicoB.add(name[2:])
        else:
            setdicoB.add(name)
    vraisetdicoB = set()

    for i in setdicoB:
        if (
            i[0] in "dDSZ"
        ):  # suppression des "dDSZ" aux noms des espèces d'intérêts du dictionnaire des occurences
            if i[1:] in ABREVIATIONS:
                vraisetdicoB.add(ABREVIATIONS[i[1:]])
            else:
                vraisetdicoB.add(i[1:])
        elif (
            i in NICKNAMES
        ):  # transformation des pseudonymes des espèces de ABREVIATIONS
            vraisetdicoB.add(NICKNAMES[i])
        else:
            vraisetdicoB.add(i)

    inter = setdicoA.intersection(vraisetdicoB)  # intersection des deux sets
    merged = setdicoA.union(vraisetdicoB)  # union des deux sets
    exter = [
        i for i in merged if i not in inter
    ]  # espèces présentent seulement dans un des deux sets
    listExter = sorted(list(exter))
    print(
        f"inter = {inter} \n longueur inter = {len(inter)} \n exter = {listExter} \n longueur exter = {len(listExter)}"
    )


def fileSequenceProcessing(file: str, species: list, folder: str):
    """
    Création d'un nouveau fichier filtered
    Conservation des espèces d'intérêt
    Suppression des doublons d'espèce (sources interne priorisées)
    """
    filename = file.split("/")
    
    with open(f"{folder}/filtered_{filename[-1]}", "w+") as new:
        with open(file) as f:
            intern_species = (
                set()
            )  # création d'un set contenant les espèces internes présentent dans le fichier
            for line in f:
                if line[0] == ">" and line[1] not in "dD":
                    name = line[1:].strip()
                    intern_species.add(name)
            flag = False
        with open(file) as f:
            for line in f:
                if line[0] == ">":
                    name = line[1:].strip()
                    if (
                        name in species
                    ):  # si l'espèce est dans PHENOTYPES, ajout des lignes jusqu'à la prochaine espèce
                        flag = True
                        new.write(line)
                    elif name[0] in "SZ" and name[1:] in species: 
                        flag = True
                        new.write(line.replace(line[1], ""))
                    elif name in NICKNAMES and NICKNAMES[name] in species:
                        flag = True
                        new.write(
                            line.replace(name, NICKNAMES[name])
                        )  # remplacement du pseudonyme de l'espèce par le nom de l'espèce
                    elif name[0] in "dD":
                        if (
                            name[1:] in ABREVIATIONS
                            and ABREVIATIONS[name[1:]] not in intern_species
                            and ABREVIATIONS[name[1:]] in species
                        ):  # si l'alignement est de source publique et que l'espèce de source interne n'est pas présente dans le fichier
                            flag = True
                            new.write(line.replace(name, ABREVIATIONS[name[1:]]))
                        elif name[1:] not in intern_species and name[1:] in species:
                            flag = True
                            new.write(line.replace(name, name[1:]))
                        else: 
                            flag = False

                    else:  # si l'espèce trouvée n'est pas une espèce d'intérết
                        flag = False
                elif flag:
                    new.write(line)


def sequenceProcessing(folder: str, csv: str):
    """
    Création d'un dossier contenant les fichiers filtrés par fileSequenceProcessing() d'un dossier d'entré
    """
    species = csvToSpecies(csv)
    files = os.listdir(folder)
    foldername = folder.split("/")
    csvname = csv.replace(".csv", "").split("/")
    if not os.path.exists(
        f"filtered_{foldername[-1]}_{csvname[-1]}"
    ):  # si le dossier existe déjà, mise à jour avec les nouvelles données
        os.mkdir(f"filtered_{foldername[-1]}_{csvname[-1]}")

    filteredfolder = f"filtered_{foldername[-1]}_{csvname[-1]}"

    for file in files:
        file = "/".join([folder, file])
        fileSequenceProcessing(file, species, filteredfolder)

    speciesList(filteredfolder)

def covering(file:str, species):
    """
    Calcul de la proportion d'espèces d'intérêts présentent dans un fichier
    """
    with open(file) as f:
        occurence = 0
        for line in f:
            if line[0] == ">":  # si la ligne correspond au nom d'une espèce
                occurence += 1
        return occurence / len(species)

def countTreshold(folder:str, csv:str, treshold=0.5):
    """
    Calcul du nombre de fichiers ayant une proportion d'espèces d'intérêts supérieure ou égale
    à un seuil donné.
    """
    species = csvToSpecies(csv)
    files = os.listdir(folder)
    count = 0
    for file in files:
        file = '/'.join([folder, file])
        if covering(file, species)>=treshold:
            count+=1
    return count


def tresholdPlot(folder: str, step):
    """
    Barplot du nombre d'alignements ayant une proportion d'espèces d'intérêts supérieure
    à un seuil allant de 0 à 1 avec un pas donné en argument.
    """
    list = []
    height = range(0, 100, int(step * 100))
    for i in height:
        list.append(countTreshold(folder, i / 100))

    plt.bar(height, list, width=2)
    plt.title(
        "Représentation du nombre d'alignements en fonction du seuil de couverture des espèces d'intérêts",
        loc="center",
    )
    plt.xlabel("Seuil (%)")
    plt.ylabel("Nombre d'alignements")
    plt.show()


def speciesList(folder: str):
    """
    Création d'un fichier contenant les noms des espèces présentent dans le fichier filtré
    """
    files = os.listdir(folder)
    foldername = folder.split("/")
    if not os.path.exists(f"species_list_{foldername[-1]}"):
        os.mkdir(f"species_list_{foldername[-1]}")

    for file in files:
        with open(f"species_list_{foldername[-1]}/list_{file}", "w+") as new:
            file = '/'.join([folder, file])
            new.write("") # Pour l'élagage de l'arbre qui skip le header
            with open(file) as f:
                for line in f:
                    if line[0] == ">":
                        new.write(line[1:])


def main():
    parser = argparse.ArgumentParser(
        description="Pipeline de filtrage des séquences orthologues 1:1",
        add_help=False,
    )
    parser.add_argument(
        "-h", "--help", action="help", help="Affiche ce message d'aide et quitte."
    )
    parser.add_argument(
        "-s",
        "--sequence-folder",
        required=True,
        help="Dossier contenant les séquences à filtrer. (requis)",
    )
    parser.add_argument(
        "-e",
        "--especes",
        required=True,
        help="Fichier CSV contenant à minima le nom de chaque espèce d'intérêt sur la première colonne",
    )
    args = parser.parse_args()
    sequenceProcessing(args.sequence_folder, args.especes)


if __name__ == "__main__":
    main()

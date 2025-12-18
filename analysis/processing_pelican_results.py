#!/usr/bin/env python3

import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
import numpy as np
import argparse


def len_alignment(file_path: str):
    """
    Retourne la longueur moyenne de l'alignement d'un fichier donné en entrée
    nombre d'acide aminé total / nombre d'espèces

    file_path: fichier d'entrée
    """
    n_species = 0
    naa = 0
    with open(file_path, "r") as f:
        for line in f:
            if line.strip()[0] == ">":
                n_species += 1
            else:
                line = line.replace("-", "")
                naa += len(line.strip())
    return naa / n_species


def occurence_count_threshold(file, treshold):
    """
    Retourne le nombre d'occurence de chaque famille présentent dans un fichier
    Possibilité d'ajouter un treshold (prend les n meilleurs sites)

    file: fichier d'entrée
    treshold: n meilleurs sites
    """
    with open(file) as f:
        occurences = {}
        if treshold > 0:
            for i in range(0, treshold):
                line = f.readline()
                listLine = line.strip().split("\t")
                gene = listLine[0]
                if gene in occurences:
                    occurences[gene] += 1
                else:
                    occurences[gene] = 1
        else:
            for line in f:
                listLine = line.strip().split("\t")
                gene = listLine[0]
                if gene in occurences:
                    occurences[gene] += 1
                else:
                    occurences[gene] = 1
    return occurences


def bestFamFreq(file, threshold):
    """
    Retourne les meilleurs familles ordonnée par fréquence des
    n meilleurs sites d'intérêt dans leurs séquences

    file: fichier d'entrée
    treshold: n meilleurs sites
    """
    occurences_ = {}
    occurences = occurence_count_threshold(file, threshold)
    for alignment in occurences:
        file_path = (
            f"filtered_alignments_hmmcleaner_Phenotypes_dessiccation/{alignment}.fasta"
        )
        length = len_alignment(file_path)
        alignment_ = alignment.strip().split("_")[1]
        occurences_[alignment_] = occurences[alignment] / length

    return sorted(occurences_.items(), key=lambda x: x[1], reverse=True)


def bestFamPval(file, treshold=0, n=4):
    """
    Retourne les meilleures familles ordonnée par les
    n meilleurs sites d'intérêts

    file: fichier d'entrée
    tresholf: n meilleurs sites
    """
    with open(file) as f:
        bestpval = {}
        if treshold > 0:
            for i in range(0, treshold):
                line = f.readline()
                listline = line.strip().split("\t")
                filteredfam = listline[0].split("_")
                fam = filteredfam[1].strip()
                pval = listline[n].strip()
                bestpval[fam] = pval
        else:
            for line in f:
                listline = line.strip().split("\t")
                filteredfam = listline[0].split("_")
                fam = filteredfam[1].strip()
                pval = listline[n].strip()
                if fam not in bestpval:
                    bestpval[fam] = pval

    return sorted(bestpval.items(), key=lambda x: float(x[1]), reverse=False)


def bestGene(tsv, list, name):
    """
    Créé un fichier contenant les meilleurs gènes
    à partir d'une liste de famille donnée en entrée

    tsv: mapping gène / familles
    list: list des familles
    name: nom du fichier
    """
    with open(f"freqgenes/{name}.tsv", "w") as f:
        dicotsv = famtogene(tsv)

        for fam in list:
            if fam[0] not in dicotsv:
                print(fam[0])
            else:
                f.write(f"{dicotsv[fam[0]]}\n")


def famtogene(tsv):
    """
    Retourne un dictionnaire contenant le mapping des familles / gènes

    tsv: fichier de mapping
    """
    with open(tsv) as t:
        dico = {}
        for line in t:
            if line.strip():  # si la ligne n'est pas vide
                line = line.strip().split("\t")
                if (
                    line[0] not in dico
                ):  # et que la famille n'est pas présente dans le dico (sécurité)
                    dico[line[0]] = line[1]
        return dico


def plotGeneSites(file, famgenemapping, out="output.png", n=20000, col=4):
    """
    Crée et sauvegarde un plot représentant les nombres de familles et gènes (ordonnée) en
    fonction du nombre de sites (ascisse).
    Représente également la p-value du site en ordonnée.

    file: fichier d'entrée (sortie pelican concaténée)
    famgenemapping: fichier de mapping famille / gène
    out: nom du fichier de sortie
    n: nombre de sites
    col: colonne contenant les p-values
    """
    # Lecture du fichier fam → gène
    famtogene = {}
    with open(famgenemapping) as fgm:
        for line in fgm:
            cols = line.strip("\n").split("\t")
            if len(cols) >= 2:
                famtogene[cols[0]] = cols[1]

    fams = set()
    genes = set()
    listpval = []
    nbgenes = []
    nbfams = []

    with open(file) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if not cols or cols[0].startswith("#"):
                continue

            parts = cols[0].split("_")  # Récupération de la famille
            if len(parts) < 2:
                continue
            fam = parts[1]

            gene = famtogene.get(fam)  # Récupération du gène associé

            fams.add(fam)
            genes.add(gene)

            try:
                pval = float(cols[col])  # p-value numérique
            except (IndexError, ValueError):
                continue

            listpval.append(pval)
            nbgenes.append(len(genes))
            nbfams.append(len(fams))

    # Axe X : commence à 1 (pas 0, à cause de l'échelle log)
    x = np.arange(len(nbgenes[:n]))

    fig, ax = plt.subplots()

    # Courbes n_genes / n_fam
    ax.plot(x, nbgenes[:n], color="blue", label="n_genes")
    ax.plot(x, nbfams[:n], color="red", label="n_fam")

    # Axe des abscisses
    ax.set_xticks(
        [
            round_to_100(n / 10),
            round_to_100(n / 4),
            round_to_100(n / 2),
            round_to_100(3 * n / 4),
            round_to_100(n),
        ]
    )

    # Ordonnée pour les p-values
    ax1 = ax.twinx()
    ax1.plot(x, listpval[:n], color="green", label="pval")
    ax1.set_yscale("log")

    # Ordonnée pour les gènes / familles
    nb_genes_n = len(genes)

    ax.set_yticks(
        [
            round_to_100(nb_genes_n / 4),
            round_to_100(nb_genes_n / 2),
            round_to_100(3 * nb_genes_n / 4),
            round_to_100(nb_genes_n),
            round_to_100(nb_genes_n * 1.2),
        ]
    )

    ax1.set_yticks([0.000001, 0.00001, 0.0001, 0.001, 0.01, 0.1, 1])

    # Titres des axes
    ax.set_xlabel("Sites")
    ax.set_ylabel("Nombre cumulatif")
    ax1.set_ylabel("p-value (log)")

    # Deux légendes (positions différentes pour qu'elles ne se chevauchent pas)
    ax.legend(loc="upper left")
    ax1.legend(loc="upper right")

    fig.tight_layout()
    title = out.split("/")[-1][:-4]
    plt.title(title)
    fig.savefig(out, dpi=300)
    # return nbgenes, nbfams, listpval


def round_to_100(x):
    """
    Arrondi un nombre au multiple de 100 le plus proche
    """
    return int(round(x / 100) * 100)


def main():
    parser = argparse.ArgumentParser(
        description="Analyse des résultats Pelican (plot ou extraction des meilleurs gènes)"
    )
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_plot = sub.add_parser("plot", help="Génère le plot")
    p_plot.add_argument(
        "-i",
        "--input",
        required=True,
        help="Fichier Pelican concaténé trié par p-value",
    )
    p_plot.add_argument(
        "-m", "--mapping", required=True, help="TSV mapping famille / gène"
    )
    p_plot.add_argument(
        "-o", "--output", default="output.png", help="Nom du fichier de sortie"
    )
    p_plot.add_argument(
        "-n",
        "--nsites",
        type=int,
        default=20000,
        help="Nombre de sites à visualiser sur le graphique",
    )
    p_plot.add_argument(
        "-c",
        "--col",
        type=int,
        default=4,
        help="Indice (0-based) de la colonne p-value (Pelican Quali: 5 ; Pelican Quanti: 4)",
    )

    p_genes = sub.add_parser("genes", help="Extrait les meilleurs gènes")
    p_genes.add_argument(
        "-i",
        "--input",
        required=True,
        help="Fichier Pelican concaténé trié par p-value",
    )
    p_genes.add_argument(
        "-m", "--mapping", required=True, help="TSV mapping famille / gène"
    )
    p_genes.add_argument(
        "-o",
        "--outname",
        required=True,
        help="Nom de sortie (sans extension) dans freqgenes/",
    )
    p_genes.add_argument(
        "-d",
        "--mode",
        required=True,
        choices=["freq", "pval"],
        help="Méthode de sélection des familles: freq (bestFamFreq) ou pval (bestFamPval)",
    )
    p_genes.add_argument(
        "-t",
        "--threshold",
        type=int,
        default=0,
        help="Prend les t meilleurs sites (0 = tous)",
    )
    p_genes.add_argument(
        "--top", type=int, default=50, help="Nombre de familles à garder (défaut: 50)"
    )
    p_genes.add_argument(
        "--pval-col",
        type=int,
        default=4,
        help="Indice (0-based) de la colonne p-value (Pelican Quali: 5 ; Pelican Quanti: 4)",
    )

    args = parser.parse_args()

    if args.cmd == "plot":
        plotGeneSites(
            file=args.input,
            famgenemapping=args.mapping,
            out=args.output,
            n=args.nsites,
            col=args.col,
        )
    elif args.cmd == "genes":
        if args.mode == "freq":
            fams = bestFamFreq(file=args.input, threshold=args.threshold)

        elif args.mode == "pval":
            fams = bestFamPval(
                file=args.input, treshold=args.threshold, n=args.pval_col
            )

        else:
            raise ValueError(f"Mode inconnu: {args.mode} | Choix possibles: freq, pval")

        if args.top > 0:
            fams = fams[: args.top]

        bestGene(tsv=args.mapping, list=fams, name=args.outname)


if __name__ == "__main__":
    main()

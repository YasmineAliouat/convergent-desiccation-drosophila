from ete4 import Tree
from ete4.treeview import NodeStyle, TextFace, CircleFace, TreeStyle
import argparse
import csv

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
    "D.melanica": "R",
    "D.melanogaster": "R",
    "D.mercatorum_07": "s",
    "D.mojavensis": "R",
    "D.nasuta": "R",
    "D.navojoa": "R",
    "D.novamexicana": "R",
    "D.obscura": "s",
    "D.parabipectinata": "s",
    "D.paulistorum": "s",
    "D.persimilis": "R",
    "D.pseudoananassae": "R",
    "D.pseudoobscura": "R",
    "D.pseudotakahashi": "s",
    "D.serrata": "R",
    "D.simulans": "R",
    "D.subobscura": "s",
    "D.suzukii": "R",
    "D.takahashii": "s",
    "D.virilis": "R",
    "D.willistoni": "s",
    "D.yakuba": "R",
    "S.lebanonensis": "R",
    "Z.indianus": "R",
}

COLORS = {"R": "#1f77b4", "s": "#d62728"}


def load_tree(tree_path: str) -> Tree:
    """
    Importe un arbre phylogénétique au format newick en un objet ete4.Tree
    """
    return Tree(open(tree_path), parser=1)


def load_phenotypes(file_path: str) -> dict[str, str]:
    """
    Importe un fichier tsv/csv en un dictionnaire.
    """
    ext = file_path.split(".")[
        -1
    ]  # On récupère l'extension du fichier (particule après le point) afin de déterminer s'il s'agit d'un fichier CSV, TSV ou autre (non pris en charge)
    dict = {}
    with open(file_path) as f:
        f.readline()
        if ext in ["csv", "CSV"]:  # S'il s'agit d'un fichier CSV
            for line in f:
                item = line.strip().split(",")  # Split par des virgules
                if len(item) >= 2:
                    dict[item[0]] = item[1]
        elif ext in ["tsv", "TSV"]:  # S'il s'agit d'un fichier TSV
            for line in f:
                item = line.strip().split("\t")  # Split par des tabulations
                if len(item) >= 2:
                    dict[item[0]] = item[1]
        else:  # S'il s'agit d'un fichier ni CSV ni TSV
            raise ValueError(
                "The provided file must be either a TSV file or a CSV file."
            )
    return dict


def load_species_list(file_path):
    """
    Récupère la liste des espèces d'un fichier CSV,TSV ou texte.
    """
    ext = file_path.split(".")[-1].lower()
    species = set()
    with open(file_path) as f:
        if ext in ["csv", "tsv"]:
            sep = "," if ext == "csv" else "\t"
            for i, line in enumerate(f):
                if i == 0:
                    continue  # skip header
                species.add(line.strip().split(sep)[0])
        else:
            for line in f:
                species.add(line.strip())
    return {s for s in species if s}


def map_species_to_leaf(tree: Tree) -> dict[str, str]:
    """
    Map chaque espèce avec le nom de la feuille correspondante. Plusieurs cas sont à prendre en compte :
        Pour une espèce, il peut exister deux versions. Une feuille '<espèce>' et/ou une feuille '<espèce>*'.
        Soit il n'y a que la feuille '<espèce>', soit il n'y a que la feuille '<espèce>*', soit les deux formes sont présentes.

    Retourne un dictionnaire avec pour clés le nom de chaque espèce et pour valeur la feuille à garder : '<espèce>*' si seule elle existe, '<espèce>' sinon.
    """
    species_to_leaf = {}  # Initialisation de notre dictionnaire
    for leaf in tree:
        base_name = leaf.name.rstrip(
            "*"
        )  # Nom de l'espèce de référence : on s'assure que les deux formes sont traitées comme une seule espèce
        if (
            base_name not in species_to_leaf
        ):  # Si c'est la première fois qu'on rencontre cette espèce alors on l'inscrit dans notre dictionnaire
            species_to_leaf[base_name] = leaf.name
        else:
            if not leaf.name.endswith(
                "*"
            ):  # Si jamais on rencontre plusieurs fois l'espèce, alors on va préférer la forme sans '*'
                species_to_leaf[base_name] = leaf.name
    return species_to_leaf


def prune_tree(tree: Tree, leaves_to_keep: set, preserve_branch_length=True) -> Tree:
    """
    Fonction d'élagage de l'arbre. Wrapper en cas de besoin de modifications.
    Elague l'arbre de façon à ne garder que les feuilles d'intérêt.
    """
    tree.prune(leaves_to_keep, preserve_branch_length=preserve_branch_length)
    return tree


def standardize_leaf_names(tree: Tree) -> Tree:
    """
    Fonction d'uniformisation du nom des feuilles.
    Pour toute feuille ayant conservé l'astérisque, on la supprime afin que la nomenclature de nos feuilles soit cohérente.
    """
    for leaf in tree:
        if leaf.name.endswith("*"):
            leaf.name = leaf.name.rstrip("*")
        if "." in leaf.name:
            leaf.name = leaf.name.split(".")[1]
        leaf.name = leaf.name.split("_")[0]
    return tree


def filter_leaves_by_phenotype(
    species_to_leaf: dict[str, str], phenotypes: dict[str, str]
) -> set:
    """
    Filtre des feuilles par la présence d'un phénotype connu.
    phenotypes est un dictionnaire ayant pour clé chaque espèce et en valeur le phénotype associé.
    Si une espèce n'est pas présente dans le dictionnaire, alors elle n'a pas de phénotype connu (si le dictionnaire est correctement rempli)
    Retourne un ensemble (liste non redondante)
    """
    return {
        leaf_name
        for base_name, leaf_name in species_to_leaf.items()
        if base_name in phenotypes
    }


def filter_leaves_by_set(species_to_leaf: dict[str, str], species_set: set[str]) -> set:
    """
    Filtre des feuilles par la présence dans un ensemble.
    """
    return {
        leaf_name
        for base_name, leaf_name in species_to_leaf.items()
        if base_name in species_set
    }


def annotate_nodes(
    tree: Tree, phenotypes: dict[str, str], colors: dict[str, str]
) -> Tree:
    """
    Annotation des feuilles en ajoutant une propriété 'phenotype' correspondant à 'R' ou 's' (Resistant ou sensible)
    colors est un dictionnaire de mapping des couleurs en fonction du phénotype.
    """
    phenotypes = {
        standardize_species_name(species): pheno
        for species, pheno in phenotypes.items()
    }
    for node in tree.traverse():
        base_name = node.name
        if base_name in phenotypes:
            print(f"Annotating {base_name} with {phenotypes[base_name]}")
            pheno = phenotypes[base_name]
            c = colors.get(
                pheno, "#000000"
            )  # Si jamais on ne trouve pas d'entrée pour le phénotype (pas sensé arriver) alors on attribue la couleur noire, sinon la couleur renseignée
            node.props["phenotype"] = pheno
            nstyle = NodeStyle()
            nstyle["fgcolor"] = c
            nstyle["size"] = 8
            node.set_style(nstyle)
    return tree


def set_internal_node_styles(tree: Tree) -> Tree:
    """
    Changement du style tes noeuds intermédiaires (non feuilles) qui peuvent être un obstacle à l'interprétation de l'arbre.
    On rend ces noeuds noirs et plus petits.
    """
    for n in tree.traverse():
        if not n.is_leaf:  # Si ce ne sont pas des feuilles
            ns = n.img_style
            ns["size"] = 2
            ns["fgcolor"] = "black"
    return tree


def name_internal_nodes(tree: Tree) -> Tree:
    """
    Ajoute un nom unique à chacun des noeuds internes.
    Cela est nécessaire pour pouvoir attribuer un phénotype à chacun des noeuds ancestraux.
    """
    tree.name = (
        "Root"  # Afin de compter la racine qui par défaut n'existe pas, on l'initialise
    )
    tree.dist = 0.0
    counter = 1  # Compte pour les numéros de chaque noeud
    for node in tree.traverse(
        "postorder"
    ):  # Postorder facultatif, mais cohérent avec l'ordre du fichier newick
        if not node.is_leaf:  # Les feuilles sont déjà nommés
            node.name = f"Node{counter}"  # Node + numéro de noeud
            counter += 1
    return tree


def add_phenotype_legend(
    tree_style: TreeStyle, colors: dict[str, str], legend_position=2
) -> None:
    """
    On ajoute la légende pour la visualisation de l'arbre.
    """
    for pheno, color in colors.items():
        tree_style.legend.add_face(CircleFace(8, color), column=0)
        tree_style.legend.add_face(TextFace(f" {pheno}", fsize=11), column=1)
    tree_style.legend_position = legend_position


def write_newick(node, annotate=False):
    """
    Fonction récursive d'export d'un arbre
    Si `annotate` est True alors on ajoute le phénotype (format nhx)
    """
    annotation = ""
    if annotate and hasattr(node, "props") and "phenotype" in node.props:
        annotation = f"[&&NHX:phenotype={node.props['phenotype']}]"

    # Leaf node
    if node.is_leaf:
        return f"{node.name}{annotation}:{node.dist}"
    else:
        children = ",".join(write_newick(child, annotate) for child in node.children)
        label = node.name if node.name else ""
        return f"({children}){label}{annotation}:{node.dist}"


def standardize_species_name(name: str):
    if "." in name:
        print(name)
        return name.split(".")[1].split("_")[0]
    return name


def standardize_csv(input_csv, output_csv):
    with open(input_csv, newline="") as infile, open(
        output_csv, "w", newline=""
    ) as outfile:
        reader = csv.reader(infile)
        writer = csv.writer(outfile)
        header = next(reader)
        writer.writerow(header)
        for row in reader:
            if row:
                row[0] = standardize_species_name(row[0])
                writer.writerow(row)


def process_phylo_tree(
    tree_path: str,
    phenotypes_path: str,
    colors: dict[str, str],
    export_path: str,
    display: bool,
    annotate: bool,
) -> Tree:
    """
    Fonction qui exécute le pipeline de preprocessing de l'arbre.
    """

    t = load_tree(tree_path)
    # Always use the first column of the phenotype file as the species list
    species_to_keep = load_species_list(phenotypes_path)
    species_to_leaf = map_species_to_leaf(t)
    leaves_to_keep = {
        leaf for base, leaf in species_to_leaf.items() if base in species_to_keep
    }
    print(species_to_leaf)
    print(species_to_keep)
    t = prune_tree(t, leaves_to_keep)
    t = standardize_leaf_names(t)

    if annotate:
        phenotypes = load_phenotypes(phenotypes_path)
        t = annotate_nodes(t, phenotypes, colors)
    t = name_internal_nodes(t)

    if display:
        ts = TreeStyle()
        add_phenotype_legend(ts, colors)
        t.show(tree_style=ts)

    if export_path:
        with open(export_path, "w") as f:
            f.write(write_newick(t, annotate) + ";\n")
        standardize_csv(phenotypes_path, f"standardized_phenotypes.csv")

    return t

    """
    t = load_tree(tree_path)
    phenotypes_dict = load_phenotypes(phenotypes)
    species_to_leaf = map_species_to_leaf(t)
    leaves_to_keep = filter_leaves_by_phenotype(species_to_leaf, phenotypes_dict)
    t = prune_tree(t, leaves_to_keep)
    t = standardize_leaf_names(t)
    if annotate:
        t = annotate_nodes(t, phenotypes_dict, colors)
    t = name_internal_nodes(t)
    # t = set_internal_node_styles(t)
    # Optionnel, pour la légende
    if display:
        ts = TreeStyle()
        add_phenotype_legend(ts, colors)
        t.show(tree_style=ts)  # Affichage, facultatif, ouvre une fenêtre externe

    for n in t.traverse():
        print(n.name)

    # Pour l'écriture
    if export_path:
        # t.write(outfile=export_path, props=["phenotype"])
        with open(export_path, "w") as f:
            f.write(write_newick_with_internal_names(t) + ";\n")

    return t
    """


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Pipeline de prétraitement/visualisation de l'arbre phylogénétique",
        add_help=False,
    )
    parser.add_argument(
        "-h", "--help", action="help", help="Affiche ce message d'aide et quitte."
    )
    parser.add_argument(
        "-t", "--tree", required=True, help="Arbre phylogénétique d'entrée (requis)."
    )
    parser.add_argument(
        "-p",
        "--phenotypes",
        required=True,
        help="Fichier TSV ou CSV contenant le phénotype pour chacune des espèces (requis).",
    )
    parser.add_argument(
        "-o",
        "--output",
        help="Chemin vers le fichier de sortie; si non spécifié, alors l'arbre ne sera pas exporté.",
    )
    parser.add_argument(
        "--show-tree",
        action="store_true",
        help="Affichage de l'arbre après prétraitement.",
    )
    parser.add_argument(
        "--annotate",
        action="store_true",
        help="Annotation des feuilles de l'arbre avec le phénotype fourni.",
    )

    args = parser.parse_args()
    process_phylo_tree(
        args.tree, args.phenotypes, COLORS, args.output, args.show_tree, args.annotate
    )


if __name__ == "__main__":
    main()

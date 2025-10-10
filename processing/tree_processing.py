from ete4 import Tree
from ete4.treeview import NodeStyle, TextFace, CircleFace, TreeStyle


def load_tree(tree_path):
    """
    Importe un arbre phylogénétique au format newick en un objet ete4.Tree
    """
    return Tree(open(tree_path))


def map_species_to_leaf(tree):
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


def prune_tree(tree, leaves_to_keep, preserve_branch_length=True):
    """
    Fonction d'élagage de l'arbre. Wrapper en cas de besoin de modifications.
    Elague l'arbre de façon à ne garder que les feuilles d'intérêt.
    """
    tree.prune(leaves_to_keep, preserve_branch_length=preserve_branch_length)
    return tree


def standardize_leaf_names(tree):
    """
    Fonction d'uniformisation du nom des feuilles.
    Pour toute feuille ayant conservé l'astérisque, on la supprime afin que la nomenclature de nos feuilles soit cohérente.
    """
    for leaf in tree:
        if leaf.name.endswith("*"):
            leaf.name = leaf.name.rstrip("*")
    return tree


def filter_leaves_by_phenotype(species_to_leaf, phenotypes):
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


def annotate_leaves(tree, phenotypes, colors):
    """
    Annotation des feuilles en ajoutant une propriété 'phenotype' correspondant à 'R' ou 's' (Resistant ou sensible)
    colors est un dictionnaire de mapping des couleurs en fonction du phénotype.
    """
    for leaf in tree:
        base_name = leaf.name
        if base_name in phenotypes:
            pheno = phenotypes[base_name]
            c = colors.get(
                pheno, "#000000"
            )  # Si jamais on ne trouve pas d'entrée pour le phénotype (pas sensé arriver) alors on attribue la couleur noire, sinon la couleur renseignée
            leaf.props["phenotype"] = pheno
            nstyle = NodeStyle()
            nstyle["fgcolor"] = c
            nstyle["size"] = 8
            leaf.set_style(nstyle)
    return tree


def set_internal_node_styles(tree):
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


def add_phenotype_legend(tree_style, colors, legend_position=2):
    for pheno, color in colors.items():
        tree_style.legend.add_face(CircleFace(8, color), column=0)
        tree_style.legend.add_face(TextFace(f" {pheno}", fsize=11), column=1)
    tree_style.legend_position = legend_position


def process_phylo_tree(tree_path, phenotypes, colors, display, export_path):
    """
    Fonction qui exécute le pipeline de preprocessing de l'arbre.
    """
    t = load_tree(tree_path)
    species_to_leaf = map_species_to_leaf(t)
    leaves_to_keep = filter_leaves_by_phenotype(species_to_leaf, phenotypes)
    t = prune_tree(t, leaves_to_keep)
    t = standardize_leaf_names(t)
    t = annotate_leaves(t, phenotypes, colors)
    t = set_internal_node_styles(t)
    # Optionnel, pour la légende
    if display:
        ts = TreeStyle()
        add_phenotype_legend(ts, phenotypes, colors)
        t.show(tree_style=ts)  # Affichage, facultatif, ouvre une fenêtre externe

    # Pour l'écriture
    if export_path:
        t.write(outfile=export_path, props=["phenotype"])

    return t

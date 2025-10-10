from ete4 import Tree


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

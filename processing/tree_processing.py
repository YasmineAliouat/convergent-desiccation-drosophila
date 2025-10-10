from ete4 import Tree

def load_tree(tree_path):
    return Tree(open(tree_path))

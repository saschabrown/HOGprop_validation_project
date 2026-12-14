# Tree pruning helpers for FastOMA HOG gene trees, written for ete4
# (ete4=4.4.0 in environments/stage02_filtering_ete.yml).
# FastOMA writes NHX trees where every internal node carries an event tag:
# [&&NHX:Ev=1>0] is a duplication, [&&NHX:Ev=0>1:S=...] is a speciation.
# ete4 reads these tags into node.props, e.g. node.props["Ev"] == "1>0".

def load_tree(newick_file):
    from ete4 import Tree
    # Load the tree from the newick/NHX file (ete4 reads a file object, not a path string)
    with open(newick_file) as fh:
        tree = Tree(fh)
    return tree

def get_leaf_names(tree):
    # Get the names of all leaf nodes in the tree
    leaf_names = list(tree.leaf_names())
    return leaf_names

def remove_specific_leaves(tree, leaves_to_remove):
    # Remove specific leaves from the tree using ete's prune: keep every leaf whose
    # name is not in the removal list (all copies of a repeated name are removed).
    # prune also drops internal nodes left without leaves, collapses unary nodes
    # and adds their branch lengths onto the child.
    leaves_to_remove = set(leaves_to_remove)
    keep = [leaf for leaf in tree.leaves() if leaf.name not in leaves_to_remove]
    tree.prune(keep, preserve_branch_length=True)
    return tree

def collapse_unary_nodes(tree):
    # Collapse unary nodes in the tree (including a unary root), keeping branch lengths.
    # Pruning to the full leaf set removes every node with a single child.
    tree.prune(list(tree.leaves()), preserve_branch_length=True)
    return tree

#check structure of tree and to see if it is a value
def get_tree_statistics(tree):
    # Get the number of leaves and internal nodes in the tree (the root counts as internal)
    num_leaves = len(tree)
    num_internal_nodes = sum(1 for node in tree.traverse() if not node.is_leaf)
    #get number of duplication nodes in the tree (FastOMA NHX tag Ev=1>0)
    num_duplication_nodes = sum(1 for node in tree.traverse() if node.props.get("Ev") == "1>0")
    #get branch lengths of the tree if they exist (ete4 sets dist to None when the file has none)
    branch_lengths = [node.dist for node in tree.descendants()]
    if all(d is None for d in branch_lengths):
        branch_lengths = None
    return num_leaves, num_internal_nodes, num_duplication_nodes, branch_lengths

#check if the tree is binary
def is_binary_tree(tree):
    # Check if the tree is binary (each internal node has exactly two children)
    for node in tree.traverse():
        if not node.is_leaf and len(node.children) != 2:
            return False
    return True

def plot_tree(tree, title=None):
    import os
    # ete4 rendering needs Qt (PyQt6); offscreen lets it run without a display, e.g. on the cluster
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from ete4.treeview import TreeStyle, NodeStyle
    # Create a tree style
    ts = TreeStyle()
    ts.show_leaf_name = True
    ts.show_branch_length = True
    ts.show_branch_support = True
    # Create a node style for internal nodes
    nstyle = NodeStyle()
    nstyle["shape"] = "circle"
    nstyle["size"] = 10
    nstyle["fgcolor"] = "black"
    # Apply the node style to all internal nodes
    for node in tree.traverse():
        if not node.is_leaf:
            node.set_style(nstyle)
    if title:
        print(title)
    # Show the tree inline in the notebook (like plt.show()); nothing is written to disk
    from IPython.display import display
    display(tree.render("%%inline", w=800, units="px", tree_style=ts))


#collect functions to prune a tree based on a list of leaves to remove, and then collapse unary nodes, and return the pruned tree and its statistics
def prune_tree(newick_file, leaves_to_remove, plot_trees = False):
    tree = load_tree(newick_file)
    if plot_trees:
        plot_tree(tree, "Original tree")
    #get tree statistics before pruning
    num_leaves_before, num_internal_nodes_before, num_duplication_nodes_before, branch_lengths_before = get_tree_statistics(tree)
    #remove specific leaves
    tree = remove_specific_leaves(tree, leaves_to_remove)
    #collapse unary nodes
    tree = collapse_unary_nodes(tree)
    #get tree statistics after pruning
    num_leaves_after, num_internal_nodes_after, num_duplication_nodes_after, branch_lengths_after = get_tree_statistics(tree)
    #check if the tree is binary after pruning
    is_binary_after = is_binary_tree(tree)
    #difference in number of leaves and internal nodes before and after pruning
    diff_num_leaves = num_leaves_before - num_leaves_after
    diff_num_internal_nodes = num_internal_nodes_before - num_internal_nodes_after
    diff_num_duplication_nodes = num_duplication_nodes_before - num_duplication_nodes_after
    #return the pruned tree and its statistics and it final structure
    if plot_trees:
        plot_tree(tree, "Pruned tree")
    return tree, {
        "diff_num_leaves": diff_num_leaves,
        "diff_num_internal_nodes": diff_num_internal_nodes,
        "diff_num_duplication_nodes": diff_num_duplication_nodes,
        "is_binary_after": is_binary_after,
        "leaves_after": num_leaves_after,
        "internal_nodes_after": num_internal_nodes_after,
        "duplication_nodes_after": num_duplication_nodes_after,
        "branch_lengths_after": branch_lengths_after
    }

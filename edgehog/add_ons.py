#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import pyham


def date_edges(ham):
    """Predict the age of each edge, i.e. the ancestor in which it emerged.

    An edge is traced towards the root as long as the edge between the parent
    HOGs of its genes is in the top-down graph of the parent. Its LCA is the
    oldest ancestor on this path whose linearized graph contains the edge, or
    the node of the edge itself if there is none (extant adjacencies always
    count as linear). The top-down graphs keep the trace going where
    linearization had to choose between almost equally good orders at an
    intermediate ancestor; requiring the LCA to be in a linearized graph avoids
    dating an edge to an ancestor whose inferred gene order does not contain
    it, e.g. when the gene between its two genes was lost independently in
    several lineages.

    The fallback to the node of the edge itself also applies when
    linearization drops the edge at the oldest node of the path only because
    it had to choose between equally good neighbours. Such an edge is then
    dated to each extant genome separately, as if it emerged several times,
    whereas the top-down trace alone would date it to that oldest node. From
    the graphs, this case cannot be told apart from the independent losses
    above, which are much more frequent: on simulated data (issue #65), dating
    these edges to the extant genome was correct for more than 94% of them.

    Must run after linearize_graphs. The results are stored as edge
    attributes "lca_node", "lca" and "age" in the top-down graphs of the
    ancestors (and copied to their linearized graphs) and in the graphs of the
    extant genomes.
    """
    print('###################################')
    print('Predicting age of extant edges ...')
    for tree_node in ham.taxonomy.tree.traverse('preorder'):
        genome = tree_node.props.get('genome')
        if genome is None:
            print('No genome stored for {}'.format(tree_node.name))
            continue
        if isinstance(genome, pyham.AncestralGenome):
            graph = tree_node.props['top_down_synteny']
            linear_graph = tree_node.props['linear_synteny']
        elif isinstance(genome, pyham.ExtantGenome):
            graph = tree_node.props['bottom_up_synteny']
            linear_graph = None
        parent_graph = tree_node.up.props['top_down_synteny'] if tree_node.up else None
        for gene, adjacent_gene, edge_attributes in graph.edges.data():
            # oldest node with the edge in its linearized graph, on the path of
            # top-down edges from the root to this edge; None if there is none
            linear_lca_node = None
            if (parent_graph is not None and gene.parent is not None and adjacent_gene.parent is not None
                    and parent_graph.has_edge(gene.parent, adjacent_gene.parent)):
                linear_lca_node = parent_graph[gene.parent][adjacent_gene.parent]["linear_lca_node"]
            if linear_lca_node is None and (linear_graph is None or linear_graph.has_edge(gene, adjacent_gene)):
                linear_lca_node = tree_node
            edge_attributes["linear_lca_node"] = linear_lca_node
            lca_node = linear_lca_node if linear_lca_node is not None else tree_node
            edge_attributes["lca_node"] = lca_node
            edge_attributes["lca"] = lca_node.props['genome'].name
            edge_attributes["age"] = 1 - lca_node.props['red']
            if linear_graph is not None and linear_graph.has_edge(gene, adjacent_gene):
                for key in ("linear_lca_node", "lca_node", "lca", "age"):
                    linear_graph[gene][adjacent_gene][key] = edge_attributes[key]


def phylostratify(ham):
    print('###################################')
    print('Phylostratigraphy ...')
    for tree_node in ham.taxonomy.tree.traverse('preorder'):
        genome = tree_node.props.get('genome')
        if genome is None:
            print('No genome stored for {}'.format(tree_node.name))
            continue
        if tree_node.up:
            if isinstance(genome, pyham.AncestralGenome):
                graph = tree_node.props['top_down_synteny']
            elif isinstance(genome, pyham.ExtantGenome):
                graph = tree_node.props['bottom_up_synteny']
            parent_graph = tree_node.up.props['top_down_synteny']
            
            parent_occurrence = dict()
            for gene in graph:
                if gene.parent is not None:
                    if not gene.parent in parent_occurrence:
                        parent_occurrence[gene.parent] = 0
                    parent_occurrence[gene.parent] += 1
                    
            stratigraphy = dict()
            for key in ["retained_edges", "duplicated_edges", "gained_edges_due_to_gene_gain",
                        "gained_edges_due_to_rearrangement", "gained_edges_due_to_adjacent_paralogs",
                        "lost_edges_due_to_gene_loss", "lost_edges_due_to_rearrangement"]:
                stratigraphy[key] = 0
                    
            is_retained = dict()
            
            for gene, adjacent_gene, edge_attributes in graph.edges(data=True):
                if gene.parent is None or adjacent_gene.parent is None:
                    stratigraphy["gained_edges_due_to_gene_gain"] += 1
                elif parent_graph.has_edge(gene.parent, adjacent_gene.parent):
                    if parent_occurrence[gene.parent] > 1 and parent_occurrence[adjacent_gene.parent] > 1:
                        stratigraphy["duplicated_edges"] += 1
                    else:
                        stratigraphy["retained_edges"] += 1
                    is_retained[(gene.parent, adjacent_gene.parent)] = True
                    is_retained[(adjacent_gene.parent, gene.parent)] = True
                elif gene.parent == adjacent_gene.parent:
                    stratigraphy["gained_edges_due_to_adjacent_paralogs"] += 1
                else:
                    stratigraphy["gained_edges_due_to_rearrangement"] += 1
            
            # A parent HOG survives on this branch if it has a direct child at this
            # level (pyham inserts the intermediate HOGs, so no deeper search is
            # needed). HOG.get_at_level would instead search the whole top-level
            # family, which is slow and also finds the descendants of paralogs.
            has_descendant = dict()

            def survives(hog):
                if hog not in has_descendant:
                    has_descendant[hog] = any(child.genome == genome for child in hog.children)
                return has_descendant[hog]

            for gene, adjacent_gene in parent_graph.edges():
                if not (gene, adjacent_gene) in is_retained:
                    if survives(gene) and survives(adjacent_gene):
                        stratigraphy["lost_edges_due_to_rearrangement"] += 1
                    else:
                        stratigraphy["lost_edges_due_to_gene_loss"] += 1
                    
            tree_node.add_prop('stratigraphy', stratigraphy)      

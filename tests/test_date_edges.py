"""Tests for the dating of edges (add_ons.date_edges).

An edge is traced towards the root through the top-down graphs; its LCA is the
oldest ancestor on this path whose linearized graph contains the edge
(https://github.com/DessimozLab/edgehog/issues/65).
"""

import types

import networkx as nx
import pytest

from edgehog import add_ons
from edgehog.characterize_species_tree import characterize_tree
from edgehog.infer_ancestral_synteny_graphs import (leaves_to_root_synteny_propagation,
                                                     linearize_graphs,
                                                     root_to_leaves_edge_trimming)
from edgehog.init_extant_synteny_graphs import init_extant_graphs
from edgehog.process_hogs import get_hogxml_entries, map_hogs_onto_tree
from gff_helpers import gene, write_gff
from synteny_helpers import FakeAncestralGenome, FakeExtantGenome, Gene, add_edge, make_ham


# ---------------------------------------------------------------------------
# stubs: tree ((L1,L2)X,L3)R with the genes a, b at every level
# ---------------------------------------------------------------------------

@pytest.fixture
def tree(monkeypatch):
    monkeypatch.setattr(add_ons, "pyham", types.SimpleNamespace(AncestralGenome=FakeAncestralGenome,
                                                                ExtantGenome=FakeExtantGenome))
    ham, nodes = make_ham("((L1,L2)X,L3)R;")
    for name, red in (("R", 0.0), ("X", 0.5), ("L1", 1.0), ("L2", 1.0), ("L3", 1.0)):
        nodes[name].add_prop("red", red)
    genes = {"R": {n: Gene(n + "_R") for n in "ab"}}
    genes["X"] = {n: Gene(n + "_X", genes["R"][n]) for n in "ab"}
    genes["L1"] = {n: Gene(n + "_L1", genes["X"][n]) for n in "ab"}

    def build(top_down, linear):
        """top_down, linear: the ancestors whose graph contains the edge a-b."""
        for level in ("R", "X"):
            graphs = {}
            for key, levels in (("top_down_synteny", top_down), ("linear_synteny", linear)):
                graphs[key] = nx.Graph()
                graphs[key].add_nodes_from(genes[level].values())
                if level in levels:
                    add_edge(graphs[key], genes[level]["a"], genes[level]["b"])
                nodes[level].add_prop(key, graphs[key])
        for leaf in ("L1", "L2", "L3"):
            graph = nx.Graph()
            if leaf == "L1":
                add_edge(graph, genes["L1"]["a"], genes["L1"]["b"])
            nodes[leaf].add_prop("bottom_up_synteny", graph)
        add_ons.date_edges(ham)
        return {level: nodes[level].props[key][genes[level]["a"]][genes[level]["b"]]
                for level, key in (("R", "top_down_synteny"), ("X", "top_down_synteny"), ("L1", "bottom_up_synteny"))
                if nodes[level].props[key].has_edge(genes[level]["a"], genes[level]["b"])}
    return build


def test_edge_in_all_linearized_graphs_is_dated_to_root(tree):
    dated = tree(top_down="RX", linear="RX")
    assert dated["L1"]["lca"] == "R"
    assert dated["L1"]["age"] == 1.0


def test_edge_missing_from_intermediate_linearized_graph_keeps_old_date(tree):
    # linearization at X dropped the edge, but it is in the top-down graph of X
    # and in the linearized graph of R
    dated = tree(top_down="RX", linear="R")
    assert dated["L1"]["lca"] == "R"
    assert dated["X"]["lca"] == "R"


def test_edge_in_no_linearized_graph_is_dated_to_extant_genome(tree):
    # e.g. a-b is a-x-b with x lost independently in several lineages
    dated = tree(top_down="RX", linear="")
    assert dated["L1"]["lca"] == "L1"
    assert dated["L1"]["age"] == 0.0
    # edges of the top-down graphs that are in no linearized graph are dated to their own node
    assert dated["R"]["lca"] == "R"
    assert dated["X"]["lca"] == "X"


def test_edge_only_in_younger_linearized_graph(tree):
    dated = tree(top_down="RX", linear="X")
    assert dated["L1"]["lca"] == "X"
    assert dated["L1"]["age"] == 0.5


def test_edge_dropped_only_at_oldest_node_of_the_path(tree):
    # the trace stops at X (R's top-down graph lacks the edge) and linearization
    # at X dropped it, e.g. in a tie with another neighbour: the edge is dated
    # to the extant genome, not to X (see the docstring of date_edges)
    dated = tree(top_down="X", linear="")
    assert dated["L1"]["lca"] == "L1"
    assert dated["X"]["lca"] == "X"


def test_trace_stops_where_top_down_graph_lacks_the_edge(tree):
    # R has the edge in its linearized graph, but the trace already stops at X
    dated = tree(top_down="R", linear="R")
    assert dated["L1"]["lca"] == "L1"


# ---------------------------------------------------------------------------
# real pyham: gene b lost independently in S2 and S5
# ---------------------------------------------------------------------------

SPECIES_TREE = "(((S1,S2)X,S3)W,((S4,S5)Y,S6)Z)R;"
CLADES = {"R": ["W", "Z"], "W": ["X", "S3"], "X": ["S1", "S2"], "Z": ["Y", "S6"], "Y": ["S4", "S5"]}
FULL = ["z", "a", "b", "c", "d"]
GENOMES = {sp: [g for g in FULL if not (g == "b" and sp in ("S2", "S5"))]
           for sp in ("S1", "S2", "S3", "S4", "S5", "S6")}


def write_orthoxml(path):
    ids = {}
    species_xml = []
    for i, (sp, names) in enumerate(sorted(GENOMES.items())):
        genes_xml = []
        for j, name in enumerate(names):
            ids[(sp, name)] = gid = str(1000 * (i + 1) + j)
            genes_xml.append('<gene id="%s" protId="%s_%s"/>' % (gid, sp, name))
        species_xml.append('<species name="%s" NCBITaxId="%d" taxonId="%d"><database name="test" version="1"><genes>%s'
                           '</genes></database></species>' % (sp, i + 1, i + 1, "".join(genes_xml)))

    def group(fam, clade):
        if clade not in CLADES:
            return '<geneRef id="%s"/>' % ids[(clade, fam)] if (clade, fam) in ids else ""
        return ('<orthologGroup id="%s_%s"><property name="TaxRange" value="%s"/>%s</orthologGroup>'
                % (fam, clade, clade, "".join(group(fam, c) for c in CLADES[clade])))
    path.write_text('<?xml version="1.0" encoding="utf-8"?>\n'
                    '<orthoXML xmlns="http://orthoXML.org/2011/" origin="test" originVersion="1" version="0.3">'
                    '%s<groups>%s</groups></orthoXML>'
                    % ("".join(species_xml), "".join(group(f, "R") for f in FULL)))


@pytest.fixture(scope="module", params=[0, 3], ids=["max_gaps=0", "max_gaps=3"])
def independent_loss(request, tmp_path_factory):
    tmp = tmp_path_factory.mktemp("date_edges")
    (tmp / "tree.nwk").write_text(SPECIES_TREE)
    write_orthoxml(tmp / "hogs.orthoxml")
    gff_dir = tmp / "gff"
    gff_dir.mkdir()
    for sp, names in GENOMES.items():
        write_gff(gff_dir / ("%s.gff" % sp),
                  *(gene("chr1", 1000 * k + 1, 1000 * k + 500, "+", "%s_%s_gene" % (sp, name), "%s_%s" % (sp, name))
                    for k, name in enumerate(names)))
    ham = map_hogs_onto_tree(str(tmp / "hogs.orthoxml"), str(tmp / "tree.nwk"), None)
    hogxml_entries, protein_id_to_entry = get_hogxml_entries(ham)
    characterize_tree(ham.taxonomy.tree)
    init_extant_graphs(1, ham, None, str(gff_dir), hogxml_entries, protein_id_to_entry, False)
    leaves_to_root_synteny_propagation(ham, request.param, False)
    root_to_leaves_edge_trimming(ham, False)
    linearize_graphs(ham)
    add_ons.date_edges(ham)
    return {node.name: node for node in ham.taxonomy.tree.traverse()}


def family(node):
    if hasattr(node, "prot_id"):
        return node.prot_id.split("_", 1)[1]
    return family(node.get_all_descendant_genes()[0])


def dated_edges(graph):
    return {frozenset((family(a), family(b))): data for a, b, data in graph.edges(data=True)}


def test_independent_loss_is_in_top_down_but_not_in_linearized_graphs(independent_loss):
    for level in ("R", "W", "X", "Z", "Y"):
        assert frozenset("ac") in dated_edges(independent_loss[level].props["top_down_synteny"])
        assert frozenset("ac") not in dated_edges(independent_loss[level].props["linear_synteny"])


def test_adjacency_after_independent_loss_is_dated_to_extant_genome(independent_loss):
    for sp in ("S2", "S5"):
        assert dated_edges(independent_loss[sp].props["bottom_up_synteny"])[frozenset("ac")]["lca"] == sp


def test_conserved_adjacencies_are_dated_to_root(independent_loss):
    for sp in ("S1", "S3", "S4", "S6"):
        dated = dated_edges(independent_loss[sp].props["bottom_up_synteny"])
        assert {pair: data["lca"] for pair, data in dated.items()} == {
            frozenset(p): "R" for p in ("za", "ab", "bc", "cd")}


def test_linearized_graphs_carry_the_dates(independent_loss):
    for level in ("R", "W", "X", "Z", "Y"):
        for data in dated_edges(independent_loss[level].props["linear_synteny"]).values():
            assert data["lca"] == "R"

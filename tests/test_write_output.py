import types
import warnings

import networkx as nx
import pytest

from edgehog.write_output import label_nodes


class Hog:
    """Minimal stand-in for a pyham HOG, with what label_nodes reads."""

    def __init__(self, hog_id, parent=True, level="NODE_18"):
        self.hog_id = hog_id
        self.parent = object() if parent else None
        self.genome = types.SimpleNamespace(name=level)

    def get_all_descendant_genes(self):
        return []


def graph_of(*hogs):
    graph = nx.Graph()
    graph.add_nodes_from(hogs)
    return graph


def test_unique_ids_are_used_as_labels_without_warning():
    a, b = Hog("HOG:0004242_34"), Hog("HOG:0099887_34")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        labels, _ = label_nodes(graph_of(a, b))
    assert labels == {a: "HOG_HOG:0004242_34", b: "HOG_HOG:0099887_34"}


def test_shared_id_gets_suffix_and_warns():
    a, b = Hog("HOG:0004242_34"), Hog("HOG:0004242_34")
    with pytest.warns(UserWarning, match=r"1 HOG label\(s\).*level NODE_18.*HOG_HOG:0004242_34 \(x2\)"):
        labels, _ = label_nodes(graph_of(a, b))
    assert sorted(labels.values()) == ["HOG_HOG:0004242_34", "HOG_HOG:0004242_34_c1"]

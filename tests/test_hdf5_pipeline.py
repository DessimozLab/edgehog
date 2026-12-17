"""End-to-end runs on the OMA HDF5 test dataset (--hdf5 input, TSV and HDF5 output).

test_data/oma-hdf5-input/OmaServer.h5 is an OMA browser database reduced to
the nodes edgehog reads: /Genome, /Protein/Entries (main isoforms and their
loci), /Taxonomy and /AncestralGenomes/*/Hogs (for --out-format HDF5).
Needs the `oma` extra; the tests are skipped without it.
"""

import gzip
import os

import pytest

pytest.importorskip("pyoma")
tables = pytest.importorskip("tables")

from snapshot_helpers import SNAPSHOTS, TEST_DATA, assert_matches_snapshot, run_edgehog

DATA = os.path.join(TEST_DATA, "oma-hdf5-input")
SNAPSHOT = os.path.join(SNAPSHOTS, "oma_hdf5_pipeline.tsv.gz")
# NCBI taxids of the ancestral levels, keyed by genome_id in genome_dict.tsv. The
# HDF5 writer takes them from the HOG ids, so genome 5 (Saccharomycotina in the
# species tree) is stored under Saccharomycetales (4892).
ANCESTRAL_TAXIDS = {0: 2759, 1: 4890, 2: 4895, 5: 4892, 6: 4893}
NB_GENOMES = 11
EVIDENCE_OF_GRAPH = {"linearized": "linearized", "top-down": "parsimonious", "bottom-up": "any"}


def edgehog_on_hdf5(out_dir, out_format):
    run_edgehog("--hogs", os.path.join(DATA, "edgehog-hogs.orthoxml.gz"),
                "--species_tree", os.path.join(DATA, "simplified_speciestree.nwk"),
                "--hdf5", os.path.join(DATA, "OmaServer.h5"),
                "--date_edges",
                "--orient_edges",
                "--out-format", out_format,
                "--output_directory", out_dir)
    return out_dir


@pytest.fixture(scope="module")
def tsv_output(tmp_path_factory):
    return edgehog_on_hdf5(tmp_path_factory.mktemp("edgehog_tsv"), "TSV")


@pytest.fixture(scope="module")
def hdf5_output(tmp_path_factory):
    """All tables of Synteny.h5 by path, and the enums of its Evidence and Orientation columns."""
    out_dir = edgehog_on_hdf5(tmp_path_factory.mktemp("edgehog_hdf5"), "HDF5")
    with tables.open_file(os.path.join(out_dir, "Synteny.h5")) as h5:
        tabs = {node._v_pathname: node.read() for node in h5.walk_nodes("/", classname="Table")}
        some_tab = h5.get_node("/AncestralGenomes/tax2759/Synteny")
        enums = {col: some_tab.get_enum(col) for col in ("Evidence", "Orientation")}
    return tabs, enums


@pytest.fixture(scope="module")
def oma_db():
    """From the input database: name -> taxid, HOG ids per level, (species code, entry offset) per taxid."""
    with tables.open_file(os.path.join(DATA, "OmaServer.h5")) as h5:
        name2taxid = {r["Name"].decode(): int(r["NCBITaxonId"]) for r in h5.root.Taxonomy.read()}
        hog_ids = {int(node._v_parent._v_name[3:]): [i.decode() for i in node.col("ID")]
                   for node in h5.walk_nodes("/AncestralGenomes", classname="Table")}
        species = {int(r["NCBITaxonId"]): (r["UniProtSpeciesCode"].decode(), int(r["EntryOff"]))
                   for r in h5.root.Genome.read()}
    return name2taxid, hog_ids, species


def genomes(out_dir):
    """(name, is_extant) of every tree node by genome_id, from genome_dict.tsv."""
    with open(os.path.join(out_dir, "genome_dict.tsv")) as fh:
        next(fh)
        rows = [line.rstrip("\n").split("\t") for line in fh]
    return {int(r[0]): (r[4], r[1] == "0") for r in rows}


def tsv_rows(out_dir, genome_id, kind):
    """The rows of one output TSV as dicts, keyed by the edge (a frozenset of two gene labels)."""
    path = os.path.join(out_dir, "{}_{}_synteny_graph_edges.tsv.gz".format(genome_id, kind))
    with gzip.open(path, "rt") as fh:
        header = next(fh).rstrip("\n").split("\t")
        rows = (dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh)
        return {frozenset((r["gene1"], r["gene2"])): r for r in rows if r["gene2"]}


def hog_id(label):
    """'rootHOG_HOG:0002640_4892' -> 'HOG:0002640', the id the HDF5 writer looks up."""
    return label.split("_", 1)[1].rsplit("_", 1)[0]


def test_tsv_output_matches_snapshot(tsv_output):
    """Every TSV output row matches tests/snapshots/oma_hdf5_pipeline.tsv.gz.

    After an intended change of the results, regenerate the snapshot with
    EDGEHOG_UPDATE_SNAPSHOT=1 uv run --extra oma pytest tests/test_hdf5_pipeline.py
    and commit it together with the change.
    """
    assert_matches_snapshot(tsv_output, SNAPSHOT)


def test_hdf5_output_has_all_genomes(tsv_output, hdf5_output, oma_db):
    tabs, _ = hdf5_output
    name2taxid, _, species = oma_db
    expected = set()
    for genome_id, (name, extant) in genomes(tsv_output).items():
        if extant:
            expected.add("/ExtantGenomes/{}/Synteny".format(species[name2taxid[name]][0]))
        else:
            expected.add("/AncestralGenomes/tax{}/Synteny".format(ANCESTRAL_TAXIDS[genome_id]))
    assert len(expected) == NB_GENOMES
    assert set(tabs) == expected
    assert all(len(tab) > 0 for tab in tabs.values())


@pytest.mark.parametrize("genome_id", range(NB_GENOMES))
def test_hdf5_output_agrees_with_tsv(tsv_output, hdf5_output, oma_db, genome_id):
    """Each HDF5 row is an edge of the TSV output, with the same weight, LCA and orientation.

    Ancestral levels store every bottom-up edge once, with its strongest
    evidence (linearized, else parsimonious for top-down, else any) and the
    weight, LCA and orientation of its TSV rows. Edges only in the bottom-up
    graph are not dated (LCA_taxid -1). Extant genomes store their extant
    edges as linearized.
    """
    tabs, enums = hdf5_output
    name2taxid, hog_ids, species = oma_db
    name, extant = genomes(tsv_output)[genome_id]
    if extant:
        code, entry_off = species[name2taxid[name]]
        tab = tabs["/ExtantGenomes/{}/Synteny".format(code)]
        ends = ("EntryNr1", "EntryNr2")
        gene = lambda entry_nr: "{}{:05d}".format(code, entry_nr - entry_off)
        graphs = {"linearized": tsv_rows(tsv_output, genome_id, "extant")}
    else:
        taxid = ANCESTRAL_TAXIDS[genome_id]
        tab = tabs["/AncestralGenomes/tax{}/Synteny".format(taxid)]
        ends = ("HogRow1", "HogRow2")
        gene = lambda row_nr: hog_ids[taxid][row_nr]
        graphs = {kind: {frozenset(map(hog_id, edge)): row
                         for edge, row in tsv_rows(tsv_output, genome_id, kind).items()}
                  for kind in EVIDENCE_OF_GRAPH}
    all_edges = set().union(*graphs.values())
    assert len(tab) == len(all_edges)

    problems = []
    for rec in tab:
        edge = frozenset((gene(rec[ends[0]]), gene(rec[ends[1]])))
        rows = {kind: graph[edge] for kind, graph in graphs.items() if edge in graph}
        if not rows:
            problems.append("{}: not in the TSV output".format(sorted(edge)))
            continue
        strongest = next(kind for kind in EVIDENCE_OF_GRAPH if kind in rows)
        lcas = {r["predicted_edge_lca"] for r in rows.values() if r.get("predicted_edge_lca")}
        orientations = {r["predicted_transcriptional_orientation"] for r in rows.values()
                        if r.get("predicted_transcriptional_orientation")}
        # the TSV rows of an edge must agree; if they do not, the sets make the comparison fail
        expected = {
            "Evidence": EVIDENCE_OF_GRAPH[strongest],
            "Weight": max(float(r["weight"]) for r in rows.values()),
            "LCA_taxid": name2taxid[lcas.pop()] if len(lcas) == 1 else (lcas or -1),
            "Orientation": orientations.pop() if len(orientations) == 1 else (orientations or None),
        }
        actual = {
            "Evidence": enums["Evidence"](rec["Evidence"]),
            "Weight": float(rec["Weight"]),
            "LCA_taxid": int(rec["LCA_taxid"]),
            "Orientation": None if rec["Orientation"] == -1 else enums["Orientation"](rec["Orientation"]),
        }
        if actual != expected:
            problems.append("{}: HDF5 {} != TSV {}".format(sorted(edge), actual, expected))
    assert not problems, "{} of {} rows differ:\n".format(len(problems), len(tab)) + "\n".join(problems[:5])

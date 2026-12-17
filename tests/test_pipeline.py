import gzip
import os

import pytest

from snapshot_helpers import SNAPSHOTS, TEST_DATA, assert_matches_snapshot, run_edgehog

SNAPSHOT = os.path.join(SNAPSHOTS, "test_data_pipeline.tsv.gz")


@pytest.fixture(scope="module")
def pipeline_output(tmp_path_factory):
    out_dir = tmp_path_factory.mktemp("edgehog_output")
    run_edgehog("--hogs", os.path.join(TEST_DATA, "FastOMA_HOGs.orthoxml"),
                "--species_tree", os.path.join(TEST_DATA, "species_tree.nwk"),
                "--gff_directory", os.path.join(TEST_DATA, "gff3"),
                "--date_edges",
                "--orient_edges",
                "--phylostratify",
                "--output_directory", out_dir)
    return out_dir


def test_output_files_written(pipeline_output):
    files = os.listdir(pipeline_output)
    assert "genome_dict.tsv" in files
    for kind in ("bottom-up", "top-down", "linearized"):
        assert "12_{}_synteny_graph_edges.tsv.gz".format(kind) in files


def test_known_ancestral_adjacency(pipeline_output):
    expected = {"HOG_HOG:0000285_13", "HOG_HOG:0000284_13"}
    with gzip.open(os.path.join(pipeline_output, "12_linearized_synteny_graph_edges.tsv.gz"), "rt") as fh:
        matches = [line for line in fh if set(line.split("\t")[:2]) == expected]
    assert len(matches) == 1


def test_output_matches_snapshot(pipeline_output):
    """Every output row on test_data matches tests/snapshots/test_data_pipeline.tsv.gz.

    After an intended change of the results, regenerate the snapshot with
    EDGEHOG_UPDATE_SNAPSHOT=1 uv run pytest tests/test_pipeline.py
    and commit it together with the change.
    """
    assert_matches_snapshot(pipeline_output, SNAPSHOT)

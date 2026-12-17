"""Run the edgehog command line in-process and compare its output with a snapshot.

A snapshot is a gzipped TSV with one line per output row, prefixed by the
output file name. Regenerate the snapshots after an intended change of the
results with
    EDGEHOG_UPDATE_SNAPSHOT=1 uv run pytest
and commit them together with the change.
"""

import gzip
import os
import sys
from collections import defaultdict

import pytest

from edgehog.edgehog import main

TESTS = os.path.dirname(os.path.abspath(__file__))
TEST_DATA = os.path.join(os.path.dirname(TESTS), "test_data")
SNAPSHOTS = os.path.join(TESTS, "snapshots")
UPDATE_SNAPSHOT = os.environ.get("EDGEHOG_UPDATE_SNAPSHOT") == "1"


def run_edgehog(*args):
    """Run ``edgehog *args`` in-process, as the console script would."""
    old_argv = sys.argv
    sys.argv = ["edgehog"] + [str(a) for a in args]
    try:
        main()
    finally:
        sys.argv = old_argv


def canonical_rows(out_dir):
    """All output rows per file name, in an order that does not depend on the run.

    The order of the two genes of an edge and the row order vary between runs
    (they follow set/dict iteration over pyham objects), so the genes of each
    edge are sorted and the rows of each file are sorted. The header is kept
    as the first row.
    """
    rows = {}
    for name in sorted(os.listdir(out_dir)):
        path = os.path.join(out_dir, name)
        if name.endswith(".gz"):
            with gzip.open(path, "rt") as fh:
                lines = fh.read().splitlines()
            body = []
            for line in lines[1:]:
                fields = line.split("\t")
                fields[:2] = sorted(fields[:2])
                body.append("\t".join(fields))
        else:
            with open(path) as fh:
                lines = fh.read().splitlines()
            body = lines[1:]
        rows[name] = [lines[0]] + sorted(body)
    return rows


def write_snapshot(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    # mtime=0 so that regenerating an unchanged snapshot gives identical bytes
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
        for name, lines in rows.items():
            for line in lines:
                gz.write(("%s\t%s\n" % (name, line)).encode())


def read_snapshot(path):
    rows = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            name, row = line.rstrip("\n").split("\t", 1)
            rows[name].append(row)
    return dict(rows)


def assert_matches_snapshot(out_dir, snapshot):
    """Every output row in out_dir matches the snapshot file (or rewrite it, see module doc)."""
    actual = canonical_rows(out_dir)
    if UPDATE_SNAPSHOT:
        write_snapshot(snapshot, actual)
        pytest.skip("snapshot updated: " + snapshot)
    expected = read_snapshot(snapshot)
    problems = []
    for name in sorted(set(expected) | set(actual)):
        if name not in actual:
            problems.append("%s: missing from output" % name)
        elif name not in expected:
            problems.append("%s: not in snapshot" % name)
        elif actual[name] != expected[name]:
            exp, act = set(expected[name]), set(actual[name])
            missing, extra = sorted(exp - act), sorted(act - exp)
            problems.append("%s: %d rows missing, %d extra (of %d)\n  - %s\n  + %s"
                            % (name, len(missing), len(extra), len(expected[name]),
                               "\n  - ".join(missing[:3]), "\n  + ".join(extra[:3])))
    assert not problems, "output differs from snapshot:\n" + "\n".join(problems)

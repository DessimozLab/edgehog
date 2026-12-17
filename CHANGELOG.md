# Changelog

## 0.3.0 (2026-12-17)

This release requires Python >= 3.10 and pyham >= 2.1. pyham 2.1 is
stricter: **orthoXML files with a missing duplication, which 0.2 loaded
silently, now fail with a `TaxonomicConflictError`**, listing the HOGs and
levels concerned. The predicted edge ages of `--date_edges` can become
younger, and ancestral HOGs can change for orthoXML files that skip levels
around duplications.

### Changes in results
- `--date_edges`: an edge is still traced towards the root through the
  top-down graphs, but its predicted LCA is now the oldest ancestor on this
  path whose linearized graph contains the edge. Before, edges that are in
  the top-down graphs but in none of the linearized ancestral gene orders
  (e.g. A-C after the gene B between them was lost independently in several
  lineages) were dated too old. 
  ([#65](https://github.com/DessimozLab/edgehog/issues/65),
  [#66](https://github.com/DessimozLab/edgehog/pull/66))
- pyham 2.1 fixes how the levels that an orthoXML file skips around
  duplications are filled in: pyham 2.0 could add duplications that are not
  in the file, or hide real ones. Ancestral HOGs, and thus the ancestral
  synteny graphs, can change for such files (not for `test_data`).
  ([#67](https://github.com/DessimozLab/edgehog/pull/67))

### Changed
- Requires Python >= 3.10, as pyham 2.1 does, and supports Python 3.15.
- Requires pyham >= 2.1.0, which rejects orthoXML files with a missing
  duplication (see above).
- The `oma` extra (`--hdf5`) now also installs on Python 3.13 to 3.15: it
  requires pyoma >= 0.15, which supports numpy 2.
- Allows pandas 3.
  ([#67](https://github.com/DessimozLab/edgehog/pull/67))
- The Docker image uses Python 3.14 (was 3.11) and includes the `oma` extra,
  so `--hdf5` and `--out-format HDF5` work in it.

### Development
- Tests for the `--hdf5` input and `--out-format HDF5` on a small OMA
  database in `test_data/oma-hdf5-input/`, run in CI with the `oma` extra.
- Allows pytest 9.
  ([#67](https://github.com/DessimozLab/edgehog/pull/67))

## 0.2.1 (2026-11-13)

### Changes in results
- `--phylostratify`: an edge lost because one of its genes was lost now
  counts as `lost_edges_due_to_gene_loss` also if a paralog of that gene
  survives. Before, it counted as `lost_edges_due_to_rearrangement`. On
  `test_data`, 79 of 1129 lost edges change category.
  ([#60](https://github.com/DessimozLab/edgehog/pull/60))
- `--phylostratify`: an edge to a gene without parent HOG counts as
  `gained_edges_due_to_gene_gain` independent of which of the two genes it
  is. Before, it counted as `gained_edges_due_to_rearrangement` when the gene
  without parent HOG came second. On `test_data`, 1501 of 7135 gained edges
  change category.
  ([#59](https://github.com/DessimozLab/edgehog/issues/59),
  [#60](https://github.com/DessimozLab/edgehog/pull/60))

### Fixes
- `--phylostratify` no longer searches the whole gene family for every lost
  edge, which made it take days on large datasets.
  ([#60](https://github.com/DessimozLab/edgehog/pull/60))

### Development
- `tests/test_pipeline.py` compares the complete output on `test_data`
  against a snapshot.
- CI actions updated: `astral-sh/setup-uv` 10.3.3
  ([#56](https://github.com/DessimozLab/edgehog/pull/56)),
  `sigstore/cosign-installer` 4.1.3
  ([#57](https://github.com/DessimozLab/edgehog/pull/57)) and
  `docker/login-action` 4.8.0
  ([#58](https://github.com/DessimozLab/edgehog/pull/58)).

## 0.2.0 (2026-10-28)

This release fixes several deviations from the algorithm described in the
Supplementary Information of the edgeHOG paper
([doi:10.1038/s41559-025-02818-0](https://doi.org/10.1038/s41559-025-02818-0))
and bugs in reading the input (tracked in
[#43](https://github.com/DessimozLab/edgehog/issues/43)). **The inferred
ancestral synteny graphs change for existing datasets**, mostly because of
the gene order of unsorted GFF files.

### Changes in results
- Extant genes are ordered by contig and genomic coordinates before adjacent
  genes are linked. Before, the order of the GFF file was used, which links
  wrong genes if the GFF is not sorted. On `test_data`, about 27% of the
  linearized ancestral edges change.
  ([#40](https://github.com/DessimozLab/edgehog/issues/40),
  [#46](https://github.com/DessimozLab/edgehog/pull/46))
- The orientation of an extant edge uses the strand of the previous linked
  gene, not of a gene skipped because it is missing from the orthoXML.
  ([#40](https://github.com/DessimozLab/edgehog/issues/40),
  [#46](https://github.com/DessimozLab/edgehog/pull/46))
- Bottom-up phase: if the edge reconnecting the neighbors of a gene without
  parent HOG already exists, the minimal weight of the two removed edges is
  added to it, as described in the paper. Before, it was left unchanged, and
  the two removed edges could be pruned in the top-down phase. For gaps of
  three or more genes, all real edges are now mapped to their reconnected
  edge, independent of the order in which the genes are removed.
  ([#38](https://github.com/DessimozLab/edgehog/issues/38),
  [#51](https://github.com/DessimozLab/edgehog/pull/51))
- Top-down phase with `--orient_edges`: orientation contexts not supported
  by two children or by the parent are reset to 0, as described in the paper;
  if none is supported, they stay unchanged. Before, the bottom-up contexts
  were kept. `nb_internal_nodes_from_ancestor_with_updated_weight` no longer
  depends on `--orient_edges`.
  ([#36](https://github.com/DessimozLab/edgehog/issues/36),
  [#49](https://github.com/DessimozLab/edgehog/pull/49))
- Linearization: removed edges are reintroduced by descending weight, then by
  descending weight of the resulting connected component (the second
  criterion was inverted), and no longer when they would close a cycle.
  Ties are broken in a deterministic order.
  ([#37](https://github.com/DessimozLab/edgehog/issues/37),
  [#50](https://github.com/DessimozLab/edgehog/pull/50))
- With pyham 2, ancestral genes follow the HOGs of the orthoXML. pyham 1
  added spurious ancestral genes without edges for some families with
  duplications. Some HOG labels in the output change, as pyham 2 gives HOGs
  of paralogous branches their own ids.
  ([#48](https://github.com/DessimozLab/edgehog/pull/48))

### Added
- `--species_tree` is optional if the orthoXML contains a `<taxonomy>`
  section (e.g. orthoXML exported from the OMA browser). If both are given,
  the species tree is used.
  ([#48](https://github.com/DessimozLab/edgehog/pull/48))
- Support for Python 3.13 and 3.14. The `oma` extra (needed for `--hdf5`)
  is only available for Python < 3.13, because pyoma requires numpy < 2.
- CDS-only GFF files without `protein_id` (e.g. Prodigal output) and GFF3
  files with a `##FASTA` section can be read. For Prodigal IDs, the protein
  ID is `<contig>_<orf number>`, as in the headers of Prodigal's protein
  fasta. ([#41](https://github.com/DessimozLab/edgehog/issues/41),
  [#45](https://github.com/DessimozLab/edgehog/pull/45))

### Changed
- Depends on pyham 2 and ete4 instead of pyham 1 and ete3. ete4 is only
  distributed as source, so installing edgehog needs a C compiler.
  ([#48](https://github.com/DessimozLab/edgehog/pull/48))
- GFF lookup: each GFF file is attributed to the longest genome name it
  starts with, and `<name>.gff` / `<name>.gff3` is preferred. Only files
  ending in `.gff` or `.gff3`, optionally compressed (`.gz`, `.bz2`, `.xz`,
  `.zip`), are considered. If several files remain for a genome, edgehog exits
  with an error listing them; before, it used the first one in directory
  order. ([#42](https://github.com/DessimozLab/edgehog/issues/42),
  [#44](https://github.com/DessimozLab/edgehog/pull/44))
- For CDS lines with an `ID` but no `protein_id`, the ID is used as protein
  ID (unless it is in Prodigal's format). Before, it was truncated to
  `<contig>_<second part of the ID>`, which failed for IDs without `_`.
  ([#45](https://github.com/DessimozLab/edgehog/pull/45))
- In the output TSV files, the two genes of an edge can be written in either
  order, and `weight` is written as an integer when a graph has no singletons.

### Fixed
- A missing GFF file exits with an error message instead of raising
  `IndexError`. ([#44](https://github.com/DessimozLab/edgehog/pull/44))
- A genome whose name is a prefix of another genome's name (`HUMAN` and
  `HUMAN2`) could read the other genome's GFF.
  ([#44](https://github.com/DessimozLab/edgehog/pull/44))

### Development
- Build and dependency management switched from poetry to uv.
  ([#34](https://github.com/DessimozLab/edgehog/pull/34))
- Unit test suite for GFF parsing and every inference phase, including the
  example of Fig. 2 of the paper.
  ([#35](https://github.com/DessimozLab/edgehog/pull/35))

Multi pathway heatmap checks
===========================

The existing Single endpoint and R script remain separate. Multi accepts POST
`/api/multi_pathway_heatmap/` with `workspace`, `method`, `combo_name`, `ontology`,
`database`, `pathway_ids` (at least two distinct IDs), and `pathway_geneid_type`.
GO supports BP/CC/MF; Reactome ignores the supplied ontology and uses Reactome.

The API stages input symlinks in a temporary workspace, executes R with seven
arguments, and returns only that request's SVG and three CSV files as a ZIP.
The temporary workspace is removed after the response. The frontend saves the
archive under the selected analysis's `multi_heatmap/<selection-hash>/` directory.
Common genes appear once per selected pathway. `heatmap_rows.csv` relates each
unique matrix row ID to its pathway, expression ID and display label.

Rebuild the backend image to install ComplexHeatmap/circlize and the explicitly
listed R dependencies. No changes to the Single API are required.

From the backend directory:

```sh
python -m pytest tests/test_multi_pathway_heatmap.py -q
Rscript tests/test_multi_pathway_heatmap.R
```

The Python tests use a mocked R process to cover request validation, GO/Reactome
argument mapping, archive isolation, cleanup, errors and timeouts. The R test
uses synthetic enrichment and expression data to render both database variants
and check repeated genes and output tables without changing user analysis files.

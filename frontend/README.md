# Frontend

Run the combined application from the repository root with
`docker compose up -d --build`. The image includes the application code,
assets and default settings; Python dependencies are declared in
`requirements_streamlit.txt`. The frontend shares `../backend/users` with the
backend. Set `INTERNAL_API_KEY` in the repository-root `.env` file.
If Google login is enabled, configure `.streamlit/secrets.toml` locally; secrets,
user data and local logs are excluded from the image.

### Microbiome workspace

Microbiome inputs and results are stored inside the current workspace's
`microbiome/` directory, alongside `mrna/` and `microrna/`.
It contains `asv/` (QC, filtering, normalization and diversity results),
`taxonomy/` (composition results), `metadata/`, `functional_prediction/`
(including PICRUSt2 jobs) and `metadata_association/`.
Existing microbiome folders at the workspace root must be moved into
`microbiome/` to reuse them; move PICRUSt2 jobs only after they have finished.

### Microbiome functional prediction (16S)

The **Functional Prediction** page runs PICRUSt2 from a raw ASV count CSV and
matching representative sequence FASTA, or imports existing MetaCyc results
(`pathways_out/path_abun_unstrat.tsv.gz`). Build and start the unified application from the repository root with
`docker compose up -d --build`.
The frontend uses `FASTAPI_MICROBIOME_FUNCTIONAL` (default
`http://design-pathway-backend:8000/api/microbiome-functional/`).
Choose an existing count CSV or upload a new one, upload FASTA, validate, then
start analysis. Aligned FASTA requires explicit gap removal; original unaligned
ASV sequences are preferred. Missing ASV sequences, duplicate IDs, noninteger
counts and zero-total rows/columns are rejected. Extra FASTA sequences are
reported and omitted. Jobs are polled every 10 seconds; completed results are
loaded with the result button. Inputs, command, software version, logs and raw
outputs persist in `microbiome/functional_prediction/jobs/<job_id>/`. Only one job runs at
a time per service; restarting the server marks interrupted jobs as failed.
The service runs EC/MetaCyc prediction with PICRUSt2 2.6.2; CPU count and NSTI
threshold are configurable. It uses PICRUSt2 bundled default reference files.
The timeout defaults to 24 hours (`PICRUST2_TIMEOUT_SECONDS`).
TSV/CSV tables with a pathway ID first column, sample abundance columns, and an
optional `description` column are also supported. Optionally upload
`EC_metagenome_out/weighted_nsti.tsv.gz` (sample ID and weighted NSTI columns).

Results persist under the current workspace's `microbiome/functional_prediction/` directory.
Metadata is read from the existing microbiome upload. Samples match by exact ID;
unmatched samples are reported and excluded from group comparisons. The page
provides prevalence filtering, relative abundance / row Z-score heatmaps,
pathway bar plots and MetaCyc links, CSV exports, and optional NSTI plots.

Two-group comparisons use sample-level predicted abundance through ggpicrust2/LinDA
in the backend, with Benjamini–Hochberg correction and at least two matched samples
per group. LinDA uses fixed pseudocount 0.5 without winsorization or adaptive correction.
Covariates, paired samples and repeated measures are not adjusted for. The page
separates sample and group results into Configure, Run, Result and Download tabs,
with CSV/ZIP exports and group comparison plots.

## Advanced: Transcription Factor

In the mRNA workflow, **Advanced → Transcription Factor** follows Ridgeplot.
Select an existing statistical result containing `SYMBOL` and signed Wald `stat` columns.
These columns are required and fixed; CSV upload and column selection are not available.
Choose human/mouse and minimum targets.
The backend runs decoupler ULM with commercial-filtered CollecTRI. Results include an activity chart,
a table with BH-adjusted p-values, and a ZIP with the network and provenance.
`FASTAPI_TRANSCRIPTION_FACTOR` optionally overrides the default backend endpoint
`http://design-pathway-backend:8000/api/transcription-factor/`.

TF requests send only `workspaceid`, the statistical result name as `method` (for example
`wald_case_control`), `organism`, and `min_targets`. The backend reads the saved result;
TF inference remains ULM. No CSV or column names are sent.

TF results persist under the selected statistical method directory in `transcription_factor/`:
`tf_activity.csv`, `collectri_commercial.csv`, `metadata.json`, optional `resource_licenses.json`,
and `transcription_factor_results.zip`. The frontend reads the selected method’s saved ZIP
so results remain available after a session restart. Re-running replaces files for that method.

## Microbiome metadata association

Metadata Association links ASV, taxonomy or predicted pathway abundance with continuous
metadata. Spearman provides unadjusted rank correlations; MaAsLin2 supports numeric
and categorical covariates. Samples are aligned by ID, missing values are reported,
and BH FDR is applied across valid feature/variable tests. At least five complete
samples and three distinct target values are required. The page provides result
tables, heatmaps, scatter plots and ZIP exports. The backend endpoint is
`POST /api/microbiome-association/`.

Alpha/beta diversity covariate adjustment and taxonomy composition/MaAsLin2 analyses
follow the `microbiome_lee` implementation. These were already present in `main`.

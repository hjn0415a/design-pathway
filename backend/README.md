# Backend
### PICRUSt2 functional prediction (16S)

PICRUSt2 2.6.2 runs in the FastAPI backend's Python/R environment without Conda.
From the repository root, build and start the application with `docker compose up -d --build`.
The API is available at `http://design-pathway-backend:8000/api/microbiome-functional/`.
The build installs EPA-ng, phylogenetic gappa, HMMER, castor and checksum-verified
reference files, and checks the runtime dependencies. No separate PICRUSt2 service is needed.
Local installations can use `picrust2_pipeline.py` on PATH or set `PICRUST2_EXECUTABLE`.
Restarted workers are not resumed; start a new job after an interruption.

Endpoints: `GET /health`, `POST /validate`, `POST /` (multipart raw count CSV,
FASTA, workspace, strip_gaps, threads, max_nsti), `GET /{job_id}` and
`GET /{job_id}/results`, and `POST /group-analysis`. The results endpoint returns MetaCyc abundance, weighted NSTI,
and command/version provenance. API jobs require every count-table ASV to have
a matching FASTA ID. Extra FASTA records are reported and omitted; aligned
FASTA requires explicit gap removal. Gap removal cannot restore sequence lost
during alignment. Use the original unaligned representative sequences when
available. No normalized/relative abundance table should be used as count input.

`PICRUST2_MAX_THREADS` defaults to 4 and `PICRUST2_TIMEOUT_SECONDS` to 86400.
The installer applies the bundled EPA-ng ARM build fixes and a PICRUSt2 patch
that defaults placement batches to 500 sequences (`PICRUST2_CHUNK_SIZE` overrides
this). Source versions and archive checksums are pinned in
`scripts/install_picrust2.sh`; Python dependencies are in
`requirements_fastapi.txt` and `requirements_picrust2.txt`, and runtime R
packages are installed and checked in `Dockerfile`.
The unified `Dockerfile` and `fastapi` Compose service are the supported deployment;
`Dockerfile.picrust2` is a legacy isolated-service recipe and is not used by Compose.
Only one job runs at a time. Input tables and FASTA are stored per job and the
pipeline receives TSV counts with matching IDs. Pipeline errors and log tails
are exposed to the UI; failed jobs never replace previously loaded results.

Group comparisons use sample-level predicted abundance with ggpicrust2/LinDA and BH FDR.
`POST /group-analysis` accepts pathways CSV, metadata CSV, group_col, reference,
comparison, fdr and top_n. At least two matched samples per group are required.
The analysis uses fixed pseudocount 0.5, no winsorization or adaptive correction,
and no covariate/repeated-measure adjustment. Statistics cover all input pathways;
top_n limits plotted features only. CSV tables, plots, settings and logs are returned.

## Transcription factor activity (Advanced)

`POST /api/transcription-factor/` accepts multipart `file` (full differential-expression CSV),
`gene_column`, `statistic_column` (signed Wald statistic recommended, or log2 fold change),
`organism` (`human`/`mouse`) and `min_targets` (default 5).
Install `requirements_fastapi.txt` or rebuild the backend image. A bundled, evidence-filtered commercial snapshot supports human analysis without a live OmniPath query. Mouse orthology translation needs internet access.
The analysis uses decoupler 2 ULM and uses only commercially supported CollecTRI evidence; live API fallback uses `license="commercial"`;
no academic fallback or VIPER is used. Gene identifiers must be species-matched symbols.
Do not prefilter to significant DEGs or use raw counts/LRT statistics. Duplicate symbols retain the
largest absolute statistic; nonfinite statistics and empty symbols are removed.
The ZIP includes TF activities, BH-adjusted p-values, target coverage, the retrieved network,
and run metadata. Preserve source attribution and original resource terms when redistributing.
References: https://decoupler.scverse.org/en/stable/api/generated/decoupler.op.collectri.html
and https://doi.org/10.1093/nar/gkad841.

The network is fetched directly from OmniPath because decoupler 2.2.0 `op.collectri` accepts
but does not apply its license argument when downloading the Zenodo network.

For resilience to OmniPath 502 outages, `database/collectri/` contains a snapshot built from the official
2026-06-24 archive. `scripts/build_collectri_commercial.py` retains only positive/negative evidence
in the collectri dataset via CollecTRI whose source license metadata explicitly says commercial.
Unknown licenses, unsigned edges and conflicting commercial signs are excluded. Per-resource licenses,
archive URL and filtering rules are included in `provenance.json` and every result ZIP.
Regenerate by downloading the archive URL in that JSON, then running the build script with its local path.

TF endpoint form fields: `workspaceid`, `method` (statistical result name, e.g.
`wald_case_control`), `organism`, `min_targets`. It reads fixed `SYMBOL`/`stat` columns
from `users/<workspaceid>/mrna/csv-files/output/<method>/merged_results_<method>.csv`
`USERS_ROOT` overrides the users directory;
default is `/users` when mounted, otherwise the backend `users` directory.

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

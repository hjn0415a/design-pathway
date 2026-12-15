# Admin-assigned customer datasets

Both repositories use the `feature/tester-datasets` branch. Restart the backend
and Streamlit after deploying both changes. No new Python runtime dependencies
are required. Back up the account SQLite database before deployment; startup
adds `users.role` (default `user`) and the `datasets` table idempotently.

## Workflow

1. The customer signs in once so the account appears in the administrator list.
2. In subscription administration, use the tester/data section to select the
   customer and save the `tester` role.
3. Assign one workspace or select the customer's existing workspace.
4. Select mRNA or microRNA, a CSV format, and a display name; upload the CSV.
   Registration succeeds only after validation. A rejected file creates no
   dataset record.
5. The customer opens that workspace and the matching File Upload page. Clicking
   an assigned-data button prepares the CSV on both the backend and frontend.
6. Select the displayed `dataset_<id>.csv` in Statistical analysis. For results,
   uncheck statistical analysis; for counts/expression, choose an appropriate
   analysis method and control group as in the existing workflow.

## Rules and storage

- Testers can analyze without a subscription, but cannot create their own
  workspaces. The admin can assign at most one. Converting an existing user with
  more than one workspace is rejected without deleting anything.
- Returning to `user` preserves workspaces, datasets, and results; the cap becomes
  the default 10, including the existing workspace. Regular subscription access
  rules apply again. Changing roles does not create a subscription.
- Permissions refresh on each Streamlit interaction. The new dataset API also
  checks access on listing and activation.
- Existing 14-day workspace expiry and renewal rules remain in effect. Deleting
  or expiring a workspace cascades dataset records and removes its backend files.
- One dataset is one CSV in this implementation. Metadata includes workspace,
  display name, analysis mode, format, original filename, uploader, registration
  time, and dimensions. Immutable originals live at
  `$USERS_ROOT/<workspace>/_datasets/<dataset>.csv`.
- Selected files are copied into the existing `mrna/csv-files` or
  `microrna/csv-files` folder, preserving other files and analysis results.
- CSVs must be UTF-8, at most 50 MiB, with unique, nonempty headers and consistent
  row widths. mRNA requires ENSEMBL, SYMBOL, or ENTREZID; microRNA requires miRNA.
- Counts/expression require the identifier as the first column, unique identifiers,
  a first data row of sample groups (annotation cells empty), at least two groups,
  replication, and finite sample values. Counts must be nonnegative integers.
- Results require log2FoldChange and padj, with at least one finite pair and
  available padj values in [0, 1]. Missing DESeq2 statistics are allowed; malformed
  numeric text and infinities are rejected.
- Microbiome datasets are not registered by this feature; its existing upload
  workflow remains unchanged.

## Authentication boundary

New endpoints use the existing `X-Internal-Key` account API contract. User IDs
come from authenticated Streamlit session state; they must not be accepted from
an untrusted browser as authenticated identity. Admin writes also check the
actor's admin flag. The key remains server-side. Existing legacy analysis/upload
APIs have not been converted to per-user authentication by this change; keep the
analysis backend on a trusted network / behind the deployment's access controls.

## Verification

Run `python -m pytest tests/test_tester_datasets.py tests/test_tester_ui.py -q`.
UI tests use Streamlit AppTest and require the sibling `frontend`
checkout. Tests use temporary SQLite databases and files, never live accounts.
They cover role transitions, 1/10 workspace caps, owner isolation, validation,
activation, expiry/deletion cleanup, migration, and the customer/admin components.
R statistical computations and real Google login require deployment verification.

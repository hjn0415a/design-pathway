"""Contrast-level TF activity using commercial-filtered CollecTRI and ULM."""
import io
import json
import logging
import os
import re
import zipfile
from pathlib import Path
from importlib.metadata import version

import numpy as np
import pandas as pd
import requests
from fastapi import APIRouter, Form, HTTPException
from fastapi.responses import Response

SNAPSHOT_DIR = Path(__file__).resolve().parents[1] / "database" / "collectri"

USERS_ROOT = Path(os.getenv("USERS_ROOT", "/users" if Path("/users").is_dir() else str(Path(__file__).resolve().parents[1] / "users")))

router = APIRouter(prefix="/transcription-factor", tags=["Transcription Factor"])


def prepare_signature(frame, gene_column, statistic_column):
    if gene_column == statistic_column or not {gene_column, statistic_column} <= set(frame.columns):
        raise ValueError("Select distinct gene symbol and statistic columns.")
    genes = frame[gene_column].astype("string").str.strip()
    values = pd.to_numeric(frame[statistic_column], errors="coerce")
    valid = genes.notna() & genes.ne("") & np.isfinite(values)
    clean = pd.DataFrame({"gene": genes[valid], "value": values[valid]})
    # Keep the strongest statistic for duplicate symbols, deterministically.
    clean = clean.iloc[np.argsort(-clean.value.abs().to_numpy(), kind="stable")]
    clean = clean.drop_duplicates("gene").set_index("gene").value
    if len(clean) < 3 or clean.nunique() < 2:
        raise ValueError("At least three unique gene symbols with varying finite statistics are required.")
    return pd.DataFrame([clean.to_dict()], index=["contrast"]), len(frame) - len(clean)


def fetch_commercial_collectri(dc, organism):
    snapshot = SNAPSHOT_DIR / "collectri_commercial.csv"
    if snapshot.exists():
        net = pd.read_csv(snapshot)
        if organism != "human":
            net = dc.op.translate(net, columns=["source", "target"], target_organism=organism)
        return net
    # decoupler 2.2 op.collectri accepts license but downloads an unfiltered
    # Zenodo file. Query OmniPath directly so the server enforces the filter.
    response = requests.get(
        "https://omnipathdb.org/interactions",
        params={"datasets": "collectri", "license": "commercial",
                "genesymbols": "1", "fields": "references,sources", "format": "tsv"},
        timeout=(10, 120),
    )
    response.raise_for_status()
    raw = pd.read_csv(io.StringIO(response.text), sep="\t")
    required = {"source_genesymbol", "target_genesymbol", "is_stimulation", "is_inhibition"}
    if not required <= set(raw.columns):
        raise RuntimeError("Unexpected OmniPath commercial response schema")
    net = raw.rename(columns={"source_genesymbol": "tf_symbol", "target_genesymbol": "gene_symbol"})
    net["weight"] = np.where(pd.to_numeric(net.is_inhibition, errors="raise").astype(bool), -1.0, 1.0)
    # Retain source IDs, evidence references and resources for attribution.
    net = net.rename(columns={"source": "source_id", "target": "target_id",
                              "tf_symbol": "source", "gene_symbol": "target"})
    net = net.dropna(subset=["source", "target"]).drop_duplicates(["source", "target"])
    if organism != "human":
        net = dc.op.translate(net, columns=["source", "target"], target_organism=organism)
    return net


def infer_activity(dc, matrix, organism, min_targets):
    net = fetch_commercial_collectri(dc, organism)
    if net.empty or not {"source", "target", "weight"} <= set(net.columns):
        raise ValueError("No valid commercial CollecTRI network was returned.")
    overlap = net[net.target.isin(matrix.columns)]
    counts = overlap.groupby("source").target.nunique()
    eligible = counts[counts >= min_targets].index
    if len(eligible) == 0:
        raise ValueError("Insufficient matching targets. Check organism, gene symbols, and minimum targets.")
    net = net[net.source.isin(eligible)].copy()
    scores, padj = dc.mt.ulm(matrix, net, tmin=min_targets)
    results = pd.DataFrame({"TF": scores.columns, "activity": scores.iloc[0].values,
                            "padj": padj.reindex(columns=scores.columns).iloc[0].values})
    results["matched_targets"] = results.TF.map(counts)
    results = results.replace([np.inf, -np.inf], np.nan).dropna(subset=["activity", "padj"])
    if results.empty:
        raise ValueError("No finite TF activities could be inferred from this signature.")
    return results.sort_values(["padj", "TF"]), net, int(overlap.target.nunique())


def infer_ora(dc, background_frame, deg_frame, organism, min_targets):
    from scipy.stats import fisher_exact, false_discovery_control

    if "SYMBOL" not in background_frame.columns or "SYMBOL" not in deg_frame.columns:
        raise ValueError("ORA requires SYMBOL in the saved background and DEG results.")
    # The saved file already defines eligibility; do not filter it by padj again.
    background = set(background_frame.SYMBOL.dropna().astype(str).str.strip()) - {""}
    deg = set(deg_frame.SYMBOL.dropna().astype(str).str.strip()) - {""}
    if not deg or not deg <= background or len(deg) >= len(background):
        raise ValueError("DEG must be a nonempty proper subset of the saved background genes.")
    net = fetch_commercial_collectri(dc, organism)
    overlap = net[net.target.isin(background)].drop_duplicates(["source", "target"])
    counts = overlap.groupby("source").target.nunique()
    eligible = counts[counts >= min_targets].index
    if len(eligible) == 0:
        raise ValueError("Insufficient matching targets in the background.")
    rows = []
    for tf, group in overlap[overlap.source.isin(eligible)].groupby("source"):
        targets = set(group.target)
        hits = targets & deg
        a, b = len(hits), len(deg - targets)
        c, d = len(targets - deg), len(background - (targets | deg))
        _, pvalue = fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({"TF": tf, "fold_enrichment": (a / len(deg)) / (len(targets) / len(background)),
                     "pvalue": pvalue, "matched_targets": len(targets), "overlap_degs": a,
                     "target_genes": ";".join(sorted(hits))})
    results = pd.DataFrame(rows)
    results["padj"] = false_discovery_control(results.pvalue.to_numpy(), method="bh")
    details = {"background_genes": len(background), "deg_genes": len(deg),
               "background_rule": "Unique nonempty SYMBOL from the saved DEG background file",
               "test": "one-sided Fisher exact (greater), BH across all eligible TFs; regulation signs ignored"}
    return results.sort_values(["padj", "TF"]), net[net.source.isin(eligible)].copy(), int(overlap.target.nunique()), details


@router.post("/")
def run_transcription_factor(
    workspaceid: str = Form(...), method: str = Form(...),
    organism: str = Form("human"),
    min_targets: int = Form(5),
    tf_method: str = Form("ULM"), deg_filter: str = Form(""),
):
    if tf_method not in {"ULM", "ORA"}:
        raise HTTPException(400, "Choose ULM or ORA.")
    if organism not in {"human", "mouse"} or not 3 <= min_targets <= 100:
        raise HTTPException(400, "Choose human/mouse and minimum targets between 3 and 100.")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value) for value in (workspaceid, method)):
        raise HTTPException(400, "Invalid workspaceid or method.")
    if method.upper() == "LRT":
        raise HTTPException(400, "LRT is not a signed statistic. Select a directional analysis result.")
    input_path = (USERS_ROOT / workspaceid / "mrna" / "csv-files" / "output" / method / f"merged_results_{method}.csv").resolve()
    if not input_path.is_relative_to((USERS_ROOT / workspaceid).resolve()):
        raise HTTPException(400, "Analysis result must remain inside the workspace.")
    gene_column, statistic_column = "SYMBOL", "stat"
    try:
        registry_path = input_path.parent.parent / "analysis_info.csv"
        if (input_path.parent / "venn_info.csv").is_file():
            raise ValueError("Venn Comparison results are not supported for transcription factor analysis.")
        if registry_path.is_file():
            records = pd.read_csv(registry_path, dtype=str, keep_default_na=False).to_dict("records")
            if any(record.get("record_type") == "venn" and method in
                   (record.get("analysis_type"), record.get("deg_method")) for record in records):
                raise ValueError("Venn Comparison results are not supported for transcription factor analysis.")
        if tf_method == "ULM":
            if not input_path.is_file():
                raise HTTPException(404, "Statistical analysis result not found in this workspace.")
            frame = pd.read_csv(input_path)
            missing = {gene_column, statistic_column} - set(frame.columns)
            if missing:
                raise ValueError(f"Required columns missing: {', '.join(sorted(missing))}.")
            matrix, removed = prepare_signature(frame, gene_column, statistic_column)
        else:
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", deg_filter):
                raise ValueError("Select a saved DEG filter.")
            deg_path = (input_path.parent / "deg" / deg_filter / "filtered_gene_list.csv").resolve()
            if not deg_path.is_relative_to(input_path.parent) or not deg_path.is_file():
                raise ValueError("Saved DEG result not found inside this analysis method.")
            deg_frame = pd.read_csv(deg_path)
            pvalue_column = "pvalue" if re.search(r"_pvalue(?:_(?:up|down))?$", deg_filter) else "padj"
            background_path = (input_path.parent / "deg" / f"background_{pvalue_column}.csv").resolve()
            if not background_path.is_relative_to(input_path.parent) or not background_path.is_file():
                raise ValueError(f"Saved background_{pvalue_column}.csv not found. Run DEG extraction to generate the background file.")
            frame = pd.read_csv(background_path)
    except (ValueError, UnicodeError, pd.errors.ParserError) as exc:
        raise HTTPException(400, str(exc)) from exc
    try:
        import decoupler as dc
    except ImportError as exc:
        raise HTTPException(503, "Install backend requirements including decoupler, then restart.") from exc
    try:
        ora_details = {}
        if tf_method == "ULM":
            results, net, matched = infer_activity(dc, matrix, organism, min_targets)
        else:
            results, net, matched, ora_details = infer_ora(dc, frame, deg_frame, organism, min_targets)
    except ValueError as exc:
        raise HTTPException(400, str(exc)) from exc
    except Exception as exc:
        logging.getLogger(__name__).exception("Commercial CollecTRI inference failed")
        raise HTTPException(502, "CollecTRI retrieval or TF inference failed. Check OmniPath connectivity and backend logs.") from exc
    metadata = {"workspaceid": workspaceid, "analysis_method": method,
                "method": "decoupler ULM" if tf_method == "ULM" else "TF ORA", "tf_method": tf_method, "decoupler_version": version("decoupler"),
                "resource": "CollecTRI", "license_filter": "commercial", "organism": organism,
                "gene_column": gene_column, "statistic_column": statistic_column,
                "min_targets": min_targets, "input_genes": matrix.shape[1] if tf_method == "ULM" else ora_details["background_genes"],
                "removed_rows": removed if tf_method == "ULM" else len(frame) - ora_details["background_genes"], "matched_genes": matched,
                "resource_url": "https://omnipathdb.org/interactions?datasets=collectri&license=commercial",
                "network_retrieval": "Bundled commercial evidence snapshot" if (SNAPSHOT_DIR / "collectri_commercial.csv").exists() else "OmniPath API (server-side commercial filter)",
                "citation": "https://doi.org/10.1093/nar/gkad841",
                "license_note": "Commercial-filtered interactions; retain original resource attribution and license terms."}
    metadata.update(ora_details)
    if tf_method == "ORA":
        metadata.update(deg_filter=deg_filter, statistic_column=None,
                        background_file=background_path.relative_to(input_path.parent).as_posix(),
                        pvalue_column=pvalue_column)
    provenance = SNAPSHOT_DIR / "provenance.json"
    if provenance.exists():
        metadata["network_provenance"] = json.loads(provenance.read_text())
    output = io.BytesIO()
    with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("tf_activity.csv" if tf_method == "ULM" else "tf_ora.csv", results.to_csv(index=False))
        archive.writestr("collectri_commercial.csv", net.to_csv(index=False))
        archive.writestr("metadata.json", json.dumps(metadata, indent=2))
        if provenance.exists():
            archive.writestr("resource_licenses.json", provenance.read_text())
    result_dir = (input_path.parent / "transcription_factor" / "ora" / deg_filter).resolve() if tf_method == "ORA" else (input_path.parent / "transcription_factor").resolve()
    if not result_dir.is_relative_to(input_path.parent):
        raise HTTPException(400, "Result directory must remain inside the analysis method directory.")
    result_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(output.getvalue())) as archive:
        for name in archive.namelist():
            (result_dir / name).write_bytes(archive.read(name))
    (result_dir / "transcription_factor_results.zip").write_bytes(output.getvalue())
    return Response(output.getvalue(), media_type="application/zip",
                    headers={"Content-Disposition": 'attachment; filename="transcription_factor_results.zip"'})

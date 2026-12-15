import io
import json
import zipfile
from pathlib import Path
from typing import Literal

import networkx as nx
import pandas as pd
import plotly.graph_objects as go
from fastapi import APIRouter, HTTPException
from fastapi.responses import StreamingResponse
from pydantic import BaseModel, Field


router = APIRouter()


class PathwayNetworkRequest(BaseModel):
    workspace: str
    database: Literal["GO", "Reactome"] = "GO"
    ontology: Literal["BP", "CC", "MF", "Reactome"]
    pathway_id: str = Field(min_length=1)
    width: int = Field(default=1100, ge=400, le=3000)
    height: int = Field(default=800, ge=400, le=3000)


def read_csv(path: Path, root: Path) -> pd.DataFrame:
    if not path.resolve().is_relative_to(root) or not path.is_file():
        raise HTTPException(status_code=400, detail=f"Required result not found: {path.name}")
    data = pd.read_csv(path, dtype=str)
    data.columns = data.columns.str.strip()
    return data


def require_columns(data: pd.DataFrame, required: set[str], label: str) -> None:
    missing = required - set(data.columns)
    if missing:
        raise HTTPException(status_code=400, detail=f"{label} missing columns: {', '.join(sorted(missing))}")


def node_color(value) -> str:
    if pd.isna(value) or value == 0:
        return "#999999"
    return "#E06666" if value > 0 else "#6699E0"


@router.post("/pathway-mirna-network")
def generate_pathway_mirna_network(req: PathwayNetworkRequest):
    if (req.database == "Reactome") != (req.ontology == "Reactome"):
        raise HTTPException(status_code=400, detail="Database and pathway result do not match.")

    root = (Path(req.workspace).resolve() / "mrna-micro").resolve()
    compare_dir = root / "enrichment_compare" / req.database

    params = read_csv(compare_dir / "parameters.csv", root)
    if params.empty:
        raise HTTPException(status_code=400, detail="Compare input parameters not found.")
    require_columns(params, {"mrna_input", "mirna_input", "target_input", "readable", "keyType"}, "Compare parameters")
    params = params.iloc[0]

    gene_key = "SYMBOL" if str(params["readable"]).strip().lower() == "true" else str(params["keyType"]).strip()
    if not gene_key:
        raise HTTPException(status_code=400, detail="Compare key type not found.")

    enrichment = read_csv(compare_dir / f"{req.ontology}_compare_result.csv", root)
    require_columns(enrichment, {"ID", "geneID"}, "Enrichment result")
    pathway = enrichment[enrichment["ID"] == req.pathway_id]
    if pathway.empty:
        raise HTTPException(status_code=400, detail="Pathway not found in the selected enrichment result.")
    pathway_genes = set(pathway["geneID"].dropna().str.split("/").explode().str.strip())

    def input_path(column: str) -> Path:
        value = str(params[column]).strip()
        if not value or value in {".", ".."}:
            raise HTTPException(status_code=400, detail=f"Invalid compare input path: {column}")
        return compare_dir / value

    genes = read_csv(input_path("mrna_input"), root)
    mirnas = read_csv(input_path("mirna_input"), root)
    targets = read_csv(input_path("target_input"), root)

    require_columns(genes, {gene_key, "log2FoldChange"}, "mRNA DEG")
    require_columns(mirnas, {"miRNA", "log2FoldChange"}, "miRNA DEG")
    require_columns(targets, {gene_key, "miRNA"}, "miRNA targets")

    def expand_ids(data: pd.DataFrame) -> pd.DataFrame:
        data = data.copy()
        data[gene_key] = data[gene_key].str.split(r"[;,\s]+")
        return data.explode(gene_key).dropna(subset=[gene_key])

    genes = expand_ids(genes)
    genes = genes[genes[gene_key].isin(pathway_genes)].copy()
    if genes.empty:
        raise HTTPException(status_code=400, detail="No mRNA DEGs match this pathway and gene ID type.")
    duplicated_genes = sorted(genes.loc[genes.duplicated(gene_key, keep=False), gene_key].dropna().unique())
    if duplicated_genes:
        raise HTTPException(status_code=400, detail=f"Duplicate mRNA DEG IDs found: {', '.join(duplicated_genes[:20])}")

    genes["log2FoldChange"] = pd.to_numeric(genes["log2FoldChange"], errors="coerce")
    mirnas["log2FoldChange"] = pd.to_numeric(mirnas["log2FoldChange"], errors="coerce")
    mirnas = mirnas.dropna(subset=["miRNA"])
    duplicated_mirnas = sorted(mirnas.loc[mirnas.duplicated("miRNA", keep=False), "miRNA"].dropna().unique())
    if duplicated_mirnas:
        raise HTTPException(status_code=400, detail=f"Duplicate miRNA DEG IDs found: {', '.join(duplicated_mirnas[:20])}")
    mirnas = mirnas.set_index("miRNA")

    targets = expand_ids(targets)
    links = targets[targets[gene_key].isin(genes[gene_key]) & targets["miRNA"].isin(mirnas.index)]
    links = links[["miRNA", gene_key]].drop_duplicates()
    if links.empty:
        raise HTTPException(status_code=400, detail="No miRNA-target links match the selected pathway and DEG sets.")

    graph = nx.Graph()
    for _, row in genes.iterrows():
        label = row.get("SYMBOL") if pd.notna(row.get("SYMBOL")) else row[gene_key]
        graph.add_node(f"gene:{row[gene_key]}", label=label, type="mRNA", log2FoldChange=row["log2FoldChange"])
    for mirna in links["miRNA"].unique():
        row = mirnas.loc[mirna]
        graph.add_node(f"mirna:{mirna}", label=mirna, type="miRNA", log2FoldChange=row["log2FoldChange"])
    graph.add_edges_from((f"mirna:{row['miRNA']}", f"gene:{row[gene_key]}") for _, row in links.iterrows())

    mirna_nodes = [node for node, data in graph.nodes(data=True) if data["type"] == "miRNA"]
    positions = nx.bipartite_layout(graph, mirna_nodes)
    edges = [(a, b) if a.startswith("mirna:") else (b, a) for a, b in graph.edges()]
    figure = go.Figure(go.Scatter(
        x=[x for a, b in edges for x in (positions[a][0], positions[b][0], None)],
        y=[y for a, b in edges for y in (positions[a][1], positions[b][1], None)],
        mode="lines",
        line=dict(color="#BBBBBB", width=1),
        hoverinfo="skip",
        showlegend=False,
    ))

    for kind, symbol, textposition in [("mRNA", "circle", "middle right"), ("miRNA", "diamond", "middle left")]:
        nodes = [node for node, data in graph.nodes(data=True) if data["type"] == kind]
        values = [graph.nodes[node]["log2FoldChange"] for node in nodes]
        figure.add_trace(go.Scatter(
            x=[positions[node][0] for node in nodes],
            y=[positions[node][1] for node in nodes],
            mode="markers+text",
            name=kind,
            text=[graph.nodes[node]["label"] for node in nodes],
            textposition=textposition,
            cliponaxis=False,
            customdata=[None if pd.isna(value) else float(value) for value in values],
            hovertemplate="%{text}<br>log2FoldChange: %{customdata}<extra></extra>",
            marker=dict(symbol=symbol, size=16, line=dict(color="white", width=1),
                        color=[node_color(value) for value in values]),
        ))

    title = f"{req.pathway_id}: {pathway.iloc[0].get('Description', req.pathway_id)}"
    figure.update_layout(title=title, width=req.width, height=req.height, plot_bgcolor="white",
                         margin=dict(l=160, r=160, t=90, b=40), hovermode="closest",
                         xaxis=dict(visible=False, range=[-1.6, 1.6]), yaxis=dict(visible=False))
    figure.add_annotation(text="Red: up - Blue: down - Gray: zero / missing - Lines: target relationships",
                          x=0, y=1.05, xref="paper", yref="paper", showarrow=False, xanchor="left")

    safe_pathway_id = req.pathway_id.replace(":", "_").replace("/", "_")
    result_dir = root / "pathway_mirna" / req.database / req.ontology / safe_pathway_id
    result_dir.mkdir(parents=True, exist_ok=True)
    node_table = pd.DataFrame([{"id": node, **data} for node, data in graph.nodes(data=True)])
    edge_table = pd.DataFrame([{"miRNA": graph.nodes[a]["label"], "gene": graph.nodes[b]["label"]} for a, b in edges])
    outputs = {
        "network.json": lambda path: figure.write_json(path),
        "network.html": lambda path: figure.write_html(path),
        "nodes.csv": lambda path: node_table.to_csv(path, index=False),
        "edges.csv": lambda path: edge_table.to_csv(path, index=False),
        "parameters.json": lambda path: path.write_text(json.dumps(req.model_dump(), ensure_ascii=False), encoding="utf-8"),
    }
    for filename, write_file in outputs.items():
        write_file(result_dir / filename)

    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for filename in outputs:
            archive.write(result_dir / filename, filename)
    buffer.seek(0)
    return StreamingResponse(buffer, media_type="application/zip", headers={"Content-Disposition": 'attachment; filename="pathway_mirna_network.zip"'})

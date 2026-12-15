import io
import zipfile
from pathlib import Path

import pandas as pd
import networkx as nx
import plotly.graph_objects as go

from fastapi import APIRouter, HTTPException
from fastapi.responses import StreamingResponse
from pydantic import BaseModel


router = APIRouter()


class NetworkRequest(BaseModel):
    workspace: str
    method: str
    combo_select: str
    target_file_name: str
    selected_mirnas: str = "all"
    threshold: int = 2
    max_plot_genes_arg: int = 0
    layout_name: str = "spring"


def get_network_run_folder_name(target_file_name: str, threshold: int) -> str:
    strategy_name = Path(target_file_name).stem.replace("miRNA_target_", "")

    if strategy_name == "validated_only":
        strategy_name = "validated"
    elif strategy_name == "predicted_only":
        strategy_name = "predicted"

    return f"{strategy_name}_share_{threshold}"

def append_search_strategy_name(target_dir: Path, share_file_path: Path) -> Path:
    search_strategy_path = target_dir / "search_strategy_names.csv"
    new_target_name = share_file_path.stem  # 예: miRNA_target_validated_only_share_2

    if search_strategy_path.exists():
        strategy_df = pd.read_csv(
            search_strategy_path,
            encoding="utf-8-sig",
            dtype=str,
        )

        strategy_df.columns = (
            strategy_df.columns
            .str.replace("\ufeff", "", regex=False)
            .str.strip()
        )

        if "target_name" not in strategy_df.columns:
            strategy_df = pd.DataFrame(columns=["target_name"])
        else:
            strategy_df = strategy_df[["target_name"]].copy()
    else:
        strategy_df = pd.DataFrame(columns=["target_name"])

    strategy_df["target_name"] = (
        strategy_df["target_name"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    strategy_df = strategy_df[
        ~strategy_df["target_name"].isin(["", "nan", "NaN", "None", "NA", "N/A"])
    ].copy()

    if new_target_name not in strategy_df["target_name"].tolist():
        strategy_df = pd.concat(
            [
                strategy_df,
                pd.DataFrame([{"target_name": new_target_name}]),
            ],
            ignore_index=True,
        )

    strategy_df = strategy_df.drop_duplicates(
        subset=["target_name"],
        keep="first",
    )

    strategy_df.to_csv(
        search_strategy_path,
        index=False,
        encoding="utf-8-sig",
    )

    return search_strategy_path

@router.post("/network-miRNA")
async def generate_miRNA_network(req: NetworkRequest):
    try:
        # =========================
        # Hyperparameter
        # =========================
        max_plot_genes_arg = req.max_plot_genes_arg
        max_plot_genes = (
            None
            if str(max_plot_genes_arg).lower() in ["none", "null", "all", "0"]
            else int(max_plot_genes_arg)
        )

        mirna_col = "miRNA"
        gene_col_priority = ["ENTREZID", "SYMBOL", "ENSEMBL"]

        mirna_color = "#E74C3C"
        gene_color = "#3498DB"
        mirna_size = 8
        gene_size = 5
        edge_color = "#B0B0B0"
        edge_width = 0.6

        layout_k = 0.35
        layout_iterations = 40
        layout_seed = 42

        output_html_name = "shared_target_network.html"

        # =========================
        # Path
        # =========================
        target_dir = (
            Path(req.workspace)
            / "csv-files"
            / "output"
            / req.method
            / "deg-miRNA"
            / req.combo_select
            / "target"
        )

        input_file = target_dir / req.target_file_name

        network_run_folder = get_network_run_folder_name(
            req.target_file_name,
            req.threshold,
        )

        out_dir = (
            target_dir
            / network_run_folder
            / "network"
        )

        out_dir.mkdir(parents=True, exist_ok=True)

        if not input_file.exists():
            raise HTTPException(
                status_code=404,
                detail=f"Input file이 존재하지 않습니다: {input_file}",
            )

        # =========================
        # Load target data
        # =========================
        raw_df = pd.read_csv(
            input_file,
            encoding="utf-8-sig",
            dtype=str,
        )

        raw_df.columns = (
            raw_df.columns
            .str.replace("\ufeff", "", regex=False)
            .str.strip()
        )

        df = raw_df.copy()

        if mirna_col not in df.columns:
            raise HTTPException(
                status_code=400,
                detail=f"{mirna_col} 컬럼이 없습니다.",
            )

        gene_col = next(
            (c for c in gene_col_priority if c in df.columns),
            None,
        )

        if gene_col is None:
            raise HTTPException(
                status_code=400,
                detail="target gene 컬럼이 없습니다. SYMBOL, ENTREZID, ENSEMBL 중 하나가 필요합니다.",
            )

        available_gene_cols = [
            c
            for c in ["SYMBOL", "ENTREZID", "ENSEMBL"]
            if c in df.columns
        ]

        df = df[[mirna_col] + available_gene_cols].copy()
        df["__row_id"] = df.index

        invalid_values = ["","nan","NaN","None","NA","N/A","null","NULL"]

        for c in [mirna_col] + available_gene_cols:
            df[c] = df[c].astype(str).str.strip()
            df[c] = df[c].replace(invalid_values, pd.NA)

        df = df.dropna(subset=[mirna_col, gene_col])

        if req.selected_mirnas != "all":
            mirna_list = [
                x.strip()
                for x in req.selected_mirnas.split(",")
                if x.strip()
            ]

            df = df[df[mirna_col].isin(mirna_list)].copy()

        if df.empty:
            raise HTTPException(
                status_code=400,
                detail="분석에 사용할 miRNA-target 데이터가 비어 있습니다.",
            )

        # =========================
        # Shared target filtering
        # =========================
        edge_df = df[[mirna_col, gene_col]].drop_duplicates()

        counts = (
            edge_df
            .groupby(gene_col)[mirna_col]
            .nunique()
            .sort_values(ascending=False)
        )

        counts = counts[counts >= req.threshold]

        shared_df_with_id = df[df[gene_col].isin(counts.index)].copy()

        if shared_df_with_id.empty:
            raise HTTPException(
                status_code=400,
                detail="공통 target gene 결과가 없습니다. threshold 값을 낮춰보세요.",
            )

        # =========================
        # Save shared original source rows directly under target/
        # target/miRNA_target_validated_only_share_2.csv
        # =========================
        shared_row_ids = shared_df_with_id["__row_id"].drop_duplicates()
        shared_original_df = raw_df.loc[shared_row_ids].copy()

        share_file_path = (
            target_dir
            / f"{input_file.stem}_share_{req.threshold}.csv"
        )

        shared_original_df.to_csv(
            share_file_path,
            index=False,
            encoding="utf-8-sig",
        )

        search_strategy_path = append_search_strategy_name(
            target_dir=target_dir,
            share_file_path=share_file_path,
        )

        # 이후 network 분석에는 정제된 shared_df 사용
        shared_df = (
            shared_df_with_id
            .drop(columns=["__row_id"], errors="ignore")
            .drop_duplicates()
        )

        # =========================
        # Save GO enrichment input genes
        # =========================
        go_input_cols = [
            c
            for c in ["SYMBOL", "ENTREZID", "ENSEMBL"]
            if c in shared_df.columns
        ]

        go_input_df = (
            shared_df[go_input_cols]
            .drop_duplicates()
            .copy()
        )

        go_input_df.to_csv(
            out_dir / "go_enrichment_input_genes.csv",
            index=False,
            encoding="utf-8-sig",
        )

        # =========================
        # Shared gene summary
        # =========================
        gene_to_mirnas = (
            shared_df
            .groupby(gene_col)[mirna_col]
            .unique()
            .reset_index(name="miRNAs")
        )

        gene_to_mirnas["miRNA_count"] = gene_to_mirnas["miRNAs"].apply(len)
        gene_to_mirnas["miRNAs"] = gene_to_mirnas["miRNAs"].apply(
            lambda x: ";".join(sorted(x))
        )

        if max_plot_genes is not None:
            plot_genes = counts.head(max_plot_genes).index
            plot_df = shared_df[shared_df[gene_col].isin(plot_genes)].copy()
        else:
            plot_df = shared_df.copy()

        if plot_df.empty:
            raise HTTPException(
                status_code=400,
                detail="plot_df가 비어 있습니다. 파라미터를 조정하세요.",
            )

        # =========================
        # Build NetworkX graph
        # =========================
        G = nx.from_pandas_edgelist(
            plot_df,
            source=mirna_col,
            target=gene_col,
            create_using=nx.Graph(),
        )

        mirna_nodes = set(plot_df[mirna_col].unique())

        for n in G.nodes():
            G.nodes[n]["type"] = "miRNA" if n in mirna_nodes else "gene"
            G.nodes[n]["degree"] = G.degree(n)

        # =========================
        # Layout
        # =========================
        lname = req.layout_name.lower()

        if lname == "spring":
            pos = nx.spring_layout(
                G,
                k=layout_k,
                iterations=layout_iterations,
                seed=layout_seed,
            )
        elif lname == "kamada_kawai":
            pos = nx.kamada_kawai_layout(G)
        elif lname == "circular":
            pos = nx.circular_layout(G)
        elif lname == "shell":
            pos = nx.shell_layout(G)
        elif lname == "spectral":
            pos = nx.spectral_layout(G)
        elif lname == "random":
            pos = nx.random_layout(
                G,
                seed=layout_seed,
            )
        else:
            raise HTTPException(
                status_code=400,
                detail="올바르지 않은 레이아웃 식별자입니다.",
            )

        # =========================
        # Plotly edge trace
        # =========================
        edge_x = []
        edge_y = []

        for u, v in G.edges():
            x0, y0 = pos[u]
            x1, y1 = pos[v]

            edge_x += [x0, x1, None]
            edge_y += [y0, y1, None]

        # =========================
        # Plotly node trace
        # =========================
        node_x = []
        node_y = []
        node_text = []
        node_color = []
        node_size = []
        node_rows = []

        for n, a in G.nodes(data=True):
            x, y = pos[n]
            node_type = a["type"]
            deg = a["degree"]

            node_x.append(x)
            node_y.append(y)
            node_text.append(
                f"<b>{n}</b><br>Type: {node_type}<br>Degree: {deg}"
            )
            node_color.append(
                mirna_color if node_type == "miRNA" else gene_color
            )
            node_size.append(
                mirna_size if node_type == "miRNA" else gene_size
            )

            node_rows.append(
                {
                    "id": n,
                    "type": node_type,
                    "degree": deg,
                    "x": x,
                    "y": y,
                }
            )

        nodes_df = pd.DataFrame(node_rows)

        edge_trace = go.Scatter(
            x=edge_x,
            y=edge_y,
            mode="lines",
            hoverinfo="skip",
            line=dict(
                width=edge_width,
                color=edge_color,
            ),
        )

        node_trace = go.Scatter(
            x=node_x,
            y=node_y,
            mode="markers",
            hoverinfo="text",
            text=node_text,
            marker=dict(
                size=node_size,
                color=node_color,
                line=dict(
                    width=1,
                    color="#FFFFFF",
                ),
            ),
        )

        fig = go.Figure(
            data=[
                edge_trace,
                node_trace,
            ]
        )

        fig.update_layout(
            title=(
                f"Shared target network "
                f"({len(mirna_nodes)} miRNAs, {plot_df[gene_col].nunique()} genes)"
            ),
            showlegend=False,
            hovermode="closest",
            margin=dict(
                b=20,
                l=10,
                r=10,
                t=70,
            ),
            xaxis=dict(
                showgrid=False,
                zeroline=False,
                showticklabels=False,
            ),
            yaxis=dict(
                showgrid=False,
                zeroline=False,
                showticklabels=False,
            ),
            plot_bgcolor="white",
        )

        # =========================
        # Save network artifacts
        # target/validated_share_2/network/
        # =========================
        output_html = out_dir / output_html_name
        fig.write_html(str(output_html))

        shared_df.to_csv(
            out_dir / "shared_target_edges_all.csv",
            index=False,
            encoding="utf-8-sig",
        )

        gene_to_mirnas.to_csv(
            out_dir / "shared_target_genes_all.csv",
            index=False,
            encoding="utf-8-sig",
        )

        counts.reset_index(name="miRNA_count").to_csv(
            out_dir / "shared_target_gene_counts.csv",
            index=False,
            encoding="utf-8-sig",
        )

        enrichment_input_df = counts.reset_index(name="miRNA_count")
        enrichment_input_df.columns = [
            gene_col,
            "miRNA_count",
        ]

        enrichment_input_df.to_csv(
            out_dir / "enrichment_input_gene_list.csv",
            index=False,
            encoding="utf-8-sig",
        )

        plot_df.to_csv(
            out_dir / "shared_target_edges_plot.csv",
            index=False,
            encoding="utf-8-sig",
        )

        nodes_df.to_csv(
            out_dir / "shared_target_network_nodes.csv",
            index=False,
            encoding="utf-8-sig",
        )

        # =========================
        # Return ZIP to frontend
        # =========================
        zip_buffer = io.BytesIO()

        with zipfile.ZipFile(
            zip_buffer,
            "w",
            zipfile.ZIP_DEFLATED,
        ) as zf:
            for f_path in out_dir.glob("*"):
                if f_path.is_file():
                    zf.write(
                        f_path,
                        arcname=f_path.name,
                    )

            if share_file_path.exists():
                zf.write(
                    share_file_path,
                    arcname=share_file_path.name,
                )

        zip_buffer.seek(0)

        return StreamingResponse(
            zip_buffer,
            media_type="application/zip",
            headers={
                "Content-Disposition": "attachment; filename=network_artifacts.zip"
            },
        )

    except HTTPException:
        raise

    except Exception as e:
        raise HTTPException(
            status_code=500,
            detail=str(e),
        )

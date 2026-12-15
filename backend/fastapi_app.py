from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware
from routes import (
    fastapi_heatmap,
    fastapi_volcano,
    fastapi_pca,
    fastapi_deg,
    fastapi_enrichplot,
    fastapi_cnetplot,
    fastapi_emapplot,
    fastapi_gsego,
    fastapi_gseaplot,
    fastapi_ridgeplot,
    fastapi_transcription_factor,
    fastapi_pathway_gene,
    fastapi_statistical_analysis,
    fastapi_file_upload,
    fastapi_expression_filter,
    fastapi_pathway_heatmap,
    fastapi_multi_pathway_heatmap,
    fastapi_idconversion,
    fastapi_deg_miRNA,
    fastapi_targetanalysis_miRNA,
    fastapi_enrichplot_miRNA,
    fastapi_cnetplot_miRNA,
    fastapi_emapplot_miRNA,
    fastapi_network_miRNA,
    fastapi_pathway_mirna_network,
    fastapi_venn,
    fastapi_gene_expression,
    fastapi_account,
)
from routes.microbiome import (
    fastapi_microbiome_alpha_diversity,
    fastapi_microbiome_beta_diversity,
    fastapi_microbiome_fileupload,
    fastapi_microbiome_functional,
    fastapi_microbiome_filtering,
    fastapi_microbiome_normalization,
    fastapi_microbiome_qc,
    fastapi_microbiome_taxonomy_composition,
    fastapi_microbiome_association,
)

app = FastAPI(
    title="Omics Analysis API",
    description="Provides endpoints for heatmap, volcano, and STRING network analysis",
    version="1.0.0"
)

# CORS 설정
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# 라우터 등록
app.include_router(fastapi_heatmap.router, prefix="/api", tags=["Heatmap"])
app.include_router(fastapi_volcano.router, prefix="/api", tags=["Volcano"])
app.include_router(fastapi_pca.router, prefix="/api", tags=["PCA"])
app.include_router(fastapi_deg.router, prefix="/api", tags=["DEG"])
app.include_router(fastapi_enrichplot.router, prefix="/api", tags=["Enrichplot"])
app.include_router(fastapi_cnetplot.router, prefix="/api", tags=["Cnetplot"])
app.include_router(fastapi_emapplot.router, prefix="/api", tags=["Emapplot"])
app.include_router(fastapi_gsego.router, prefix="/api", tags=["Gsego"])
app.include_router(fastapi_gseaplot.router, prefix="/api", tags=["Gseaplot"])
app.include_router(fastapi_ridgeplot.router, prefix="/api", tags=["Ridgeplot"])
app.include_router(fastapi_pathway_gene.router, prefix="/api", tags=["Pathway Gene"])
app.include_router(fastapi_statistical_analysis.router, prefix="/api", tags=["statistical analysis"])
app.include_router(fastapi_file_upload.router, prefix="/api", tags=["File Upload"])
app.include_router(fastapi_microbiome_alpha_diversity.router, prefix="/api", tags=["Microbiome Alpha Diversity"])
app.include_router(fastapi_microbiome_beta_diversity.router, prefix="/api", tags=["Microbiome Beta Diversity"])
app.include_router(fastapi_microbiome_fileupload.router, prefix="/api", tags=["Microbiome File Upload"])
app.include_router(fastapi_microbiome_filtering.router, prefix="/api", tags=["Microbiome Filtering"])
app.include_router(fastapi_microbiome_normalization.router, prefix="/api", tags=["Microbiome Normalization"])
app.include_router(fastapi_microbiome_qc.router, prefix="/api", tags=["Microbiome QC"])
app.include_router(fastapi_microbiome_taxonomy_composition.router, prefix="/api", tags=["Microbiome Taxonomy Composition"])
app.include_router(fastapi_expression_filter.router, prefix="/api", tags=["Expression Filtering"])
app.include_router(fastapi_pathway_heatmap.router, prefix="/api", tags=["Pathway Heatmap"])
app.include_router(fastapi_multi_pathway_heatmap.router, prefix="/api")
app.include_router(fastapi_idconversion.router, prefix="/api", tags=["ID Conversion"])
app.include_router(fastapi_deg_miRNA.router, prefix="/api", tags=["DEG-miRNA"])
app.include_router(fastapi_targetanalysis_miRNA.router, prefix="/api", tags=["Target Analysis-miRNA"])
app.include_router(fastapi_enrichplot_miRNA.router, prefix="/api", tags=["Enrich-miRNA"])
app.include_router(fastapi_cnetplot_miRNA.router, prefix="/api", tags=["Cnetplot-miRNA"])
app.include_router(fastapi_emapplot_miRNA.router, prefix="/api", tags=["Emapplot-miRNA"])
app.include_router(fastapi_network_miRNA.router, prefix="/api", tags=["NetworkPlot-miRNA"])
app.include_router(fastapi_pathway_mirna_network.router, prefix="/api", tags=["Pathway mRNA-miRNA Network"])
app.include_router(fastapi_account.router, prefix="/api", tags=["Account"])
app.include_router(fastapi_venn.router, prefix="/api", tags=["Venn"])
app.include_router(
    fastapi_gene_expression.router,
    prefix="/api",
    tags=["Gene Expression"],
)

@app.get("/")
def root():
    return {"message": "FastAPI backend is running successfully 🚀"}

app.include_router(fastapi_microbiome_functional.router, prefix="/api")

app.include_router(fastapi_transcription_factor.router, prefix="/api")
from routes.fastapi_datasets import router as datasets_router
app.include_router(datasets_router, prefix="/api", tags=["Datasets"])

app.include_router(fastapi_microbiome_association.router, prefix="/api", tags=["Microbiome Metadata Association"])

# Base Ubuntu + Bioconductor
FROM bioconductor/bioconductor_docker:RELEASE_3_21

ARG DEBIAN_FRONTEND=noninteractive

# Install Python and essential packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-pip python3-venv curl git build-essential \
    ca-certificates && \
    apt-get clean && rm -rf /var/lib/apt/lists/*

# Python venv
RUN python3 -m venv /opt/venv
ENV PATH="/opt/venv/bin:$PATH"

# Python dependencies
COPY requirements_fastapi.txt /app/requirements_fastapi.txt
RUN pip install --no-cache-dir -r /app/requirements_fastapi.txt

# Install dependencies before copying application code so code changes reuse them.
WORKDIR /app

# Install runtime R packages required for heatmap, pathway, and miRNA analysis.
# Avoid suggested/test dependencies and package upgrades to keep builds reliable.
RUN Rscript -e "options(timeout=600); if(!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager', repos='https://p3m.dev/cran/__linux__/noble/latest')" && \
    Rscript -e "options(timeout=600); BiocManager::install(c('pheatmap','ComplexHeatmap','circlize','SummarizedExperiment','DESeq2','EnhancedVolcano','clusterProfiler','ReactomePA','reactome.db','org.Hs.eg.db','org.Mm.eg.db','org.Ss.eg.db','org.Cf.eg.db','org.At.tair.db','org.Gg.eg.db','edgeR','enrichplot','limma','pathview','RCy3','multiMiR','Maaslin2'), update=FALSE, ask=FALSE, dependencies=NA)" && \
    Rscript -e "options(timeout=600); install.packages(c('jsonlite','svglite','ggplot2','ggridges','ggVennDiagram','readr','cowplot','dplyr','factoextra','ggrepel','tidyverse','vegan','ape'), repos='https://p3m.dev/cran/__linux__/noble/latest', dependencies=NA)" && \
    Rscript -e "required <- c('AnnotationDbi','pheatmap','ComplexHeatmap','circlize','SummarizedExperiment','DESeq2','EnhancedVolcano','clusterProfiler','ReactomePA','reactome.db','org.Hs.eg.db','org.Mm.eg.db','org.Ss.eg.db','org.Cf.eg.db','org.At.tair.db','org.Gg.eg.db','edgeR','enrichplot','limma','pathview','RCy3','multiMiR','Maaslin2','jsonlite','svglite','ggplot2','ggridges','ggVennDiagram','readr','cowplot','dplyr','factoextra','ggrepel','tidyverse','vegan','ape'); missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]; if(length(missing)) stop('Missing R packages: ', paste(missing, collapse=', '))"

# Group-level pathway analysis uses ggpicrust2's continuous-abundance LinDA workflow.
RUN Rscript -e "options(timeout=600); install.packages(c('ggpicrust2','MicrobiomeStat','GGally'), repos='https://cloud.r-project.org', dependencies=NA); stopifnot(requireNamespace('ggpicrust2', quietly=TRUE), packageVersion('ggpicrust2') >= '2.6.0', requireNamespace('MicrobiomeStat', quietly=TRUE), requireNamespace('GGally', quietly=TRUE))"

# Install PICRUSt2 into the same Python/R environment, without Conda.
COPY requirements_picrust2.txt /app/requirements_picrust2.txt
COPY scripts/install_picrust2.sh scripts/install_picrust2_references.py /tmp/picrust2-install/
COPY scripts/epa-ng-patches/ /tmp/picrust2-install/epa-ng-patches/
COPY scripts/picrust2-patches/ /tmp/picrust2-install/picrust2-patches/
RUN bash /tmp/picrust2-install/install_picrust2.sh && rm -rf /tmp/picrust2-install
ENV PICRUST2_REFERENCE_MARKER=/usr/local/share/picrust2-references.ready \
    PICRUST2_MAX_THREADS=4

# Bundle API routes, R scripts, installer resources and reference databases.
COPY . /app/

# Expose FastAPI port
EXPOSE 8000

# Start FastAPI
CMD ["uvicorn", "fastapi_app:app", "--host", "0.0.0.0", "--port", "8000"]

import streamlit as st
from pathlib import Path
import json
import os
import logging
from logging.handlers import RotatingFileHandler
from src.common.common import page_setup
from src.common.account import ensure_login, process_pending_actions, render_account_sidebar
# For some reason the windows version only works if this is imported here
#import pyopenms

SETTINGS_FILE = Path("settings.json")

# settings.json load function
def load_config():
    if SETTINGS_FILE.exists():
        with open(SETTINGS_FILE, "r") as f:
            return json.load(f)
    return {}

if "config" not in st.session_state:
    st.session_state.config = load_config()

IS_DEMO = st.session_state.config.get("IS_DEMO_MODE", False)

# =====================================================
# 📝 LOGGING SETUP
# =====================================================
BASE_DIR = Path.cwd()
log_file = BASE_DIR / "access.log"

handler = RotatingFileHandler(
    log_file,
    maxBytes=5 * 1024 * 1024,  # 5MB
    backupCount=5
)

formatter = logging.Formatter(
    "%(asctime)s | %(levelname)s | %(message)s"
)

handler.setFormatter(formatter)

logger = logging.getLogger("fullsee_access")
logger.setLevel(logging.INFO)
logger.handlers = []        # 중복 핸들러 방지
logger.addHandler(handler)


# -------------------------------
# SESSION INIT
# -------------------------------
if "authenticated" not in st.session_state:
    st.session_state.authenticated = True if IS_DEMO else False

if "settings" not in st.session_state:
    with open("settings.json", "r") as f:
        st.session_state.settings = json.load(f)

if "session_started" not in st.session_state:
    st.session_state.session_started = True

# -------------------------------
# 🔐 GOOGLE LOGIN GATE
# -------------------------------
if IS_DEMO:
    # Demo mode: no login, legacy random workspace.
    page_setup(workspace_only=True)
else:
    account = ensure_login()
    st.session_state.authenticated = True
    # Apply workspace open/leave requests before any widget is created.
    process_pending_actions()
    # The workspace is chosen on the workspace page; initialise its folders once chosen.
    if "workspace" in st.session_state:
        page_setup(workspace_only=True)

# ===============================
# 🚀 MAIN APP (AUTHORIZED)
# ===============================
ANALYSIS_MODES = {
    "mrna": ("🧬", "mRNA", "유전자 발현, DEG, Pathway enrichment 및 GSEA 분석"),
    "mirna": ("🎯", "microRNA", "miRNA 발현, DEG, 표적 유전자 및 네트워크 분석"),
    "microbiome": ("🧫", "microbiome(베타테스트)", "taxonomy, ASV count, metadata 기반 microbiome 분석"),
    "integrated": ("🔗", "mRNA–microRNA 통합분석(베타테스트)", "mRNA와 miRNA 결과의 비교 및 통합 네트워크 분석 (mrna, microrna 분석을 먼저 진행해주세요.)"),
}


def select_analysis(mode):
    # Switching menus keeps the existing workspace and saved analysis results.
    st.session_state.analysis_mode = mode
    set_workspace_analysis(mode)
    st.session_state.analysis_mode_changed = True


def set_workspace_analysis(mode):
    workspace = Path(st.session_state.workspace)
    if mode == "mrna":
        workspace_analysis = workspace / "mrna"
    elif mode == "mirna":
        workspace_analysis = workspace / "microrna"
    elif mode == "microbiome":
        workspace_analysis = workspace / "microbiome"
    else:
        workspace_analysis = workspace

    workspace_analysis.mkdir(parents=True, exist_ok=True)
    st.session_state.workspace_analysis = workspace_analysis


def analysis_selector():
    # Restore the workspace URL after navigation (demo mode only; logged-in users never use it).
    if IS_DEMO and st.session_state.settings["enable_workspaces"]:
        st.query_params.workspace = st.session_state.workspace.name

    st.set_page_config(
        page_title="DesignPathway | 분석 유형 선택",
        page_icon="assets/logo.png",
        layout="wide",
    )
    st.logo("assets/logo.png")
    with st.sidebar:
        render_account_sidebar()
    st.title("DesignPathway")
    st.subheader("어떤 분석을 시작할까요?")
    st.write("분석 유형을 선택하면 왼쪽에 해당 분석에 필요한 메뉴가 표시됩니다.")
    st.markdown(
        """
        <style>
        .st-key-analysis_choices button {
            min-height: 180px;
            border-radius: 18px;
        }
        .st-key-analysis_choices button p {
            font-size: 1.6rem;
            font-weight: 600;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )
    with st.container(key="analysis_choices"):
        for column, (mode, (icon, label, description)) in zip(st.columns(4), ANALYSIS_MODES.items()):
            with column:
                st.button(
                    f"{icon}　{label}",
                    key=f"select_{mode}",
                    use_container_width=True,
                    on_click=select_analysis,
                    args=(mode,),
                )
                st.caption(description)
    current_mode = st.session_state.get("analysis_mode")
    set_workspace_analysis(current_mode)
    if current_mode in ANALYSIS_MODES:
        st.caption(f"현재 선택: {ANALYSIS_MODES[current_mode][1]}")
    st.caption("사이드바의 ‘분석 유형 선택 / 변경’에서 언제든 다른 분석으로 전환할 수 있습니다.")


if __name__ == '__main__':
    upload_page_path = Path("content", "rcode", "1_file_upload_demo.py" if IS_DEMO else "1_file_upload.py")
    mirna_upload_page_path = Path("content", "rcode", "microRNA", "1_file_upload.py")
    microbiome_upload_page_path = Path("content", "rcode", "microbiome", "1_file_upload.py")
    pages = {
        "FullseePathway": [
            #st.Page(Path("content", "rcode", "0_quickstart.py"), title="User Guide", icon="📃"),
            st.Page(upload_page_path, title="file upload", icon="📁"),
            st.Page(Path("content", "rcode", "2_1_IDConversion.py"), title="ID Conversion", icon="🔄"),
            st.Page(Path("content", "rcode", "2_Filtering.py"), title="Expression Filtering", icon="🧹"),
            st.Page(Path("content", "rcode", "2_Statistical_analysis.py"), title="Statistical analysis", icon="📉"),
        ],
        "Basic analysis": [
            #st.Page(Path("content", "rcode", "2_2_gene_expression.py"), title="Gene Expression", icon="📊"),
            st.Page(Path("content", "rcode", "3_heatmap.py"), title="Heatmap", icon="🌡️"),
            st.Page(Path("content", "rcode", "4_volcano.py"), title="Volcano", icon="🌋"),
            st.Page(Path("content", "rcode", "5_pca.py"), title="Principal Component Analysis", icon="📉"),
        ],
        "microRNA preprocessing": [
            st.Page(mirna_upload_page_path, title="file upload", icon="📁"),
            st.Page(Path("content", "rcode", "microRNA", "2_Filtering.py"), title="Expression Filtering", icon="🧹"),
            st.Page(Path("content", "rcode", "microRNA", "2_Statistical_analysis.py"), title="Statistical analysis", icon="📉"),
        ],
        "microRNA basic analysis": [
            st.Page(Path("content", "rcode", "microRNA", "3_heatmap.py"), title="Heatmap", icon="🌡️"),
            st.Page(Path("content", "rcode", "microRNA", "4_volcano.py"), title="Volcano", icon="🌋"),
            st.Page(Path("content", "rcode", "microRNA", "5_pca.py"), title="Principal Component Analysis", icon="📉"),
        ],
        "DEG": [
            st.Page(Path("content", "rcode", "6_deg.py"), title="Diffrentially Expressed Genes", icon="📃"),
            st.Page(Path("content", "rcode", "6_1_venn.py"), title="DEG Venn Diagram", icon="🔵"),
        ],
        "Pathway enrichment": [
            st.Page(Path("content", "rcode", "7_enrichplot.py"), title="Enrichment Analysis", icon="🧬"),
            st.Page(Path("content", "rcode", "7_2_go_dotplot.py"), title="Enrichment Dotplot", icon="📊"),
            st.Page(Path("content", "rcode", "7_1_pathway_heatmap.py"), title="Pathway Heatmap", icon="🌡️"),
            st.Page(Path("content", "rcode", "7_4_multi_pathway_heatmap.py"), title="Multi Pathway Heatmap(beta)", icon="🌡️"),
            st.Page(Path("content", "rcode", "8_cnetplot.py"), title="Gene–Pathway Network Visualization", icon="🕸️"),
            st.Page(Path("content", "rcode", "9_emapplot.py"), title="Pathway Similarity Map", icon="📊"),
        ],
        "GSEA GO": [
            st.Page(Path("content", "rcode", "10_gsego.py"), title="Gene Set Enrichment Analaysis (GSEA)", icon="📊"),
            st.Page(Path("content", "rcode", "11_gseaplot.py"), title="GSEA plot", icon="📈"),
            st.Page(Path("content", "rcode", "12_ridgeplot.py"), title="Ridgeplot", icon="🕸️"),
        ],
        "Advanced": [
            st.Page(Path("content", "rcode", "13_transcription_factor.py"), title="Transcription Factor", icon="🧬"),
        ],
        "miRNA": [
            st.Page(Path("content", "rcode", "microRNA", "13_deg_miRNA.py"), title="DEG_miRNA", icon="📊"),
            st.Page(Path("content", "rcode", "microRNA", "13_1_venn_miRNA.py"), title="miRNA DEG Venn Diagram", icon="🔵"),
            st.Page(Path("content", "rcode", "microRNA", "14_TargetAnalysis_miRNA.py"), title="Target Analysis", icon="🎯"),
            st.Page(Path("content", "rcode", "microRNA", "15_network_miRNA.py"), title="Shared Target Filtering", icon="📊"),
            st.Page(Path("content", "rcode", "microRNA", "16_enrichment_miRNA.py"), title="Pathway Enrichment_miRNA", icon="📈"),
            st.Page(Path("content", "rcode", "microRNA", "17_cnetplot_miRNA.py"), title="Cnetplot_miRNA", icon="🕸️"),
            st.Page(Path("content", "rcode", "microRNA", "18_emapplot_miRNA.py"), title="Emapplot_miRNA", icon="📊"),
        ],
        "mrna-miRNA(베타 테스트 중)": [
            st.Page(Path("content", "rcode", "7_3_enrichment_compare.py"), title="Enrichment Compare Dotplot", icon="📊"),
            st.Page(Path("content", "rcode", "7_4_pathway_mirna_network.py"), title="Pathway mRNA–miRNA Network", icon="🧬"),
        ],
        "microbiome": [
            st.Page(microbiome_upload_page_path, title="file upload", icon="📁"),
            st.Page(Path("content", "rcode", "microbiome", "2_qc.py"), title="QC", icon="📊"),
            st.Page(Path("content", "rcode", "microbiome", "3_filtering.py"), title="Filtering", icon="🧹"),
            st.Page(Path("content", "rcode", "microbiome", "4_normalization.py"), title="Normalization", icon="⚖️"),
            st.Page(Path("content", "rcode", "microbiome", "5_alpha_diversity.py"), title="Alpha Diversity", icon="📈"),
            st.Page(Path("content", "rcode", "microbiome", "6_beta_diversity.py"), title="Beta Diversity", icon="📉"),
            st.Page(Path("content", "rcode", "microbiome", "7_taxonomy_composition.py"), title="Taxonomy Composition", icon="📊"),
            st.Page(Path("content", "rcode", "microbiome", "8_functional_prediction.py"), title="Functional Prediction", icon="🧬"),
            st.Page(Path("content", "rcode", "microbiome", "9_metadata_association.py"), title="Metadata Association", icon="🔗"),
        ],
    }

    account = st.session_state.get("account")
    has_workspace = "workspace" in st.session_state
    can_analyze = IS_DEMO or bool(account and account["can_analyze"])
    show_analysis = can_analyze and has_workspace

    selector = st.Page(
        analysis_selector, title="분석 유형 선택 / 변경", icon="🏠", default=show_analysis
    )
    mode = st.session_state.get("analysis_mode")
    if has_workspace:
        set_workspace_analysis(mode)
    analysis_navigation = {"DesignPathway": [selector]}
    if mode in ANALYSIS_MODES:
        icon, label, _ = ANALYSIS_MODES[mode]
        analysis_navigation = {f"{icon} {label}": [selector]}
        if mode in ("mrna", "mirna", "microbiome"):
            if mode == "microbiome":
                analysis_navigation["공통 전처리"] = pages["microbiome"]
            elif mode == "mirna":
                analysis_navigation["공통 전처리"] = pages["microRNA preprocessing"]
            else:
                analysis_navigation["공통 전처리"] = [
                    page for page in pages["FullseePathway"]
                    if mode == "mrna" or page.title != "ID Conversion"
                ]
            if mode != "microbiome":
                analysis_navigation["Basic analysis"] = (
                    pages["microRNA basic analysis"]
                    if mode == "mirna"
                    else pages["Basic analysis"]
                )
        if mode == "mrna":
            for section in ("DEG", "Pathway enrichment", "GSEA GO", "Advanced"):
                analysis_navigation[section] = pages[section]
        if mode == "mirna":
            analysis_navigation["miRNA"] = pages["miRNA"]
        if mode == "integrated":
            analysis_navigation["mRNA–miRNA 통합분석 (베타)"] = pages["mrna-miRNA(베타 테스트 중)"]

    navigation_pages = {}
    if not IS_DEMO:
        hub = st.Page(
            Path("content", "rcode", "0_workspaces.py"),
            title="내 워크스페이스", icon="📁", default=not show_analysis,
        )
        navigation_pages["워크스페이스"] = [hub]
    if show_analysis:
        navigation_pages.update(analysis_navigation)
    if account and account["is_admin"]:
        navigation_pages["관리자"] = [
            st.Page(Path("content", "rcode", "99_admin_subscriptions.py"), title="구독 관리", icon="🛠️")
        ]

    pg = st.navigation(navigation_pages, expanded=True)
    # A workspace was just opened: land on the analysis selector.
    if st.session_state.pop("go_selector", False) and show_analysis:
        st.switch_page(selector)
    # Register the selected workflow before switching to one of its pages.
    if show_analysis and mode in ANALYSIS_MODES and st.session_state.pop("analysis_mode_changed", False):
        if mode == "integrated":
            start_page = pages["mrna-miRNA(베타 테스트 중)"][0]
        elif mode == "microbiome":
            start_page = pages["microbiome"][0]
        elif mode == "mirna":
            start_page = pages["microRNA preprocessing"][0]
        else:
            start_page = pages["FullseePathway"][0]
        st.switch_page(start_page)
    pg.run()

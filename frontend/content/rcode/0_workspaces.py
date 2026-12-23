from datetime import datetime

import streamlit as st

from src.common.account import (
    AccountError,
    badge_html,
    create_workspace,
    delete_workspace,
    extend_workspace,
    list_workspaces,
    render_account_sidebar,
    request_leave_workspace,
    request_open_workspace,
    workspace_days_left,
    workspace_limit,
    workspace_path,
)
from src.common.common import apply_theme_css

st.set_page_config(
    page_title="DesignPathway | 내 워크스페이스",
    page_icon="assets/logo.png",
    layout="wide",
)
st.logo("assets/logo.png")
apply_theme_css()

account = st.session_state.account
if account.get("role") == "tester":
    st.info("Tester는 관리자가 할당한 워크스페이스 1개를 사용합니다.")
can_analyze = account["can_analyze"]

with st.sidebar:
    render_account_sidebar()

COLUMN_WEIGHTS = [2.1, 1.1, 1.3, 1.4, 1.3, 0.9, 0.9, 0.9]


def expiry_caption(expires_at: str, extend_blocked: bool = False) -> str:
    if not expires_at:
        return "-"
    left = workspace_days_left(expires_at)
    if left < 0:
        return ":red[만료됨]"
    if left <= 3:
        if extend_blocked:
            return f":red[연장 불가 · {left}일 후 삭제]"
        return f":orange[{left}일 후 삭제]"
    return f"{left}일 후 삭제"


def analysis_tags(workspace_id: str) -> list[str]:
    workspace = workspace_path(workspace_id)
    mrna_output = workspace / "mrna" / "csv-files" / "output"
    mirna_output = workspace / "microrna" / "csv-files" / "output"
    tags = []
    if any(mrna_output.glob("*/deg")):
        tags.append("mRNA")
    if any(mirna_output.glob("*/deg-miRNA")):
        tags.append("miRNA")
    return tags


def short_date(value: str) -> str:
    try:
        return datetime.fromisoformat(value).strftime("%Y-%m-%d %H:%M")
    except ValueError:
        return value


@st.dialog("새 워크스페이스 만들기")
def create_dialog():
    st.write("워크스페이스 ID는 만들 때 자동으로 발급되며, 이후 분석 결과가 모두 이 워크스페이스에 저장됩니다.")
    name = st.text_input("워크스페이스 이름", placeholder="예: 대조군 vs 처리군 비교", max_chars=100)
    memo = st.text_input("메모 (선택)", placeholder="실험 조건, 샘플 정보 등", max_chars=500)
    cancel_col, create_col = st.columns([1, 2])
    if cancel_col.button("취소", use_container_width=True):
        st.rerun()
    if create_col.button("만들고 분석 시작", type="primary", use_container_width=True):
        if not name.strip():
            st.error("워크스페이스 이름을 입력해 주세요.")
            return
        try:
            workspace = create_workspace(name, memo)
        except AccountError as exc:
            st.error(str(exc))
            return
        request_open_workspace(workspace["id"])
        st.rerun()


@st.dialog("워크스페이스 삭제")
def delete_dialog(ws: dict, is_current: bool):
    st.warning(
        f"**{ws['name']}** (ID {ws['id']}) 워크스페이스를 삭제합니다.\n\n"
        "업로드한 파일과 분석 결과가 모두 함께 삭제되며 되돌릴 수 없습니다."
    )
    cancel_col, delete_col = st.columns([1, 2])
    if cancel_col.button("취소", use_container_width=True):
        st.rerun()
    if delete_col.button("삭제", type="primary", use_container_width=True):
        try:
            delete_workspace(ws["id"])
        except AccountError as exc:
            st.error(str(exc))
            return
        if is_current:
            # The deleted workspace is open: drop it from the session as well.
            request_leave_workspace()
        st.rerun()


st.title("내 워크스페이스")
st.write("이전 분석을 이어서 열거나, 새 워크스페이스를 만들어 분석을 시작하세요.")

error = st.session_state.pop("hub_error", None)
if error:
    st.error(error)

if not can_analyze:
    st.warning(
        "**구독이 필요한 서비스입니다**  \n"
        "현재 계정은 구독 중이 아니어서 분석을 시작하거나 기존 분석을 열 수 없습니다. "
        "구독을 신청하시려면 관리자에게 문의해 주세요."
    )

try:
    workspaces = list_workspaces()
except AccountError as exc:
    st.error(str(exc))
    st.stop()

search_col, _, new_col = st.columns([2, 3, 1.2])
query = search_col.text_input(
    "워크스페이스 검색", placeholder="워크스페이스 이름 검색", label_visibility="collapsed"
)
max_workspaces = workspace_limit()  # None = unlimited
unlimited = max_workspaces is None
at_limit = not unlimited and len(workspaces) >= max_workspaces
# A new workspace is only allowed while the count is below the limit, so when an
# admin has lowered the limit under the current count the user must delete
# (count - limit + 1) workspaces first.
over_limit = not unlimited and len(workspaces) > max_workspaces
delete_needed = 0 if unlimited else len(workspaces) - max_workspaces + 1
# Extending doesn't add a workspace, so it only needs the count back down to the
# limit: while over it, extending is blocked and the excess just expires.
extend_delete_needed = 0 if unlimited else len(workspaces) - max_workspaces
extend_blocked = over_limit
if over_limit:
    limit_hint = (
        f"허용 개수가 {max_workspaces}개로 낮아졌습니다. "
        f"새로 만들려면 워크스페이스 {delete_needed}개를 삭제해 주세요."
    )
else:
    limit_hint = f"허용된 워크스페이스 개수({max_workspaces}개)를 모두 사용했습니다. 불필요한 워크스페이스를 삭제해 주세요."
if new_col.button(
    "새 워크스페이스",
    type="primary",
    use_container_width=True,
    disabled=not can_analyze or at_limit or account.get("role") == "tester",
    help=limit_hint if at_limit else None,
):
    create_dialog()

query = query.strip().lower()
visible = [w for w in workspaces if query in w["name"].lower()] if query else workspaces
if over_limit:
    st.warning(
        f"**허용 개수가 낮아져 새 워크스페이스를 만들 수 없습니다 ({len(workspaces)}/{max_workspaces})**  \n"
        f"관리자가 이 계정의 워크스페이스 허용 개수를 {max_workspaces}개로 조정했습니다. "
        f"기존 워크스페이스는 열어서 사용하거나 다운로드할 수 있지만, "
        f"새로 만들려면 **{delete_needed}개**, 기간을 연장하려면 **{extend_delete_needed}개**를 삭제해야 합니다.  \n"
        "삭제하지 않으면 각 워크스페이스는 남은 기간이 끝나는 날 자동으로 삭제되니, 필요한 결과는 미리 내려받아 주세요. "
        "더 필요하시면 관리자에게 개수 상향을 문의해 주세요."
    )
elif at_limit:
    st.warning(
        f"**워크스페이스를 더 만들 수 없습니다 ({len(workspaces)}/{max_workspaces})**  \n"
        f"이 계정은 워크스페이스를 최대 {max_workspaces}개까지 만들 수 있습니다. "
        "새로 만들려면 사용하지 않는 워크스페이스를 삭제하거나, 관리자에게 개수 상향을 문의해 주세요."
    )
usage = f"{len(workspaces)}개 (개수 제한 없음)" if unlimited else f"{len(workspaces)}/{max_workspaces}"
st.caption(f"총 {len(visible)}개 · 최근 수정순 · 사용 중 {usage}")

if not visible:
    st.info("워크스페이스가 없습니다. ‘새 워크스페이스’로 분석을 시작해 보세요." if not query else "검색 결과가 없습니다.")

if visible:
    header = st.columns(COLUMN_WEIGHTS)
    for column, title in zip(header, ["워크스페이스", "ID", "분석 유형", "마지막 수정", "남은 기간", "", "", ""]):
        column.caption(title)

current = st.session_state.get("workspace_info", {}).get("id")
for ws in visible:
    with st.container(border=True):
        name_col, id_col, tag_col, date_col, expiry_col, open_col, extend_col, delete_col = st.columns(
            COLUMN_WEIGHTS, vertical_alignment="center"
        )
        title = f"**{ws['name']}**" + ("  (현재 열림)" if ws["id"] == current else "")
        name_col.markdown(title)
        if ws["memo"]:
            name_col.caption(ws["memo"])
        id_col.code(ws["id"], language=None)
        tags = analysis_tags(ws["id"])
        tag_col.markdown(
            " ".join(badge_html(tag, "blue") for tag in tags) if tags else "-",
            unsafe_allow_html=True,
        )
        date_col.caption(short_date(ws["updated_at"]))
        expiry_col.markdown(expiry_caption(ws.get("expires_at", ""), extend_blocked))
        open_col.button(
            "열기",
            key=f"open_{ws['id']}",
            use_container_width=True,
            disabled=not can_analyze,
            on_click=request_open_workspace,
            args=(ws["id"],),
        )
        if extend_col.button(
            "연장",
            key=f"extend_{ws['id']}",
            use_container_width=True,
            disabled=not can_analyze or extend_blocked,
            help=(
                f"허용 개수를 초과한 상태입니다. 워크스페이스 {extend_delete_needed}개를 삭제하면 연장할 수 있습니다."
                if extend_blocked else None
            ),
        ):
            try:
                extended = extend_workspace(ws["id"])
                if ws["id"] == current:
                    # Keep the sidebar's "현재 워크스페이스" box in sync — it's
                    # only set once at open time, so it would otherwise keep
                    # showing the pre-extension countdown until reopened.
                    st.session_state.workspace_info = extended
            except AccountError as exc:
                st.error(str(exc))
            else:
                st.rerun()
        if delete_col.button("삭제", key=f"delete_{ws['id']}", use_container_width=True):
            delete_dialog(ws, ws["id"] == current)

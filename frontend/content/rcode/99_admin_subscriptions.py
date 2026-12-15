import calendar
from datetime import date

import streamlit as st

from src.common.account import (
    AccountError,
    admin_add_subscription,
    admin_delete_user,
    admin_revoke_subscription,
    admin_set_workspace_limit,
    admin_users,
    badge_html,
    render_account_sidebar,
)

st.set_page_config(
    page_title="DesignPathway | 구독 관리",
    page_icon="assets/logo.png",
    layout="wide",
)
st.logo("assets/logo.png")

account = st.session_state.account
if not account["is_admin"]:
    st.error("관리자만 접근할 수 있습니다.")
    st.stop()

with st.sidebar:
    render_account_sidebar()

COLUMN_WEIGHTS = [2.2, 1.1, 1.1, 1.2, 2, 1.3, 1.2, 1]
MAX_WORKSPACE_LIMIT = 100  # keep in sync with the backend's MAX_WORKSPACE_LIMIT
DEFAULT_WORKSPACE_LIMIT = 10  # keep in sync with the backend's DEFAULT_WORKSPACE_LIMIT
PERIODS = {"1개월": 1, "3개월": 3, "6개월": 6, "1년": 12}
STATE_LABELS = {"active": ("구독 중", "green"), "expired": ("만료", "orange"), "none": ("구독 없음", "orange")}


def add_months(start: date, months: int) -> date:
    month_index = start.month - 1 + months
    year = start.year + month_index // 12
    month = month_index % 12 + 1
    day = min(start.day, calendar.monthrange(year, month)[1])
    return date(year, month, day)


def date_only(value: str | None) -> str:
    return value[:10] if value else "-"


@st.dialog("구독 등록")
def subscription_dialog(user: dict):
    st.markdown(f"**{user['name'] or user['email']}**  \n{user['email']}")
    period = st.radio("구독 기간", [*PERIODS, "직접 입력"], horizontal=True, index=2)
    start_col, end_col = st.columns(2)
    start = start_col.date_input("시작일", value=date.today(), key="sub_start")
    default_end = add_months(start, PERIODS[period]) if period in PERIODS else start
    end = end_col.date_input("종료일", value=default_end, key=f"sub_end_{period}_{start.isoformat()}")
    memo = st.text_input("메모 (선택)", placeholder="계약 번호, 결제 방식 등", max_chars=500)
    cancel_col, save_col = st.columns([1, 2])
    if cancel_col.button("취소", use_container_width=True):
        st.rerun()
    if save_col.button("구독 등록", type="primary", use_container_width=True):
        if end < start:
            st.error("종료일은 시작일보다 빠를 수 없습니다.")
            return
        try:
            admin_add_subscription(user["user_id"], start, end, memo)
        except AccountError as exc:
            st.error(str(exc))
            return
        st.rerun()


@st.dialog("워크스페이스 개수 설정")
def workspace_limit_dialog(user: dict):
    st.markdown(f"**{user['name'] or user['email']}**  \n{user['email']}")
    current_limit = user["workspace_limit"]  # None = unlimited
    st.caption(
        f"현재 사용 중 {user['workspace_count']}개 · 현재 허용 "
        + ("무제한" if current_limit is None else f"{current_limit}개")
    )
    unlimited = st.checkbox("무제한 (개수 제한 없음)", value=current_limit is None)
    limit = st.number_input(
        "허용 개수",
        min_value=0,
        max_value=MAX_WORKSPACE_LIMIT,
        value=DEFAULT_WORKSPACE_LIMIT if current_limit is None else current_limit,
        step=1,
        disabled=unlimited,
    )
    if not unlimited and limit < user["workspace_count"]:
        st.info("사용 중인 개수보다 적게 설정해도 기존 워크스페이스는 삭제되지 않으며, 새로 만들 수만 없게 됩니다.")
    cancel_col, save_col = st.columns([1, 2])
    if cancel_col.button("취소", use_container_width=True):
        st.rerun()
    if save_col.button("저장", type="primary", use_container_width=True):
        try:
            admin_set_workspace_limit(user["user_id"], int(limit), unlimited)
        except AccountError as exc:
            st.error(str(exc))
            return
        st.rerun()


@st.dialog("회원 삭제")
def delete_dialog(user: dict):
    st.warning(
        f"**{user['name'] or user['email']}**({user['email']}) 계정을 삭제합니다.\n\n"
        "이 계정의 워크스페이스, 구독 이력, 분석 결과 폴더가 모두 함께 삭제되며 되돌릴 수 없습니다."
    )
    confirm_text = st.text_input(f"삭제하려면 이메일 주소({user['email']})를 정확히 입력하세요.")
    cancel_col, delete_col = st.columns([1, 2])
    if cancel_col.button("취소", use_container_width=True):
        st.rerun()
    if delete_col.button(
        "회원 삭제", type="primary", use_container_width=True,
        disabled=confirm_text.strip() != user["email"],
    ):
        try:
            admin_delete_user(user["user_id"])
        except AccountError as exc:
            st.error(str(exc))
            return
        st.rerun()


st.title("구독 관리")
st.write("로그인한 사용자의 구독 기간을 등록하고 연장합니다. 구독 중인 사용자와 tester가 분석을 사용할 수 있습니다.")

try:
    users = admin_users()
except AccountError as exc:
    st.error(str(exc))
    st.stop()

active = [u for u in users if u["subscription"]["state"] == "active"]
soon = [
    u for u in active
    if (date.fromisoformat(u["subscription"]["end_date"]) - date.today()).days <= 30
]
metric_cols = st.columns(4)
metric_cols[0].metric("전체 사용자", len(users))
metric_cols[1].metric("구독 중", len(active))
metric_cols[2].metric("30일 내 만료 예정", len(soon))
metric_cols[3].metric("구독 없음 / 만료", len(users) - len(active))

query = st.text_input(
    "검색", placeholder="이름 또는 이메일 검색", label_visibility="collapsed"
).strip().lower()
visible = [u for u in users if query in u["email"].lower() or query in (u["name"] or "").lower()] if query else users

header = st.columns(COLUMN_WEIGHTS)
for column, title in zip(header, ["사용자", "가입일", "마지막 로그인", "구독 상태", "구독 기간", "워크스페이스", "", ""]):
    column.caption(title)

for user in visible:
    state = user["subscription"]["state"]
    label, kind = ("Tester", "blue") if user.get("role") == "tester" else STATE_LABELS[state]
    with st.container(border=True):
        name_col, join_col, login_col, state_col, period_col, ws_col, action_col, delete_col = st.columns(
            COLUMN_WEIGHTS, vertical_alignment="center"
        )
        name_col.markdown(f"**{user['name'] or user['email']}**  \n{user['email']}")
        join_col.caption(date_only(user["created_at"]))
        login_col.caption(date_only(user["last_login_at"]))
        state_col.markdown(badge_html("관리자" if user["is_admin"] else label, "blue" if user["is_admin"] else kind), unsafe_allow_html=True)
        period_col.caption(
            f"{user['start_date']} ~ {user['end_date']}" if user["start_date"] else "-"
        )
        limit_label = "무제한" if user["workspace_limit"] is None else f"{user['workspace_limit']}개"
        ws_col.markdown(f"{user['workspace_count']} / {limit_label}")
        if ws_col.button("개수 설정", key=f"wslimit_{user['user_id']}", use_container_width=True, disabled=user.get("role") == "tester"):
            workspace_limit_dialog(user)
        action = {"active": "연장", "expired": "재등록", "none": "구독 등록"}[state]
        if action_col.button(
            action,
            key=f"sub_{user['user_id']}",
            type="primary" if state != "active" else "secondary",
            use_container_width=True,
        ):
            subscription_dialog(user)
        if state == "active" and action_col.button(
            "구독 해지", key=f"revoke_{user['user_id']}", use_container_width=True
        ):
            try:
                admin_revoke_subscription(user["user_id"])
            except AccountError as exc:
                st.error(str(exc))
            else:
                st.rerun()
        if delete_col.button(
            "🗑️ 삭제",
            key=f"delete_{user['user_id']}",
            use_container_width=True,
            disabled=user["user_id"] == account["user_id"],
            help="본인 계정은 삭제할 수 없습니다." if user["user_id"] == account["user_id"] else None,
        ):
            delete_dialog(user)


from src.common.tester_datasets import render_admin_datasets
render_admin_datasets(users)

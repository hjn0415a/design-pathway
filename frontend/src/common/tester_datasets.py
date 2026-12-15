"""UI for datasets assigned through the existing trusted account API."""
from pathlib import Path

import streamlit as st

from src.common.account import AccountError, _request


def render_admin_datasets(users):
    st.divider()
    st.subheader("Tester 권한 및 고객 데이터 등록")
    customers = [u for u in users if not u["is_admin"]]
    if not customers:
        st.info("고객이 먼저 로그인해야 계정을 선택할 수 있습니다.")
        return
    admin_id = st.session_state.account["user_id"]
    user = st.selectbox("고객 계정", customers, format_func=lambda u: f"{u['email']} ({u.get('role', 'user')})", key="dataset_customer")
    role = st.radio("사용자 권한", ["user", "tester"], index=1 if user.get("role") == "tester" else 0, horizontal=True, key=f"dataset_role_{user['user_id']}_{user.get('role', 'user')}")
    st.caption("Tester: 구독 없이 관리자 할당 워크스페이스 1개 사용. 일반 사용자 전환: 데이터 유지, 기본 한도 10개 및 기존 구독 정책 적용.")
    st.caption("워크스페이스는 기존 정책대로 14일 후 만료됩니다. 고객이 내 워크스페이스에서 연장할 수 있습니다.")
    if st.button("권한 저장", key="save_tester_role"):
        try:
            _request("POST", "/admin/users/role", json={"acting_user_id": admin_id, "target_user_id": user["user_id"], "role": role})
        except AccountError as exc:
            st.error(str(exc))
        else:
            st.rerun()
    try:
        workspaces = _request("GET", f"/admin/users/{user['user_id']}/workspaces", params={"acting_user_id": admin_id})["workspaces"]
    except AccountError as exc:
        st.error(str(exc))
        return
    if not workspaces:
        if user.get("role") == "tester":
            with st.form("assign_tester_workspace"):
                name = st.text_input("할당할 워크스페이스 이름", value="고객 테스트 분석", max_chars=100)
                create = st.form_submit_button("워크스페이스 1개 할당")
            if create:
                try:
                    _request("POST", "/admin/tester-workspaces", json={"acting_user_id": admin_id, "target_user_id": user["user_id"], "name": name})
                except AccountError as exc:
                    st.error(str(exc))
                else:
                    st.rerun()
        else:
            st.info("Tester 권한을 저장하면 관리자가 워크스페이스를 할당할 수 있습니다.")
        return
    workspace = st.selectbox("데이터를 배정할 워크스페이스", workspaces, format_func=lambda w: f"{w['name']} ({w['id']})", key=f"dataset_workspace_{user['user_id']}")
    st.caption(f"만료일: {workspace['expires_at']}")
    with st.form(f"admin_dataset_upload_{workspace['id']}"):
        label = st.text_input("데이터 표시 이름", max_chars=255)
        mode = st.selectbox("분석 유형", ["mrna", "mirna"], format_func=lambda m: {"mrna": "mRNA", "mirna": "microRNA"}[m])
        kind = st.selectbox("파일 형식", ["counts", "expression", "results"], format_func=lambda k: {"counts": "Count 데이터 (0 이상의 정수)", "expression": "발현량 데이터", "results": "통계 결과 (log2FoldChange, padj)"}[k])
        st.caption("UTF-8 CSV, 최대 50 MiB. mRNA: ENSEMBL, SYMBOL 또는 ENTREZID, microRNA: miRNA 열 필수. Count/발현량은 첫 데이터 행에 샘플 그룹을 입력합니다.")
        uploaded = st.file_uploader("고객 CSV", type=["csv"])
        submit = st.form_submit_button("검사 후 데이터 등록")
    if submit:
        if not uploaded or not label.strip():
            st.error("표시 이름과 CSV 파일을 입력해 주세요.")
        else:
            try:
                result = _request("POST", "/admin/datasets", data={"acting_user_id": admin_id, "target_user_id": user["user_id"], "workspace_id": workspace["id"], "display_name": label, "analysis_mode": mode, "data_format": kind}, files={"file": (uploaded.name, uploaded.getvalue(), "text/csv")}, timeout=120)
            except AccountError as exc:
                st.error(str(exc))
            else:
                st.success(f"등록 완료: {result['display_name']} ({result['row_count']:,}행)")
    # Listing remains owner-scoped; the trusted admin server selected this owner.
    try:
        datasets = _request("GET", f"/users/{user['user_id']}/workspaces/{workspace['id']}/datasets")["datasets"]
    except AccountError as exc:
        st.info(str(exc))
    else:
        if datasets:
            st.dataframe([{k: d[k] for k in ('display_name', 'analysis_mode', 'data_format', 'row_count', 'original_name', 'uploaded_by', 'created_at')} for d in datasets], hide_index=True)


def render_assigned_datasets(mode):
    account = st.session_state.get("account")
    if not account:
        return
    tester = account.get("role") == "tester"
    workspace_id = st.session_state.workspace_info["id"]
    base = f"/users/{account['user_id']}/workspaces/{workspace_id}/datasets"
    try:
        datasets = _request("GET", base)["datasets"]
    except AccountError as exc:
        st.error(str(exc))
        st.stop()
    datasets = [d for d in datasets if d["analysis_mode"] == mode]
    if datasets or tester:
        st.subheader("내 배정 데이터")
        st.caption("관리자가 등록한 데이터를 선택하면 기존 분석 메뉴에서 이어서 분석할 수 있습니다.")
        for dataset in datasets:
            st.caption(f"{dataset['original_name']} · {dataset['row_count']:,}행 · {dataset['data_format']}")
            button_column, _ = st.columns(2)
            if button_column.button(dataset["display_name"], key=f"assigned_{dataset['id']}", use_container_width=True):
                try:
                    response = _request("POST", f"{base}/{dataset['id']}/activate", json={"acting_user_id": account["user_id"]}, raw_response=True, timeout=120)
                    filename = f"dataset_{dataset['id']}.csv"
                    folder = Path(st.session_state.workspace_analysis) / "csv-files"
                    folder.mkdir(parents=True, exist_ok=True)
                    (folder / filename).write_bytes(response.content)
                    st.session_state[f"{mode}_last_uploaded_filename"] = filename
                    st.session_state[f"{mode}_processed_filename"] = filename
                    st.session_state[f"{mode}_upload_completed"] = True
                except (AccountError, OSError) as exc:
                    st.error(str(exc))
                else:
                    st.success(f"{dataset['display_name']} 준비 완료. Statistical analysis 메뉴에서 이 CSV를 선택하세요.")
                    st.info("통계 결과 파일은 통계분석 실행 체크를 해제하세요. Count/발현량은 체크한 뒤 알맞은 통계방법을 선택하세요.")
        if not datasets:
            st.info("이 분석 유형에 배정된 데이터가 없습니다. 관리자에게 등록을 요청해 주세요.")
    selected = st.session_state.get(f"{mode}_processed_filename")
    if selected and st.session_state.get(f"{mode}_upload_completed"):
        original_name = next((d["original_name"] for d in datasets if f"dataset_{d['id']}.csv" == selected), selected)
        st.caption(f"현재 준비된 CSV: {original_name}")
    if tester:
        st.stop()  # Tester uploads are managed by the administrator.


def analysis_file_labels(filenames, mode):
    """Resolve persisted dataset metadata without changing analysis file paths."""
    from collections import Counter

    labels = {name: name for name in filenames}
    account = st.session_state.get("account")
    workspace = st.session_state.get("workspace_info")
    if not account or not workspace or not any(n.startswith("dataset_") for n in filenames):
        return labels
    try:
        datasets = _request("GET", f"/users/{account['user_id']}/workspaces/{workspace['id']}/datasets")["datasets"]
    except AccountError as exc:
        st.warning(f"원본 파일 이름을 불러오지 못했습니다: {exc}")
        return labels
    for dataset in datasets:
        name = f"dataset_{dataset['id']}.csv"
        if dataset["analysis_mode"] == mode and name in labels:
            labels[name] = dataset["original_name"]
    counts = Counter(labels.values())
    for name, label in labels.items():
        if counts[label] > 1 and name.startswith("dataset_"):
            labels[name] = f"{label} ({name[8:16]})"
    return labels

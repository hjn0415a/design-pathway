import logging
import os
import shutil
import time
from pathlib import Path

import requests
import streamlit as st

ACCOUNT_API_URL = os.environ.get(
    "ACCOUNT_API_URL", "http://design-pathway-backend:8000/api/account"
)
INTERNAL_API_KEY = os.environ.get("INTERNAL_API_KEY", "")
REQUEST_TIMEOUT = 10
STATUS_REFRESH_SECONDS = 300
USERS_ROOT = Path("..", "users")
DEFAULT_WORKSPACE_LIMIT = 10  # fallback; the per-user limit comes from the backend

# Session keys that must survive a workspace switch.
KEEP_KEYS = {
    "account",
    "account_checked_at",
    "settings",
    "config",
    "authenticated",
    "session_started",
    "location",
    "controllo",
    "Captcha",
    "tracking_consent",
}

logger = logging.getLogger("fullsee_access")


class AccountError(Exception):
    pass


def _request(method: str, path: str, **kwargs):
    raw_response = kwargs.pop("raw_response", False)
    timeout = kwargs.pop("timeout", REQUEST_TIMEOUT)
    try:
        response = requests.request(
            method,
            f"{ACCOUNT_API_URL}{path}",
            headers={"X-Internal-Key": INTERNAL_API_KEY},
            timeout=timeout,
            **kwargs,
        )
    except requests.RequestException as exc:
        logger.error("ACCOUNT API UNREACHABLE | %s", exc)
        raise AccountError("계정 서버에 연결할 수 없습니다. 잠시 후 다시 시도해 주세요.")
    if response.status_code >= 400:
        try:
            detail = response.json().get("detail", "")
        except ValueError:
            detail = ""
        logger.warning("ACCOUNT API ERROR | %s %s -> %s %s", method, path, response.status_code, detail)
        if response.status_code == 403:
            raise AccountError("구독이 필요하거나 권한이 없습니다.")
        if response.status_code == 404:
            raise AccountError("대상을 찾을 수 없습니다.")
        if detail and response.status_code in (409, 410, 413, 422):
            raise AccountError(detail)
        if response.status_code == 409:
            if "limit exceeded" in detail:
                raise AccountError("허용 개수를 초과한 상태라 연장할 수 없습니다. 초과한 만큼 워크스페이스를 삭제해 주세요.")
            raise AccountError(f"허용된 워크스페이스 개수({workspace_limit()}개)를 모두 사용했습니다. 불필요한 워크스페이스를 삭제해 주세요.")
        raise AccountError(f"요청을 처리하지 못했습니다. ({response.status_code})")
    return response if raw_response else response.json()


# Streamlit 1.43 exposes native auth as `st.experimental_user`; later versions
# renamed it to `st.user`. Prefer the stable name once it's available.
_user = getattr(st, "user", None) or st.experimental_user


def _claim(name: str):
    try:
        return getattr(_user, name)
    except (AttributeError, KeyError):
        return None


# ---------------------------------------------------------------- login gate
def _render_login_screen() -> None:
    st.set_page_config(page_title="DesignPathway | Login", page_icon="assets/logo.png")
    st.title("🔐 DesignPathway Login")
    st.markdown(
        "이 서비스는 승인된 사용자만 이용할 수 있습니다.  \n"
        "Google 계정으로 로그인하면 분석 결과가 내 워크스페이스에 저장되고, 이전 분석을 다시 열 수 있습니다."
    )
    if "auth" not in st.secrets:
        st.error("Google 로그인 설정(.streamlit/secrets.toml의 [auth])이 없습니다. 관리자에게 문의하세요.")
        st.stop()
    st.button("Google 계정으로 로그인", on_click=st.login, key="google_login", use_container_width=True)
    st.caption("이메일과 이름만 확인하며, 비밀번호는 저장하지 않습니다. 접근 권한이 필요하면 관리자에게 문의하세요.")


def ensure_login() -> dict:
    """Require a Google login and return the account payload (stops the script otherwise)."""
    if not INTERNAL_API_KEY:
        st.error("서버 설정 오류: INTERNAL_API_KEY가 없습니다. 관리자에게 문의하세요.")
        st.stop()

    if not _user.is_logged_in:
        _render_login_screen()
        st.stop()

    sub = _claim("sub")
    email = _claim("email")
    if not sub or not email:
        st.error("Google 계정 정보를 확인할 수 없습니다. 다시 로그인해 주세요.")
        st.button("로그아웃", on_click=st.logout)
        st.stop()
    if _claim("email_verified") is False:
        st.error("이메일이 인증된 Google 계정만 사용할 수 있습니다.")
        st.button("로그아웃", on_click=st.logout)
        st.stop()

    account = st.session_state.get("account")
    try:
        if account is None or account.get("google_sub") != sub:
            account = _request(
                "POST",
                "/login",
                json={
                    "google_sub": sub,
                    "email": email,
                    "name": _claim("name") or "",
                    "picture": _claim("picture") or "",
                },
            )
            account["google_sub"] = sub
            st.session_state.account = account
            st.session_state.account_checked_at = time.time()
            logger.info("LOGIN SUCCESS | user_id=%s | email=%s", account["user_id"], account["email"])
        else:  # Refresh permissions on every interaction, including role revocation.
            fresh = _request("GET", f"/users/{account['user_id']}/status")
            fresh["google_sub"] = sub
            st.session_state.account = account = fresh
            st.session_state.account_checked_at = time.time()
    except AccountError as exc:
        st.error(str(exc))
        st.stop()
    return account


# ---------------------------------------------------------- workspace actions
def request_open_workspace(workspace_id: str) -> None:
    st.session_state["_pending_open"] = workspace_id


def request_leave_workspace() -> None:
    st.session_state["_pending_leave"] = True


def _reset_analysis_state() -> None:
    for key in list(st.session_state.keys()):
        if key not in KEEP_KEYS:
            del st.session_state[key]
    st.cache_data.clear()
    st.cache_resource.clear()


def process_pending_actions() -> None:
    """Apply workspace open/leave requests before any widget of this run is created."""
    account = st.session_state.get("account")
    if not account:
        return
    workspace_id = st.session_state.pop("_pending_open", None)
    leave = st.session_state.pop("_pending_leave", None)
    if leave:
        _reset_analysis_state()
    if workspace_id:
        try:
            workspace = _request("POST", f"/users/{account['user_id']}/workspaces/{workspace_id}/open")
        except AccountError as exc:
            st.session_state["hub_error"] = str(exc)
            return
        _reset_analysis_state()
        path = Path(USERS_ROOT, workspace["id"])
        path.mkdir(parents=True, exist_ok=True)
        st.session_state.workspace = path
        st.session_state.workspace_info = workspace
        st.session_state.location = "online"
        st.session_state.go_selector = True
        logger.info("WORKSPACE OPEN | user_id=%s | workspace=%s", account["user_id"], workspace["id"])


def create_workspace(name: str, memo: str) -> dict:
    account = st.session_state.account
    workspace = _request("POST", f"/users/{account['user_id']}/workspaces", json={"name": name, "memo": memo})
    logger.info("WORKSPACE CREATE | user_id=%s | workspace=%s", account["user_id"], workspace["id"])
    return workspace


def list_workspaces() -> list[dict]:
    """Fetch this user's workspaces and delete this container's own copy of
    any that the backend just expired. The backend can only clean up its own
    /users volume (see delete_user's note); this mirrors that cleanup on the
    frontend's separate /users volume using the expired ids it reports back."""
    account = st.session_state.account
    response = _request("GET", f"/users/{account['user_id']}/workspaces")
    if "workspace_limit" in response:
        # Keep the cached account in sync so an admin's change shows up without
        # waiting for the periodic status refresh.
        account["workspace_limit"] = response["workspace_limit"]
    for expired_id in response.get("expired_ids", []):
        folder = Path(USERS_ROOT, expired_id)
        if folder.is_dir():
            shutil.rmtree(folder, ignore_errors=True)
            logger.info("WORKSPACE EXPIRED (local cleanup) | user_id=%s | workspace=%s", account["user_id"], expired_id)
    return response["workspaces"]


def workspace_limit() -> int | None:
    """How many workspaces the logged-in user may have (set per user by an admin);
    None means unlimited."""
    return st.session_state.account.get("workspace_limit", DEFAULT_WORKSPACE_LIMIT)


def extend_workspace(workspace_id: str) -> dict:
    account = st.session_state.account
    workspace = _request(
        "POST",
        f"/users/{account['user_id']}/workspaces/{workspace_id}/extend",
        json={"acting_user_id": account["user_id"]},
    )
    logger.info("WORKSPACE EXTEND | user_id=%s | workspace=%s", account["user_id"], workspace_id)
    return workspace


def delete_workspace(workspace_id: str) -> None:
    """Delete a workspace's DB row on the backend, then this container's own
    copy of its folder (the backend can only clean up its own /users volume)."""
    account = st.session_state.account
    _request(
        "POST",
        f"/users/{account['user_id']}/workspaces/{workspace_id}/delete",
        json={"acting_user_id": account["user_id"]},
    )
    folder = workspace_path(workspace_id)
    if folder.is_dir():
        shutil.rmtree(folder, ignore_errors=True)
    logger.info("WORKSPACE DELETE | user_id=%s | workspace=%s", account["user_id"], workspace_id)


def workspace_path(workspace_id: str) -> Path:
    return Path(USERS_ROOT, workspace_id)


# ------------------------------------------------------------------- admin API
def admin_users() -> list[dict]:
    account = st.session_state.account
    return _request("GET", "/admin/users", params={"acting_user_id": account["user_id"]})["users"]


def admin_add_subscription(target_user_id: int, start_date, end_date, memo: str) -> None:
    account = st.session_state.account
    _request(
        "POST",
        "/admin/subscriptions",
        json={
            "acting_user_id": account["user_id"],
            "target_user_id": target_user_id,
            "start_date": start_date.isoformat(),
            "end_date": end_date.isoformat(),
            "memo": memo,
        },
    )
    logger.info("SUBSCRIPTION SET | admin=%s | target=%s | %s ~ %s", account["user_id"], target_user_id, start_date, end_date)


def admin_revoke_subscription(target_user_id: int) -> None:
    account = st.session_state.account
    _request(
        "POST",
        "/admin/subscriptions/revoke",
        json={"acting_user_id": account["user_id"], "target_user_id": target_user_id},
    )
    logger.info("SUBSCRIPTION REVOKE | admin=%s | target=%s", account["user_id"], target_user_id)


def admin_set_workspace_limit(target_user_id: int, limit: int, unlimited: bool = False) -> None:
    account = st.session_state.account
    _request(
        "POST",
        "/admin/users/workspace-limit",
        json={
            "acting_user_id": account["user_id"],
            "target_user_id": target_user_id,
            "limit": limit,
            "unlimited": unlimited,
        },
    )
    logger.info(
        "WORKSPACE LIMIT SET | admin=%s | target=%s | limit=%s",
        account["user_id"], target_user_id, "unlimited" if unlimited else limit,
    )


def admin_delete_user(target_user_id: int) -> None:
    account = st.session_state.account
    _request(
        "POST",
        "/admin/users/delete",
        json={"acting_user_id": account["user_id"], "target_user_id": target_user_id},
    )
    logger.info("USER DELETE | admin=%s | target=%s", account["user_id"], target_user_id)


# ------------------------------------------------------------------- sidebar
def subscription_badge_html(subscription: dict, is_admin: bool) -> str:
    if is_admin:
        return badge_html("관리자", "blue")
    if subscription["state"] == "active":
        return badge_html(f"구독 중 · {subscription['end_date']}까지", "green")
    if subscription["state"] == "expired":
        return badge_html(f"구독 만료 · {subscription['end_date']}", "orange")
    return badge_html("구독 없음", "orange")


_BADGES = {
    "green": ("rgba(33,195,84,0.1)", "#177233"),
    "orange": ("rgba(255,171,0,0.12)", "#8a6104"),
    "blue": ("rgba(28,131,225,0.1)", "#004280"),
}


def workspace_days_left(expires_at: str) -> int:
    """Whole days left before a workspace is auto-deleted (may be negative)."""
    from datetime import datetime
    expiry = datetime.fromisoformat(expires_at)
    now = expiry.tzinfo and datetime.now(expiry.tzinfo) or datetime.now()
    return (expiry - now).days


def badge_html(text: str, kind: str) -> str:
    background, color = _BADGES[kind]
    return (
        f'<span style="display:inline-block;padding:0 8px;border-radius:8px;background:{background};'
        f'color:{color};font-size:14px;line-height:24px;white-space:nowrap;">{text}</span>'
    )


def render_account_sidebar() -> None:
    """Render account info, current workspace and logout. Call inside `with st.sidebar:`."""
    account = st.session_state.get("account")
    if not account:
        return
    st.caption("로그인 계정")
    st.markdown(f"**{account['name'] or account['email']}**  \n{account['email']}")
    st.markdown(
        badge_html("Tester", "blue") if account.get("role") == "tester" else subscription_badge_html(account["subscription"], account["is_admin"]),
        unsafe_allow_html=True,
    )
    info = st.session_state.get("workspace_info")
    if info and "workspace" in st.session_state:
        st.divider()
        st.caption("현재 워크스페이스")
        left = workspace_days_left(info["expires_at"]) if info.get("expires_at") else None
        expiry_line = f"  \n{left}일 후 자동 삭제" if left is not None else ""
        st.info(f"**{info['name']}**  \nID {info['id']}{expiry_line}")
        st.button(
            "워크스페이스 변경",
            key="sidebar_leave_workspace",
            use_container_width=True,
            on_click=request_leave_workspace,
        )
    st.divider()
    if st.button("로그아웃", key="sidebar_logout", use_container_width=True):
        st.session_state.clear()
        st.logout()
        # st.logout() only enqueues a redirect instruction for the browser; it
        # does not stop this run. Without st.stop(), the script would keep
        # going into pg.run() with session_state already cleared and crash
        # (AttributeError on session_state.account), which can disrupt the
        # redirect message actually reaching the browser.
        st.stop()

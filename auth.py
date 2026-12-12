"""Shared-password gate for the app.

The password lives in Streamlit's secrets, never in the repository:
  - locally:  .streamlit/secrets.toml   (git-ignored)
  - deployed: App settings -> Secrets, in Community Cloud

This is a single password shared by everyone who has it. It keeps casual
visitors out of a public URL. It is not per-user accounts, it does not
identify who is looking, and it should not guard anything confidential.
For that, use Community Cloud's private-app sharing or st.login().
"""
from __future__ import annotations

import hmac

import streamlit as st


def require_password() -> None:
    """Block the app until the correct password is entered.

    Call once, immediately after st.set_page_config and before anything
    else renders. Halts the script with st.stop() until authenticated.
    """
    if st.session_state.get("auth_ok", False):
        return

    try:
        expected = st.secrets["password"]
    except (KeyError, FileNotFoundError):
        st.error("No password is configured for this app.")
        st.caption(
            "Set one in .streamlit/secrets.toml locally, or under "
            "App settings -> Secrets on Streamlit Community Cloud:\n\n"
            '    password = "your-password-here"'
        )
        st.stop()

    def _check() -> None:
        # compare_digest: constant-time, so response timing leaks nothing
        if hmac.compare_digest(st.session_state.get("pw", ""), expected):
            st.session_state["auth_ok"] = True
        else:
            st.session_state["auth_failed"] = True
        st.session_state.pop("pw", None)   # never keep the attempt around

    st.title("Scaffold hopping with WHALES")
    st.text_input("Password", type="password", key="pw", on_change=_check)
    if st.session_state.get("auth_failed"):
        st.error("Incorrect password.")
    st.stop()

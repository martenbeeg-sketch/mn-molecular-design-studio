"""Shortlist review controls. Keep the notes editor out of the browsing flow."""
from datetime import datetime
from html import escape
import sqlite3

import streamlit as st

from . import browser_reviews as reviews
from .browser_home_ui import _plain

_COLORS = {"Promising": "#26916c", "Uncertain": "#be831d", "Rejected": "#bb5859", "Unrated": "#7f8a98"}


def summary(current):
    decision = current["decision"]
    label = "Note" if decision == "Unrated" else decision
    tags = "".join(f'<span>#{escape(t)}</span>' for t in current["tags"][:3])
    return (f'<span class="decision" style="border-color:{_COLORS[decision]}">{label}</span>' + tags)


def previous(history):
    for _, entry in history:
        stamp = datetime.fromisoformat(entry["at"]).strftime("%d %b %Y · %H:%M UTC")
        st.markdown("**" + entry["decision"] + "** · " + stamp)
        if entry["tags"]:
            st.caption(_plain(" · ".join(entry["tags"])))
        for text in (entry["criteria"], entry["note"]):
            if text:
                st.text(text)


@st.dialog("Private review")
def edit(database, user, pick, row, history):
    st.markdown("**" + _plain(row.label) + "**")
    st.caption(_plain(row.detail))
    st.caption("Only you can see this review. It follows this exact item across your shortlists.")
    expected, current = history[0] if history else (None, {})
    with st.form("shortlist-review-form"):
        decision = st.segmented_control("Decision", list(reviews.DECISIONS),
            default=current.get("decision", "Unrated"), required=True, key="review-decision")
        criteria = st.text_input("Selection criteria", value=current.get("criteria", ""),
                                 max_chars=360, placeholder="What did you check?", key="review-criteria")
        note = st.text_area("Private notes", value=current.get("note", ""), height=100,
                            max_chars=2000, placeholder="Why this decision?", key="review-note")
        tags = st.text_input("Tags", value=", ".join(current.get("tags", [])),
                             placeholder="Separate tags with commas", key="review-tags")
        save = st.form_submit_button("Save review", key="review-save", type="primary")
    clear = False
    if history:
        with st.expander(f"Saved reviews · {len(history)}"):
            previous(history)
            if st.checkbox("Delete my entire review history for this item", key="review-confirm"):
                clear = st.button("Delete reviews", key="review-clear")
    if save or clear:
        try:
            value = None if clear else reviews.review(decision, note, tags, criteria)
            reviews.change(database, user, pick, value, expected=expected)
        except ValueError as exc:
            st.warning(str(exc))
        except (OSError, sqlite3.Error):
            st.error("Could not save your review. Close and reopen the item to try again.")
        else:
            st.session_state["browser-shortlist-notice"] = "Review history removed." if clear else "Private review saved."
            st.rerun(scope="app")

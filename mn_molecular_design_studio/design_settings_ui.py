"""Common widgets for design settings on tiles and canvas nodes."""
from __future__ import annotations

import streamlit as st


def render_design_task(labels, initial, *, key):
    """Choose from the tasks supported by the current entry point."""
    default = initial if initial in labels else next(iter(labels))
    return st.pills(
        "Design task", list(labels), format_func=labels.get, default=default,
        selection_mode="single", key=key,
    ) or default


def render_length_bounds(minimum, maximum, *, label, keys, upper_limit=None):
    lower_column, upper_column = st.columns(2)
    return (
        lower_column.number_input(f"Minimum {label}", min_value=1, max_value=upper_limit,
                                  value=minimum, step=1, key=keys[0]),
        upper_column.number_input(f"Maximum {label}", min_value=1, max_value=upper_limit,
                                  value=maximum, step=1, key=keys[1]),
    )

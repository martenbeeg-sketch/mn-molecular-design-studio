"""Compact execution review with the same editable steps as the canvas."""
import re

import streamlit as st

from mn_molecular_design_studio import dataset_structure_input
from mn_molecular_design_studio.pipeline_execution_review import execution_rows, overview
from mn_molecular_design_studio.pipeline_saved_inputs import graph_structure_names


# Keep native keyboard-accessible Streamlit disclosures. The four bold phrases
# in each summary line up with the headings, and wrap into pairs on narrow screens.
_REVIEW_STYLE = """
<style>
.st-key-run-review-grid {
    --review-columns: minmax(0, 1.65fr) minmax(0, 1.32fr) minmax(0, .8fr) minmax(0, 1.1fr);
    --review-line: rgba(118, 135, 129, .24);
    container-type: inline-size;
    border: 1px solid var(--review-line);
    border-radius: 12px;
    overflow: hidden;
}
.st-key-run-review-grid .run-review-head,
.st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] p {
    display: grid;
    grid-template-columns: var(--review-columns);
    align-items: center;
    column-gap: 16px;
    margin: 0;
}
.st-key-run-review-grid .run-review-head {
    padding: 9px 16px 9px 40px;
    background: rgba(100, 146, 127, .09);
    font-size: .82rem;
    font-weight: 600;
}
.st-key-run-review-grid [data-testid="stExpander"] details {
    border: 0;
    border-top: 1px solid var(--review-line);
    border-radius: 0;
}
.st-key-run-review-grid details > summary {
    padding: 10px 16px 10px 12px;
    min-height: 46px;
}
.st-key-run-review-grid details > summary:hover, .st-key-run-review-grid details[open] > summary {
    background: rgba(100, 146, 127, .07);
}
.st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] {flex: 1; min-width: 0}
.st-key-run-review-grid summary p strong {
    font-size: .91rem;
    font-weight: 400;
    line-height: 1.35;
    overflow-wrap: anywhere;
    font-variant-numeric: tabular-nums;
}
.st-key-run-review-grid summary p strong:first-child {font-weight: 600}
.st-key-run-review-grid summary p strong:last-child {font-weight: 500}
@container (max-width: 630px) {
    .st-key-run-review-grid .run-review-head {display:none}
    .st-key-run-review-grid details > summary [data-testid="stMarkdownContainer"] p {
        grid-template-columns: 1fr 1fr;
        row-gap: 4px;
    }
    .st-key-run-review-grid summary p strong:first-child {grid-column: 1 / -1}
    .st-key-run-review-grid summary p strong:nth-child(3)::before {content: "Batch · "}
    .st-key-run-review-grid summary p strong:last-child {grid-column: 1 / -1}
}
</style>
"""


def show_review(prefix, project_id, graph, review, open_editor):
    def plain(text):
        # File, step and item names are text, even when they contain Markdown syntax.
        return re.sub(r"([\\\[\]<>*_~\x60$])", r"\\\1", text)

    def caption(text):
        st.caption(plain(text))

    def show_selection(selection):
        caption(selection.summary)
        if selection.labels:
            limit = 12
            names = " · ".join(selection.labels[:limit])
            extra = len(selection.labels) - limit
            caption(f"{names} · +{extra:,} more" if extra > 0 else names)

    rows = execution_rows(review, read_path=dataset_structure_input.readable_input_path, names=graph_structure_names(graph, project_id))
    if not rows:
        st.subheader("Review pipeline", anchor=False)
        return
    main = [row for row in rows if row.main]
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Review pipeline", anchor=False, width="content")
        st.caption(overview(rows))
        if main and len(main) < len(rows):
            show_all = st.toggle("All steps", key=f"{prefix}-all-steps-{graph['id']}",
                                 help="Include input sources, routing, screening rounds and Results.")
            if not show_all:
                rows = main
    scheduler_key = f"{prefix}-{graph['id']}-scheduled-step"
    screening = {key: (label, detail) for label, key, detail, missing in review.screening if not missing}
    st.html(_REVIEW_STYLE)
    with st.container(key="run-review-grid", gap=None):
        st.html('<div class="run-review-head"><span>Step</span><span>Input</span>'
                '<span>Batch size</span><span>Expected work</span></div>')
        for row in rows:
            node_id, data, step = row.node_id, row.data, row.step
            selection, connections = row.selection, row.connections
            values = [data["label"], row.inputs, row.batch, row.work]
            heading = " ".join(f"**{plain(' '.join(value.split()) or '—')}**" for value in values)
            with st.expander(heading):
                st.text(data["label"])
                caption(" · ".join([step["status"], *step["outputs"]]))
                if row.note:
                    caption(row.note)
                if row.settings:
                    caption(" · ".join(row.settings))
                if node_id in screening and not step["issues"]:
                    label, detail = screening[node_id]
                    caption(f"{label} · {detail}")
                    st.button("Configure", key=prefix + "-run-input-" + node_id,
                              help=f"Configure {label}", on_click=open_editor, args=(prefix, node_id))
                if selection:
                    show_selection(selection)
                    if selection.expected_samples is not None:
                        caption(f"Requested prediction samples · {selection.expected_samples:,}")
                for origin, source_selection in connections:
                    st.text(origin)
                    if source_selection:
                        show_selection(source_selection)
                    else:
                        st.caption("Input details resolve when the source step runs.")
                if node_id not in screening and not step["native"]:
                    st.button("Edit step", key=f"{prefix}-run-edit-{node_id}", on_click=open_editor, args=(prefix, node_id))
                if not data.get("enabled", True) or data.get("retained_run_dir"):
                    continue
                native, scheduler, editor = step["native"], step["scheduler"], step["editor"]
                for label, value in native:
                    st.caption(f"{label} · {value:,}" if value is not None else f"{label} · Tool default")
                if native:
                    st.button("Edit tool batching", key=f"{prefix}-run-tool-batch-{node_id}",
                              on_click=open_editor, args=(prefix, node_id))
                if scheduler:
                    st.caption(scheduler)
                if editor:
                    st.button("Edit scheduler batching", key=f"{prefix}-run-scheduler-batch-{node_id}",
                              on_click=st.session_state.update, args=({prefix + "-resources-open": True,
                                  scheduler_key: node_id if editor == "step" else None},))

"""One paged candidate table for local and distributed Results."""

import streamlit as st

from mn_molecular_design_studio.candidate_table import TableQuery
from mn_molecular_design_studio.cluster.transport import ClusterUnavailable
from mn_molecular_design_studio.result_details_ui import result_field_label


def _reset(key, query):
    st.session_state[key] = {"query": query}


def _query_form(key, page, query):
    sorts = {"recorded": "Recorded order", "candidate": "Candidate", "stage": "Stage",
             "tool": "Tool", "length": "Length"}
    sorts.update({"metric." + field: result_field_label(field) for field in page["metric_fields"]})

    def options(label, values, field, panel):
        choices = [None, *values]
        current = query.get(field)
        return panel.selectbox(label, choices, index=choices.index(current) if current in choices else 0,
                               format_func=lambda value: value if value is not None else "All")

    with st.form(key + "-filters", border=False):
        search = st.text_input("Search candidates", value=query.get("query", ""), max_chars=200,
                               placeholder="ID, name, sequence or tool")
        left, right = st.columns(2)
        stage = options("Stage", page["stages"], "stage", left)
        tool = options("Tool", page["tools"], "tool", right)
        sort_keys = list(sorts)
        current_sort = query.get("sort_by", "recorded")
        order = left.selectbox("Sort by", sort_keys, index=sort_keys.index(current_sort) if current_sort in sorts else 0,
                               format_func=sorts.get)
        direction = right.selectbox("Order", ["asc", "desc"], index=int(query.get("direction") == "desc"),
                                    format_func={"asc": "Ascending", "desc": "Descending"}.get)
        metric, minimum, maximum = None, None, None
        if page["metric_fields"]:
            metric_col, min_col, max_col = st.columns(3)
            metric = options("Filter by score", page["metric_fields"], "metric", metric_col)
            minimum = min_col.number_input("Minimum", value=query.get("minimum"))
            maximum = max_col.number_input("Maximum", value=query.get("maximum"))
        if st.form_submit_button("Apply"):
            if metric is None and (minimum is not None or maximum is not None):
                st.warning("Choose a score to apply the range.")
                return
            if minimum is not None and maximum is not None and minimum > maximum:
                st.warning("The minimum score must be at most the maximum.")
                return
            next_query = TableQuery(query=search, stage=stage, tool=tool, sort_by=order, direction=direction,
                                    metric=metric, minimum=minimum, maximum=maximum)
            _reset(key, next_query.model_dump())
            st.rerun()


def render_candidate_table(key, fetch, *, poll=None, download=None):
    state = st.session_state.get(key, {})
    query = state.get("query", {})
    page = state.get("page")
    if page is None and not state.get("command_id") and not state.get("error"):
        try:
            result = fetch(TableQuery.model_validate(query))
            if result.get("command_id"):
                state = {"query": query, "command_id": result["command_id"]}
            else:
                state = {"query": query, "page": result}
        except (OSError, ValueError, ClusterUnavailable) as exc:
            state = {"query": query, "error": str(exc)}
        st.session_state[key] = state

    if command_id := state.get("command_id"):
        @st.fragment(run_every=1)
        def pending():
            try:
                operation = poll(command_id)
            except (OSError, ValueError, ClusterUnavailable) as exc:
                st.info(str(exc))
                return
            status = operation["status"]
            if status not in {"completed", "failed", "cancelled"}:
                st.info("Waiting for the Results-owning workstation.")
                return
            result = operation.get("response") or {}
            if status == "completed" and not result.get("collection_changed"):
                st.session_state[key] = {"query": query, "page": result}
            else:
                error = result.get("message") or operation.get("error") or "This page is unavailable."
                st.session_state[key] = {"query": query, "error": error}
            st.rerun(scope="app")
        pending()
        return
    if state.get("error"):
        st.warning(state["error"])
        st.button("Reload candidate table", key=key + "-reload", on_click=_reset, args=(key, {}))
        return
    page = state["page"]
    st.subheader("Candidates")
    _query_form(key, page, query)

    fields = page["metric_fields"]
    selected_scores = [query.get("sort_by", "").removeprefix("metric."), query.get("metric")]
    defaults = list(dict.fromkeys([field for field in selected_scores if field in fields] + fields[:5]))
    displayed = st.multiselect("Score columns", fields, default=defaults, format_func=result_field_label,
                               key=key + "-columns")
    if page["items"]:
        rows = [{"Candidate": row["candidate_id"], **({"Name": row["name"]} if row["name"] else {}),
                 "Stage": row["stage"], "Tool": row["tool"], "Length": row["length"], "Sequence": row["sequence"],
                 **{result_field_label(metric): row["metrics"].get(metric) for metric in displayed}}
                for row in page["items"]]
        st.dataframe(rows, hide_index=True, width="stretch")
        st.caption(f"{page['offset']+1:,}–{page['offset']+len(rows):,} of {page['matched']:,} matching "
                   f"· {page['total']:,} total")
    else:
        st.info("No candidate records match these filters.")
    previous, following, refresh = st.columns(3)
    move = query | {"revision": page["revision"], "limit": page["limit"]}
    previous.button("Previous", key=key + "-previous", disabled=page["offset"] == 0, on_click=_reset,
                    args=(key, move | {"offset": max(0, page["offset"] - page["limit"])}))
    following.button("Next", key=key + "-next", disabled=page["next_offset"] is None, on_click=_reset,
                     args=(key, move | {"offset": page["next_offset"]}))
    refresh.button("Refresh table", key=key + "-refresh", on_click=_reset,
                   args=(key, query | {"offset": 0, "revision": None}))
    if download is not None:
        st.download_button("Download all candidates", data=download, file_name="candidates.jsonl",
                           mime="application/x-ndjson", key=key + "-download", on_click="ignore")

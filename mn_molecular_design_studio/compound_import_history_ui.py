"""Review difficult compound rows and inspect saved decisions in Datasets."""
from __future__ import annotations

from pathlib import Path

import streamlit as st


def render_import_history(database, user, group, *, prefix):
    from mn_molecular_design_studio.database_actions_ui import read_only_workspace
    from mn_molecular_design_studio.compound_import_history import reopen_excluded
    from mn_molecular_design_studio.navigation import request_dataset_import

    batches = database.import_batches(user, group["id"])
    if (not group.get("shared_reader") and
            len(group.get("origin", {}).get("_replica_imports", {})) > len(batches)):
        st.caption("Import history is waiting for verified files from the original workstation.")
    if not batches:
        return
    lookup = {row["id"]: row for row in batches}
    toggle_key = prefix + "-import-history-" + group["id"]
    batch_key = prefix + "-import-batch-" + group["id"] + "-" + batches[0]["id"]
    requested = st.session_state.get("datasets-show-import-batch")
    if requested and requested[0] == group["id"] and requested[1] in lookup:
        st.session_state.pop("datasets-show-import-batch")
        st.session_state[toggle_key] = True
        st.session_state[batch_key] = requested[1]
    if not st.toggle("Show import history", key=toggle_key):
        return

    def label(value):
        item = lookup[value]
        source = "Corrections" if item["summary"].get("retry_of") else item["source_name"]
        return f"{source} · {item['created_at'][:19]}"

    batch_id = st.selectbox("Import batch", list(lookup), key=batch_key, format_func=label)
    batch = lookup[batch_id]
    summary = batch["summary"]
    failures = summary.get("invalid_rows", 0) + summary.get("empty_rows", 0)
    if summary.get("retry_of"):
        st.text("Corrections from " + batch["source_name"])
    duplicates = summary.get("duplicate_rows", 0)
    st.caption(f"{summary.get('reviewed_rows', 0):,} corrected · {duplicates:,} "
               f"{'duplicate' if duplicates == 1 else 'duplicates'} · {failures:,} excluded")
    if any(item["summary"].get("retry_of") == batch_id for item in batches):
        st.caption("A later corrections batch exists. This report shows the original decisions.")
    if (failures and batch.get("source_path") and batch["mapping"].get("smiles_column")
            and not read_only_workspace() and not group.get("read_only")
            and (group["owner_id"] == user["id"] or user.get("role") == "admin")):
        if st.button("Correct excluded rows", icon=":material/edit:", key=f"{prefix}-retry-{batch_id}",
                     help="Reopen only the invalid and blank rows in this batch. The original report stays unchanged."):
            try:
                preview = reopen_excluded(database, user, batch)
            except (OSError, ValueError) as exc:
                st.warning(str(exc))
            else:
                request_dataset_import(st.session_state, "retry")
                st.session_state.update({"molecular-import-preview": preview, "molecular-import-step": 2,
                                         "molecular-import-group": group["id"]})
                st.rerun()
    render_batch_report(database, user, batch, prefix=prefix)


def render_batch_report(database, user, batch, *, prefix):
    """Keep the saved report searchable without materializing every source row on each rerun."""
    from mn_molecular_design_studio.database_ui import _import_report_frame, _report_csv

    batch_id = batch["id"]
    key = f"{prefix}-history-{batch_id}"
    summary = batch["summary"]
    options = {"All rows": "all", "Invalid or blank": "issues", "Duplicates": "duplicates",
               "Reviewed replacements": "reviewed"}
    controls = st.columns([1, 2])
    mode = controls[0].selectbox("Show rows", list(options), key=key + "-filter",
                                index=3 if summary.get("reviewed_rows") else 0)
    query = controls[1].text_input("Find a saved row", placeholder="Name, ID, SMILES, issue or #12", key=key + "-query").strip()
    page_key = key + "-page"
    signature = (mode, query)
    if st.session_state.get(key + "-filter-state") != signature:
        st.session_state[key + "-filter-state"] = signature
        st.session_state[page_key] = 1
    page = st.session_state.get(page_key, 1)
    size = 100
    result = database.import_batch_page(user, batch_id, view=options[mode], query=query,
                                        offset=(page - 1) * size, limit=size)
    total = result["total"]
    pages = max(1, (total + size - 1) // size)
    if page > pages:
        st.session_state[page_key] = pages
        st.rerun()
    if pages > 1:
        prev, select, nxt = st.columns([1, 2, 1], vertical_alignment="bottom")
        prev.button("Previous rows", disabled=page == 1, key=key + "-prev", width="stretch",
                    on_click=st.session_state.update, kwargs={page_key: page - 1})
        select.number_input("Report page", min_value=1, max_value=pages, step=1, key=page_key)
        nxt.button("Next rows", disabled=page == pages, key=key + "-next", width="stretch",
                   on_click=st.session_state.update, kwargs={page_key: page + 1})
    if total:
        start = result["offset"] + 1
        st.caption(f"{start:,}–{start + len(result['items']) - 1:,} of {total:,} matching rows · "
                   f"{summary.get('unique_structures', 0):,} unique structures in the batch")
        table = _import_report_frame(result["items"])
        if mode == "Reviewed replacements":
            columns = ("Row", "Name", "Input SMILES", "Replacement SMILES", "Review method", "Outcome",
                       "Canonical isomeric SMILES", "Original validation errors", "PubChem CID", "Component selection")
        elif mode == "Invalid or blank":
            columns = ("Row", "Name", "Input SMILES", "Errors", "Outcome", "Suggested SMILES (review only)")
        else:
            columns = ("Row", "Name", "Outcome", "Input SMILES", "Replacement SMILES", "Canonical isomeric SMILES",
                       "Source ID", "Compound ID", "Errors", "Warnings")
        table = [{column: row[column] for column in columns} for row in table]
        st.dataframe(table, hide_index=True, width="stretch")
    else:
        st.info("No source rows match these filters.")
    st.download_button("Download full validation report", lambda: _report_csv(database.iter_import_batch_rows(user, batch_id)),
                       file_name=Path(batch["source_name"]).stem + "-validation.csv", on_click="ignore",
                       mime="text/csv", key=key + "-download")
    if summary.get("unique_structures"):
        st.download_button("Download unique SMILES",
                           lambda: _report_csv(database.iter_import_batch_rows(user, batch_id), unique=True),
                           file_name=Path(batch["source_name"]).stem + "-unique.csv", on_click="ignore",
                           mime="text/csv", key=key + "-unique")
    if total and st.toggle("Review rules for this page", key=key + "-rules"):
        from mn_molecular_design_studio.review_rules_ui import render_review

        st.caption("Review the visible rows only. Issues count warnings and errors, with at least one for "
                   "duplicate, invalid or empty rows. The saved batch stays unchanged.")
        render_review(user["id"], key + "-review", [
            dict(name=row["name"], identifier=row["source_id"], status=row["status"],
                 issues=max(len(row["warnings"]) + len(row["errors"]), int(row["status"] in {"duplicate", "empty", "invalid"})))
            for row in result["items"]])
    if batch.get("source_path") and st.button("Verify original upload", key=key + "-verify"):
        try:
            _, content = database.verified_import_source(user, batch_id)
        except (OSError, ValueError) as exc:
            st.warning(str(exc))
        else:
            st.caption(f"Verified SHA-256 · {batch['source_sha256']}")
            st.download_button("Download original upload", content, file_name=batch["source_name"],
                               on_click="ignore", key=key + "-upload")
    elif not batch.get("source_path"):
        st.caption("The original upload was not retained with this report.")


def render_member_reviews(record):
    reviews = [source for source in record["sources"] if source.get("compound_review") or source.get("corrected_smiles")]
    if not reviews:
        return
    with st.expander("Compound import history"):
        for source in reviews:
            review = source.get("compound_review") or {}
            candidate = review.get("candidate") or {}
            label = f"{source.get('source_id') or record['name']} · {review.get('method') or 'Manual replacement'}"
            if cid := candidate.get("cid"):
                label += f" · PubChem CID {cid}"
            st.write(label)
            st.caption(f"{source.get('source_name')} · row {source.get('source_row')}")
            st.caption("Original SMILES")
            st.code(source.get("raw_smiles") or "Blank", language=None, wrap_lines=True)
            st.caption("Accepted SMILES")
            st.code(source.get("canonical_smiles") or source.get("corrected_smiles"), language=None, wrap_lines=True)
            if selection := candidate.get("component_selection"):
                st.caption(selection)
            if run := review.get("review_run_id"):
                st.caption(f"MN-Ligand review {run}")

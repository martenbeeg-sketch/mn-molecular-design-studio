"""Review difficult compound rows and inspect saved decisions in Datasets."""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import streamlit as st


def _pubchem_replacement(row, key):
    from mn_molecular_design_studio.compound_import_history import pubchem_review
    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.workflows import compound_pubchem

    fields = {label.casefold().strip(): str(value).strip() for label, value in (row.get("source_data") or {}).items()}
    cas = fields.get("cas no.") or fields.get("cas number") or fields.get("cas") or ""
    query_type = st.radio("Search by", ["CAS number", "Compound name"], index=0 if cas else 1,
                          horizontal=True, key=f"{key}-mode")
    search = st.text_input("PubChem query", value=cas if query_type == "CAS number" else row["name"],
                           key=f"{key}-query-{query_type}").strip()
    result_key = f"{key}-results"
    if st.button("Search PubChem", key=key + "-search", disabled=not search):
        try:
            with st.spinner("Searching PubChem…"):
                hits = compound_pubchem.search_pubchem_candidates(search,
                    query_type="cas" if query_type == "CAS number" else "name")
            st.session_state[result_key] = hits
            st.session_state.pop(result_key + "-candidate", None)
            if not hits:
                st.info("PubChem returned no matching structures.")
        except (ValueError, OSError) as exc:
            st.error(str(exc))
    if hits := st.session_state.get(result_key):
        choice = st.selectbox("PubChem structure", range(len(hits)), index=None, key=result_key + "-candidate",
                              format_func=lambda index: f"CID {hits[index]['cid']} · {hits[index]['molecular_formula']}")
        if choice is not None and choice < len(hits):
            candidate = hits[choice]
            st.code(candidate["smiles"], language=None, wrap_lines=True)
            vendor_formula = fields.get("molecular formula") or fields.get("formula")
            if vendor_formula:
                comparison = compound_pubchem.compare_molecular_formulas(vendor_formula, candidate["molecular_formula"])
                st.caption(comparison["message"])
                candidate = {**candidate, "vendor_formula": vendor_formula, "formula_comparison": comparison}
            components = compound_pubchem.pubchem_component_options(candidate["smiles"])
            selected = 0
            if len(components) > 1 or components[0]["occurrences"] > 1:
                selected = st.selectbox("Component to import", range(len(components)), index=None,
                    format_func=lambda index: f"{components[index]['formula']} · {components[index]['smiles']}",
                    key=f"{result_key}-component-{candidate['cid']}")
            if selected is not None:
                parent = compound_pubchem.selected_parent_candidate(candidate, components[selected])
                from mn_molecular_design_studio.cofolding_input import _smiles_preview

                if picture := _smiles_preview(parent["smiles"]):
                    st.image(picture)
                if st.button("Accept selected structure", key=key + "-accept"):
                    if len(components) > 1 or components[0]["occurrences"] > 1:
                        parent["component_selection"] = "user-selected component"
                    return pubchem_review(parent, source="Studio", query=candidate.get("query"),
                        query_type=candidate.get("query_type"), reviewed_at=datetime.now(timezone.utc).isoformat())
    return None


def render_compound_review(original, effective, changes, *, key):
    from mn_molecular_design_studio.cofolding_input import _smiles_preview
    from mn_molecular_design_studio.molecule_imports import validated_compound_smiles

    number = original["row_number"]
    key = f"{key}-row-{number}"
    st.markdown(f"**Review row {number:,}**")
    with st.container(border=True):
        source, replacement = st.columns(2)
        with source:
            st.markdown("**Original entry**")
            st.text(original["name"])
            if original["source_id"] and original["source_id"] != original["name"]:
                st.caption(original["source_id"])
            st.code(original["raw_smiles"] or "Blank SMILES", language=None, wrap_lines=True)
            for issue in original["errors"]:
                st.caption(issue)
            if suggestion := original.get("annotation_stripped_candidate"):
                st.caption("Candidate after removing vendor annotation")
                st.code(suggestion, language=None, wrap_lines=True)
            if review := effective.get("review"):
                st.caption(f"Accepted replacement · {review['method']}")
                st.code(effective["canonical_smiles"], language=None, wrap_lines=True)
        with replacement:
            st.markdown("**Replacement**")
            mode = st.radio("Replacement source", ["Manual SMILES", "PubChem"], horizontal=True, key=key + "-method")
            if mode == "PubChem":
                accepted = _pubchem_replacement(original, key + "-pubchem")
                if accepted:
                    changes[number] = accepted
                    st.rerun()
            else:
                smiles = st.text_input("Replacement SMILES", value=effective.get("corrected_smiles", ""),
                                       key=key + "-smiles").strip()
                valid = False
                if smiles:
                    try:
                        validated_compound_smiles(smiles)
                    except ValueError as exc:
                        st.warning(str(exc))
                    else:
                        valid = True
                        if picture := _smiles_preview(smiles):
                            st.image(picture)
                if st.button("Apply correction", disabled=not valid, key=key + "-apply"):
                    changes[number] = {"method": "Manual replacement", "smiles": smiles}
                    st.rerun()
            if number in changes and st.button("Clear correction", key=key + "-clear"):
                changes.pop(number)
                st.session_state.pop(key + "-smiles", None)
                st.rerun()


def render_import_history(database, user, group, *, prefix):
    batches = database.import_batches(user, group["id"])
    if not batches:
        return
    if not st.toggle("Show import history", key=prefix + "-import-history-" + group["id"]):
        return
    lookup = {row["id"]: row for row in batches}
    batch_id = st.selectbox("Import batch", list(lookup), key=prefix + "-import-batch-" + group["id"],
                            format_func=lambda value: f"{lookup[value]['source_name']} · {lookup[value]['created_at'][:19]}")
    batch = lookup[batch_id]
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
    query = controls[1].text_input("Find a saved row", placeholder="Name, ID or #12", key=key + "-query").strip()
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
            columns = ("Row", "Compound ID", "Input SMILES", "Replacement SMILES", "Review method", "PubChem CID",
                       "Component selection", "Status", "Review run")
            table = [{column: row[column] for column in columns} for row in table]
        st.dataframe(table, hide_index=True, width="stretch")
    else:
        st.info("No source rows match these filters.")
    st.download_button("Download full validation report", lambda: _report_csv(database.iter_import_batch_rows(user, batch_id)),
                       file_name=Path(batch["source_name"]).stem + "-validation.csv", on_click="ignore",
                       mime="text/csv", key=key + "-download")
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

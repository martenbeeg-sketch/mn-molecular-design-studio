"""Guided, reversible review of one SMILES import at a time."""
from __future__ import annotations

import hashlib
from datetime import datetime, timezone

import streamlit as st

from mn_molecular_design_studio import molecule_imports as imports


def _pubchem_replacement(row, key, rows):
    from mn_molecular_design_studio.compound_import_history import pubchem_review
    from mn_molecular_design_studio.engine.workflow_engine.vendor.ligand_runtime.mn_ligand.workflows import compound_pubchem

    fields = {label.casefold().strip(): str(value).strip() for label, value in (row.get("source_data") or {}).items()}
    cas = fields.get("cas no.") or fields.get("cas number") or fields.get("cas") or ""
    query_type = st.radio("Search by", ["CAS number", "Compound name"], index=0 if cas else 1,
                          horizontal=True, key=f"{key}-mode")
    search = st.text_input("PubChem query", value=cas if query_type == "CAS number" else row["name"],
                           key=f"{key}-query-{query_type}").strip()
    st.caption("Search sends this query to PubChem. Check the identity and formula before accepting a match.")
    result_key = f"{key}-results"
    query = query_type, search
    if st.session_state.get(result_key + "-query") != query:
        st.session_state.pop(result_key, None)
    if st.button("Search PubChem", key=key + "-search", disabled=not search):
        st.session_state.pop(result_key, None)
        st.session_state[result_key + "-query"] = query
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
                if _preview(parent["smiles"], row, rows) and st.button("Accept selected structure", key=key + "-accept"):
                    if len(components) > 1 or components[0]["occurrences"] > 1:
                        parent["component_selection"] = "user-selected component"
                    return pubchem_review(parent, source="Studio", query=candidate.get("query"),
                        query_type=candidate.get("query_type"), reviewed_at=datetime.now(timezone.utc).isoformat())
    return None


def _preview(smiles, original, rows):
    """Use the same sanitization, descriptors and identity as the final import."""
    from mn_molecular_design_studio.cofolding_input import _smiles_preview

    try:
        mol = imports.validated_compound_smiles(smiles)
        canonical, connectivity, _, _, warnings, info = imports._small_molecule_analysis_row(mol)
    except (ValueError, RuntimeError) as exc:
        st.warning(str(exc))
        return False

    number = original["row_number"]
    other = next((r for r in rows if r["row_number"] != number and r["canonical_smiles"] == canonical), None)
    if other:
        first, later = sorted([number, other["row_number"]])
        message = f"Row {later} will be a duplicate of row {first}. One structure will be saved."
    elif any(r["row_number"] != number and r["connectivity_smiles"] == connectivity for r in rows):
        message = "Different isomeric SMILES. This stays a separate structure."
    else:
        message = "Unique in this import."
    drawing, details = st.columns([1, 3])
    if picture := _smiles_preview(canonical):
        drawing.image(picture, width="stretch")
    with details.container(gap="xxsmall"):
        st.caption(f"Canonical SMILES · RDKit · {info['formula']} · {info['molecular_weight']:.2f} g/mol")
        st.code(canonical, language=None, wrap_lines=True)
        st.write(message)
    for warning in warnings:
        st.caption(warning)
    return True


def _replacement(original, effective, key, rows):
    suggestion = original.get("suggested_smiles")
    modes = (["Suggestion"] if suggestion else []) + ["Manual SMILES", "Draw", "PubChem"]
    mode = st.radio("Replacement source", modes, horizontal=True, key=key + "-method", label_visibility="collapsed")
    if mode == "PubChem":
        return _pubchem_replacement(original, key + "-pubchem", rows)
    label = "Apply correction"
    if mode == "Suggestion":
        smiles = suggestion
        method = "Cleanup suggestion"
        st.caption(original["candidate_status"] + ". Verify the structure before accepting.")
        st.code(smiles, language=None, wrap_lines=True)
        label = "Accept suggestion"
    elif mode == "Draw":
        from mn_molecular_design_studio.molecule_sketcher import render_sketcher

        st.caption("Draw the replacement and choose Use drawing to validate it.")
        drawing = render_sketcher(key=key + "-drawing")
        smiles = (drawing or {}).get("smiles", "")
        method = "Molecule drawing"
    else:
        method = "Manual replacement"
        smiles = st.text_input("Replacement SMILES", value=effective.get("corrected_smiles", original["raw_smiles"]),
                               placeholder="Enter one SMILES and press Enter", key=key + "-smiles").strip()
    changed = bool(smiles and smiles != original["raw_smiles"])
    valid = changed and _preview(smiles, original, rows)
    # An edit must render its own preview before it can be accepted.
    preview_key = hashlib.sha256((mode + smiles).encode()).hexdigest()[:16]
    if st.button(label, disabled=not valid, type="primary", key=key + "-apply-" + preview_key):
        return {"method": method, "candidate": {"smiles": smiles},
                **({"action": original["candidate_status"]} if mode == "Suggestion" else {}),
                "reviewed_at": datetime.now(timezone.utc).isoformat()}
    return None


def _decide(key, changes, number, choice, *, undo=False):
    if undo:
        st.session_state.pop(key + "-last", None)
    else:
        st.session_state[key + "-last"] = (number, changes.get(number))
    if choice is None:
        changes.pop(number, None)
    else:
        changes[number] = choice
    st.session_state[key + "-revision"] = st.session_state.get(key + "-revision", 0) + 1
    st.rerun()


def _issue_card(original, effective, changes, key, rows, left, right):
    number = original["row_number"]
    row_key = f"{key}-row-{number}"
    with left:
        st.code(original["raw_smiles"] or "Blank SMILES", language=None, wrap_lines=True)
        for issue in original["errors"]:
            st.write(issue)
        if effective.get("report_only"):
            st.caption("Kept in the report only.")
        elif st.button("Keep in report only", key=row_key + "-skip"):
            _decide(key, changes, number, {"method": "Report only"})
        if number in changes and st.button("Restore original", key=row_key + "-clear"):
            _decide(key, changes, number, None)
    with right:
        if review := effective.get("review"):
            st.caption(f"Accepted replacement · {review['method']}")
            _preview(effective["canonical_smiles"], original, rows)
        elif choice := _replacement(original, effective, row_key, rows):
            _decide(key, changes, number, choice)


def _filtered(rows, view, query):
    predicates = {
        "Rows to correct": lambda row: row["status"] in {"invalid", "empty"} and not row.get("report_only"),
        "Duplicates": lambda row: row["status"] == "duplicate",
        "Reviewed": lambda row: row.get("review"),
        "Report only": lambda row: row.get("report_only"),
        "Warnings": lambda row: row.get("warnings"),
        "Already saved": lambda row: row.get("matched_existing"),
    }
    if predicate := predicates.get(view):
        rows = [row for row in rows if predicate(row)]
    if not query:
        return rows
    if query.startswith("#") and query[1:].isdecimal():
        return [row for row in rows if str(row["row_number"]) == query[1:]]
    return [row for row in rows if any(query in str(row.get(field, "")).casefold() for field in
            ("source_id", "compound_id", "name", "raw_smiles", "corrected_smiles", "canonical_smiles"))
            or any(query in message.casefold() for message in row["errors"] + row["warnings"])]


def _display_row(row, mapping):
    status = row["status"]
    if row.get("report_only"):
        status = "Report only"
    elif row.get("review"):
        status = "Reviewed · " + status
    return {"Row": row["row_number"],
            **({"File line": row["source_line"]} if row.get("source_line") != row["row_number"] else {}),
            "Status": status,
            **({"Source ID": row["source_id"]} if mapping.get("id_column") else {}),
            "Name": row["name"], "Original SMILES": row["raw_smiles"],
            "Replacement": row.get("corrected_smiles", ""),
            "Issue": " · ".join([
                *([f"Duplicate of row {row['duplicate_of_row']}"] if row.get("duplicate_of_row") else []),
                *row["errors"], *row["warnings"],
            ])}


def _row_label(row):
    parts = [f"Row {row['row_number']}"]
    if row.get("source_line") and row["source_line"] != row["row_number"]:
        parts.append(f"line {row['source_line']}")
    if row["source_id"] and row["source_id"] != row["name"]:
        parts.append(row["source_id"])
    parts.append(row["name"])
    return " · ".join(parts)


def render_validation(audit, invalid, changes, *, key):
    from mn_molecular_design_studio.cofolding_input import _smiles_preview

    filters = ["Rows to correct", "All rows", "Duplicates", "Reviewed", "Report only"] if invalid else ["All rows", "Duplicates"]
    if any(row.get("warnings") for row in audit["rows"]):
        filters.append("Warnings")
    if audit["summary"].get("existing_structure_matches"):
        filters.append("Already saved")
    view_col, search_col = st.columns([2, 3])
    view = view_col.selectbox("Show rows", filters, key=key + "-filter")
    query = search_col.text_input("Find a source row", placeholder="Name, ID, SMILES, issue or #row number",
                                  key=key + "-search").strip().casefold()
    rows = _filtered(audit["rows"], view, query)
    if invalid:
        pending = len(invalid) - audit["summary"].get("reviewed_rows", 0) - audit["summary"]["report_only_rows"]
        progress, undo = st.columns([4, 1], vertical_alignment="center")
        progress.caption(f"{pending:,} left to review · {audit['summary'].get('reviewed_rows', 0):,} corrected · "
                         f"{audit['summary']['report_only_rows']:,} marked for report only")
        if last := st.session_state.get(key + "-last"):
            number, previous = last
            if undo.button(f"Undo row {number}", key=key + "-undo", icon=":material/undo:"):
                _decide(key, changes, number, previous, undo=True)
    if not rows:
        if view == "Rows to correct" and not query:
            st.success("Review complete. Check Reviewed or Report only to revisit a decision.")
        else:
            st.caption("No rows match this view. Try All rows or change your search.")
        return

    size = 100
    if len(rows) > size:
        pages = (len(rows) + size - 1) // size
        page_key = f"{key}-page-{view}-" + hashlib.sha256(query.encode()).hexdigest()[:12]
        if st.session_state.get(page_key, 1) > pages:
            st.session_state[page_key] = pages
        page = st.number_input(f"Validation page (1–{pages} · {len(rows):,} matches)", min_value=1,
                               max_value=pages, step=1, key=page_key)
        offset = (int(page) - 1) * size
        rows = rows[offset:offset + size]

    by_number = {row["row_number"]: row for row in rows}
    numbers = list(by_number)
    token = hashlib.sha256(str(numbers).encode()).hexdigest()[:12]
    table_key = f"{key}-review-table-{view}-{token}"
    # Streamlit retains the prior text when a selectbox with the same key
    # advances to a new list of rows at the same index.
    active_key = f"{key}-active-{view}-{token}"

    def select_cell():
        cells = st.session_state[table_key]["selection"]["cells"]
        if cells and 0 <= cells[0][0] < len(numbers):
            st.session_state[active_key] = numbers[cells[0][0]]

    auto = view in {"Rows to correct", "Reviewed", "Report only"}
    if auto or st.session_state.get(active_key) in numbers:
        with st.container(border=True):
            left, right = st.columns([2, 3])
            active = left.selectbox("Review row", numbers, key=active_key, label_visibility="collapsed",
                                    format_func=lambda value: _row_label(by_number[value]))
            effective = by_number[active]
            if active in invalid:
                _issue_card(invalid[active], effective, changes, key, audit["rows"],
                            left.container(gap="xsmall"), right.container(gap="xxsmall"))
            else:
                left.code(effective["canonical_smiles"], language=None, wrap_lines=True)
                if effective.get("duplicate_of_row"):
                    left.caption(f"Saved once with row {effective['duplicate_of_row']}.")
                for warning in effective["warnings"]:
                    left.caption(warning)
                if picture := _smiles_preview(effective["canonical_smiles"]):
                    right.image(picture, width=200)
    display = [_display_row(row, audit["mapping"]) for row in rows]
    if not any(row["Replacement"] for row in display):
        for row in display:
            row.pop("Replacement")
    if not auto:
        st.caption("Select a cell to inspect the structure or review a correction.")
    st.dataframe(display, hide_index=True, width="stretch", height=min(300, 38 + 36 * len(rows)),
                 on_select=select_cell, selection_mode="single-cell", key=table_key)

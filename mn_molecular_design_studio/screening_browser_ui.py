"""Small Molecule Scope navigation, verified poses and earlier evidence."""
from __future__ import annotations

from pathlib import Path
import re
import sqlite3

import streamlit as st

from . import screening_index as screening
from .browser_home_ui import _launch, _plain, _reset_explorer
from . import small_molecule_scope as scope
from . import small_molecule_scope_ui as ui
from .small_molecule_scope import ENGINES as _ENGINES


def available(database, user, filters):
    # An explicitly mounted Library snapshot must not inherit the host job catalog.
    if database.root.resolve() != (screening.app_home() / "database").resolve():
        return {}, []
    try:
        ready, pending, evidence = screening.campaigns(database.root, user, filters)
    except (OSError, sqlite3.Error):
        st.warning("Cannot check local redocking runs right now. Try refreshing the page.")
        return {}, []
    if pending:
        from .database_actions_ui import read_only_workspace

        title = "1 screening run needs indexing" if len(pending) == 1 else f"{len(pending)} screening runs need indexing"
        with st.expander(title):
            st.write("The original results stay in Results. If indexing fails again, "
                     "ask an administrator to check the source files and ownership.")
            st.text("\n".join(pending))
            if user.get("role") == "admin" and not read_only_workspace():
                if st.button("Retry indexing", key="screen-retry"):
                    with st.spinner("Checking saved screening results…"):
                        screening.retry_pending(database.root, pending)
                    st.rerun()
    groups = {}
    for item, info in ready:
        # A missing input identifier cannot establish a relationship to another project run.
        key = (item.owner, item.project, info.get("set_id") or item.run, info.get("content_sha256"), info["cohort"])
        groups.setdefault(key, []).append((item, info))
    return groups, evidence


def launch(run="", query=""):
    _reset_explorer()
    st.session_state.update({"data-browser-screening": run or True, "data-browser-view": "Results",
                             "data-browser-home-origin": True, "screen-query": query})


def _label(group):
    item, info = group[0]
    return info.get("set_name") or item.title


def shortcuts(groups, query, *, latest_only=True, projects=None):
    found = False
    for group in groups.values():
        item, info = group[0]
        names = [_label(group), (projects or {}).get(item.project, "")] + [text for c, i in group for text in
            (c.run, c.title, i["target"], *i["engines"], *(_ENGINES.get(e, e) for e in i["engines"]))]
        narrowed = query if query and not any(query.casefold() in n.casefold() for n in names) else ""
        if narrowed:
            try:
                count, _ = screening.compounds(item, narrowed, limit=1)
                if not count:
                    # Strip only collection keywords when the full identity did not match.
                    terms = [t for t in query.split() if not any(t.casefold() in n.casefold() for n in names)]
                    rest = " ".join(terms)
                    if rest != narrowed:
                        narrowed = rest
                        count, _ = screening.compounds(item, narrowed, limit=1)
            except (OSError, ValueError, sqlite3.Error):
                st.warning("Screening results changed. Refresh Home to search again.")
                continue
            if not count:
                continue
        else:
            count = info["compounds"]
        st.button(f"{_plain(_label(group))}  ·  {count:,} compounds  ·  {len(group)} runs",
                  key="home-redocking-" + item.run, icon=":material/compare_arrows:", width="stretch",
                  on_click=launch, args=(item.run, narrowed))
        found = True
        if not query and latest_only:
            break
    return found


def _score(details):
    for field, unit in (("prediction_best_score_kcal_mol", "kcal/mol"),
                        ("prediction_estimated_dg_reu", "REU"), ("prediction_iptm", "ipTM"),
                        ("shortlist_docking_score", details.get("score_units") or "")):
        if field in details:
            return f"{details[field]} {unit}"
    return "—"


def _display(row):
    d = row["details"]
    return {"Receptor": " · ".join(row["target"].split(" · ")[:2]),
            "Engine": _ENGINES.get(row["engine"], row["engine"]), "Reported score": _score(d),
            "Interface (REU)": d.get("rosetta_ligand_interface_reu", "—"),
            "Contacts": str(d.get("native_ligand_contact_residues", "—")).removesuffix(".0"),
            "H-bonds": str(d.get("native_ligand_hydrogen_bond_residues", "—")).removesuffix(".0"),
            "Assessment": row["status"], "Shortlist": d.get("shortlist_status", "—")}


def _contact_label(label):
    match = re.fullmatch(r"([a-z]+)(alpha|beta)_([a-z]{3}[0-9]+)", label)
    if match:
        family, variant, residue = match.groups()
        return family.upper() + ("α" if variant == "alpha" else "β") + " · " + residue.title()
    return label.replace("_", " ")


def _history(campaign, evidence, identity, user):
    if not evidence:
        return
    earlier = screening.earlier_interactions(campaign, evidence, identity)
    if not earlier:
        st.caption("No matching earlier interaction analyses for this compound.")
        return
    earlier.sort(key=lambda r: r["run"])
    table, flags = [], []
    for row in earlier:
        fields = row["details"]
        residue = ", ".join(rule["residue"] for rule in row["contacts"] if rule.get("residue"))
        for field, value in fields.items():
            if field.endswith("_side_chain_hydrogen_bond"):
                label = field.removesuffix("_side_chain_hydrogen_bond")
                label = (residue or row["target"]) if label == "target" else _contact_label(label)
                flags.append(f"{label} · " + {"True": "Yes", "False": "No"}.get(value, "Unknown"))
        visible = _display(row)
        table.append({"Analysis": residue or row["target"], "Original score": visible["Reported score"],
                      "Contacts": visible["Contacts"], "H-bonds": visible["H-bonds"],
                      "Hydrophobic": str(fields.get("native_ligand_hydrophobic_residues", "—")).removesuffix(".0"),
                      "Salt bridges": str(fields.get("native_ligand_salt_bridge_residues", "—")).removesuffix(".0"),
                      "PoseBusters": scope.measures(fields)["PoseBusters"], "Pharmit (%)": scope.measures(fields)["Pharmit (%)"],
                      "Interface (REU)": visible["Interface (REU)"], "Status": visible["Assessment"]})
    st.markdown("**Earlier interaction analysis**")
    if flags:
        st.text("Side-chain hydrogen bonds   ·   " + "     |     ".join(sorted(set(flags))))
    st.dataframe(table, hide_index=True, width="stretch", row_height=32)
    from .scope_interactions_ui import _load, show_report
    from .scope_interactions import saved_reports
    from .cluster import config

    if st.toggle("Inspect earlier contact maps", key="scope-previous-"+scope.digest(identity)):
        registered = screening.earlier_sources(campaign, evidence)
        saved = saved_reports(registered, screening.app_home() / "database", config.identity(), _load)
        choices = [r for r in earlier if (r["run"], r["candidate"]) in saved]
        if choices:
            item = st.selectbox("Earlier assessment", range(len(choices)), key="scope-previous-choice",
                                format_func=lambda i: choices[i]["target"] + " · " + choices[i]["run"])
            prior = choices[item]
            show_report(saved[prior["run"], prior["candidate"]], prior, prefix="prior-")
        else:
            st.caption("No detailed reports are available for the earlier poses on this workstation.")
    with st.expander("Original poses, measurements and sources"):
        st.caption("Matched by exact compound ID and SMILES. These measurements describe earlier poses.")
        for row in earlier:
            st.text(f"{row['target']}  ·  {row['run']}  ·  {row['source_count']:,} compounds in this analysis")
            for reference, pose in row["links"]:
                st.caption("Verified earlier pose reference · " + _plain(reference) + " · " + _plain(pose))
            _pose(row, user)
            st.json({"contacts": row["contacts"], "pose": row["pose"], "measurements": row["details"]},
                    expanded=False)


def _pose(row, user, *, show=False, prefix="", height=440):
    locator = row["pose"]
    if not locator or not locator.get("sha256"):
        st.caption("No original pose reference was saved.")
        return
    digest = locator.get("sha256", "")
    key = prefix + row["run"] + "-" + row["candidate"]
    if not show and not st.toggle("Show original pose in Mol*", key="screen-pose-" + key):
        return

    def remote(jid, relative):
        from .cluster.ui import _fetch_remote_artifact_bytes

        token = st.session_state.get("studio-session-token")
        if not token:
            raise PermissionError("Sign in to the cluster to request this pose")
        return _fetch_remote_artifact_bytes(jid, relative, token, "screen-fetch-" + jid + digest,
                                            "original pose", max_bytes=32 * 1024 * 1024)

    try:
        data = screening.registered_pose(user, row["run"], row["candidate"], locator)
        if data is None:
            st.caption("Local copy pending. Checking the original workstation.")
            data = screening.pose_bytes(user, locator, remote)
        if data is None:
            st.button("Check pose transfer", key="screen-retry-" + key)
            return
        name = Path(locator["artifact"]).name
        return ui.viewer(data, name, key, height=height)
    except (OSError, ValueError, sqlite3.Error):
        st.warning("The original pose is unavailable or could not be verified. No substitute is shown.")


def _sources(group, evidence):
    item = group[0][0]
    root = screening.app_home() / "database"
    waiting = [c for c, i in [*group, *evidence] if (c.owner, c.project) == (item.owner, item.project)
               and screening.pending_poses(root, c, i)]
    if waiting:
        st.warning(f"Pose files are still syncing for {len(waiting)} runs. Some structures may require their original workstation.")
    gaps = [(c, i) for c, i in group if i.get("requested", i["compounds"]) != i["compounds"]
            or any(n < i["compounds"] for n in i["coverage"].values())]
    if gaps:
        st.warning("Some inputs are missing from the recorded outputs. Check Source runs.")
    with st.expander("Source runs"):
        for campaign, facts in group:
            st.text(campaign.title + "  ·  " + campaign.run)
            st.caption(f"{facts['poses']:,} pose references · {facts['expected']:,} recorded rows · "
                       + " · ".join(f"{_ENGINES.get(k, k)} {v:,}" for k, v in facts["engines"].items()))
            st.caption("Assessment status · " + " · ".join(f"{k} {v:,}" for k, v in facts["statuses"].items()))
            for engine, n in facts["coverage"].items():
                if n < facts["compounds"]:
                    st.caption(f"{_ENGINES.get(engine, engine)} covers {n:,} of {facts['compounds']:,} compounds.")
            if facts.get("requested", facts["compounds"]) != facts["compounds"]:
                st.warning(f"Only {facts['compounds']:,} of {facts['requested']:,} input compounds appear in this output.")
        st.caption("Each row was matched to its saved candidate. Pose files are verified individually when opened.")


def _screen_data(group, evidence):
    # A session cache avoids decoding thousands of assessments on each selection.
    # Revalidate all receipts and source files even on a hit.
    item = group[0][0]
    stamps = []
    for c, facts in [*group, *screening.earlier_sources(item, evidence)]:
        with screening._open(c) as db:
            screening._check(db, c)
        stamps.append((c, c.index.stat().st_mtime_ns, facts.get("pages")))
    key = "screen-snapshot"
    cached = st.session_state.get(key)
    if not cached or stamps != cached[0]:
        cached = stamps, scope.by_compound(scope.screen_rows(group)), scope.earlier_flags(item, evidence)
        st.session_state[key] = cached
    return cached[1:]


def _library_data(database, user, filters):
    result = {}
    for row in scope.library_rows(database, user, filters):
        result.setdefault(row["cohort"], []).append(row)
    return result


def _original(database, user, group, chosen, prefix=""):
    """Resolve the exact original for either the workspace or single-pose analysis."""
    pose = None
    height = 328 if prefix else 440
    if group:
        rows = screening.comparison(group, chosen["identity"])
        row = next(r for r in rows if (r["candidate"], r["run"]) == (chosen["candidate"], chosen["run"]))
        pose = _pose(row, user, show=True, prefix=prefix, height=height)
        details, reference = row["details"], row["pose"]
        project = group[0][0].project
    else:
        details, path, receptor = scope.library_pose(database, user, chosen)
        reference = chosen["structure_id"]
        project = chosen["cohort"][1]
        if path:
            pose = ui.viewer(path.read_bytes(), path.name, prefix + chosen["candidate"], receptor, height=height)
        else:
            st.caption("No exact pose is linked to this replicate.")
    return pose, details, reference, project


def _inspect(database, user, group, chosen, workflow_schema, submit):
    viewer, controls = st.columns([3, 2], gap="medium")
    contacts = st.container()
    with viewer:
        pose, details, reference, project = _original(database, user, group, chosen)
    with controls:
        ui.analysis_panel(database, user, project, chosen, pose, workflow_schema, submit, contacts, details)
        with st.expander("Recorded metrics and provenance"):
            st.text(chosen["target"] + "  ·  " + chosen["run"] + "  ·  " + chosen["candidate"])
            st.json({"pose": reference, "measurements": details})


def render_screening(groups, evidence, user, projects, database, filters, workflow_schema, submit, toolbar=None):
    names = {p["id"]: p["name"] for p in projects}
    requested = st.session_state["data-browser-screening"]
    labels, sources = {}, {}
    for cohort, group in groups.items():
        item = group[0][0]
        project = names.get(item.project, "Project") if item.project else "Personal"
        labels[item.run] = _label(group) if _label(group).startswith(project + " · ") else project + " · " + _label(group)
        sources[item.run] = (group, cohort, None)
        if any(c.run == requested for c, _ in group):
            requested = item.run
    try:
        for cohort, rows in _library_data(database, user, filters).items():
            project = names.get(cohort[1], "Project") if cohort[1] else "Personal"
            key = "library-" + scope.digest(cohort)
            library = scope.by_compound(rows)
            unit = "compound" if len(library) == 1 else "compounds"
            labels[key] = f"{project} · {rows[0]['target']} · {len(library):,} {unit}"
            sources[key] = (None, cohort, library)
    except (OSError, ValueError, sqlite3.Error):
        st.warning("The imported docking library could not be checked.")
    if not labels:
        st.info("No indexed redocking sets or imported docking runs are available for this account and project.")
        return
    linked = None
    registered = st.session_state.get("screen-registered-link")
    if registered or st.session_state.get("screen-link"):
        from .browser_connections import linked_pose
        from .browser_screen_links import registered_pose

        try:
            match = registered_pose(sources, registered) if registered else linked_pose(sources, st.session_state["screen-link"])
        except (OSError, sqlite3.Error, ValueError, KeyError):
            match = None
        if not match:
            st.warning("The linked pose is no longer available here. Return to connections to choose another.")
            return
        requested, linked = match
        st.session_state["data-browser-screening"] = requested
        st.session_state.pop("screen-registered-link" if registered else "screen-link")
    if requested is not True and requested not in sources:
        st.warning("That set is no longer available. Return to Home to choose another.")
        return
    bar = toolbar if toolbar is not None else st
    collection, actions = bar.columns([4, 1.6], vertical_alignment="center")
    sources_panel = actions.popover("Sources", width="stretch")
    sources_panel.button("Library results", on_click=_launch, args=("small",), width="stretch")
    key = collection.selectbox("Compound collection", list(labels), format_func=labels.get,
                       index=list(labels).index(requested) if requested is not True else 0, key="screen-set",
                       label_visibility="collapsed")
    group, cohort, compounds = sources[key]
    # Compare overlapping collections only within the same ownership/project
    # boundary. Earlier measurements stay in their own lanes.
    extra = {k: v for k, v in sources.items() if k != key and v[1][:2] == cohort[:2] and bool(v[0]) == bool(group)}
    if group:
        for item, info in screening.earlier_sources(group[0][0], evidence):
            token = "prior-" + item.run
            labels[token] = "Earlier · " + (info["target"] or item.title) + " · " + item.run
            extra[token] = ([(item, info)], (item.owner, item.project, item.run), None)
    comparison = None
    if extra:
        with sources_panel:
            comparison = st.selectbox("Compare shared compounds", [None, *extra],
                                      format_func=lambda k: labels.get(k, "Current collection only"),
                                      key="scope-join-" + key)
            st.caption("Only exact matches on compound ID and SMILES within this owner and project are included.")
    flags = {}
    try:
        if group:
            with sources_panel:
                _sources(group, evidence)
            compounds, flags = _screen_data(group, evidence)
        else:
            with sources_panel.expander("Source runs"):
                for lane, entries in ui._series(compounds)[0].items():
                    st.text(f"{_ENGINES.get(lane[0], lane[0])} · {len(entries):,} poses · {lane[1]}")
        if comparison:
            from .scope_interactions import merge_collections

            other, other_cohort, more = extra[comparison]
            if other:
                more = scope.by_compound(scope.screen_rows(other))
                if comparison.startswith("prior-"):
                    for lanes in more.values():
                        for entries in lanes.values():
                            for r in entries:
                                r["target"] = "Earlier · " + r["target"]
                group = [*group, *other]
            compounds = merge_collections(compounds, more)
            cohort = (cohort, other_cohort)
            if not compounds:
                st.info("These collections have no exact compound matches. Choose another collection.")
                return
            st.caption(f"{len(compounds):,} shared compounds. Choose the two runs below.")
        if not compounds:
            st.info("No saved compounds.")
            return
        from .scope_workspace import render

        def history(identity):
            if group:
                try:
                    _history(group[0][0], evidence, identity, user)
                except (OSError, ValueError, KeyError, TypeError, sqlite3.Error):
                    st.warning("Earlier interactions could not be verified.")

        render(database, user, compounds, cohort, flags, group, workflow_schema, submit,
               original=lambda chosen, prefix: _original(database, user, group, chosen, prefix),
               inspect=lambda chosen: _inspect(database, user, group, chosen, workflow_schema, submit),
               history=history, linked=linked)
    except (ValueError, StopIteration, sqlite3.Error, OSError):
        st.warning("The selected results or files could not be verified. Return to Home to refresh.")

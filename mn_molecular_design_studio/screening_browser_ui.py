"""Small Molecule Scope drill-down for final redocking sets."""
from __future__ import annotations

from pathlib import Path
import re
import sqlite3

import streamlit as st

from . import screening_index as screening
from .browser_home_ui import _launch, _plain, _reset_explorer

_ENGINES = {"unidock_pro": "Uni-Dock Pro", "mol1": "Mol1", "alphafold3": "AlphaFold 3",
            "rosetta_ligand": "RosettaLigand"}
_PAGE = 25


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


def shortcuts(groups, query, *, latest_only=True):
    found = False
    for group in groups.values():
        item, info = group[0]
        names = [_label(group)] + [text for c, i in group for text in
            (c.run, c.title, i["target"], *i["engines"], *(_ENGINES.get(e, e) for e in i["engines"]))]
        narrowed = query if query and not any(query.casefold() in n.casefold() for n in names) else ""
        if narrowed:
            try:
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
            "Contacts": d.get("native_ligand_contact_residues", "—").removesuffix(".0"),
            "H-bonds": d.get("native_ligand_hydrogen_bond_residues", "—").removesuffix(".0"),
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
                      "Hydrophobic": fields.get("native_ligand_hydrophobic_residues", "—").removesuffix(".0"),
                      "Salt bridges": fields.get("native_ligand_salt_bridge_residues", "—").removesuffix(".0"),
                      "Interface (REU)": visible["Interface (REU)"], "Status": visible["Assessment"]})
    st.markdown("**Earlier interaction analysis**")
    if flags:
        st.text("Side-chain hydrogen bonds   ·   " + "     |     ".join(sorted(set(flags))))
    st.dataframe(table, hide_index=True, width="stretch", row_height=32)
    with st.expander("Original poses, measurements and sources"):
        st.caption("Matched by exact compound ID and SMILES. These measurements describe earlier poses.")
        for row in earlier:
            st.text(f"{row['target']}  ·  {row['run']}  ·  {row['source_count']:,} compounds in this analysis")
            for reference, pose in row["links"]:
                st.caption("Verified earlier pose reference · " + _plain(reference) + " · " + _plain(pose))
            _pose(row, user)
            st.json({"contacts": row["contacts"], "pose": row["pose"], "measurements": row["details"]},
                    expanded=False)


def _pose(row, user):
    locator = row["pose"]
    if not locator or not locator.get("sha256"):
        st.caption("No original pose reference was saved.")
        return
    digest = locator.get("sha256", "")
    key = row["run"] + "-" + row["candidate"]
    if not st.toggle("Show original pose in Mol*", key="screen-pose-" + key):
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
            st.button("Check pose transfer")
            return
        from .docking_results import pose_visualizations
        from .engine.workflow_engine.app.components.molstar_viewer import molstar_custom_component

        name = Path(locator["artifact"]).name
        structures = pose_visualizations(data.decode("utf-8"), name)
        molstar_custom_component(structures, key="screen-structure-" + key, height=440,
                                 show_controls=False, show_structure_tools=False)
        st.caption("Verified original file · " + _plain(name) +
                   (" · Ligand coordinates only" if name.endswith(".pdbqt") else ""))
    except (OSError, ValueError, sqlite3.Error):
        st.warning("The original pose is unavailable or could not be verified. No substitute is shown.")


def _choose_compound(item):
    search, choice, nav = st.columns([3, 3, 3], vertical_alignment="bottom")
    query = search.text_input("Find a compound", placeholder="ID, name or SMILES fragment",
                          key="screen-query", icon=":material/search:").strip()
    if st.session_state.get("screen-filter") != (item.signature, query):
        st.session_state.update({"screen-filter": (item.signature, query), "screen-page": 0})
    page = st.session_state["screen-page"]
    count, pairs = screening.compounds(item, query, offset=page * _PAGE, limit=_PAGE)
    if not pairs:
        st.info("No matching compounds in this set. Try a shorter ID or another set.")
        return None
    selected = choice.selectbox("Compare a compound", range(len(pairs)), format_func=lambda i: pairs[i][0],
                                key=f"screen-compound-{item.run}-{page}-{query}")
    with nav.container(horizontal=True, vertical_alignment="center", gap="small"):
        st.button("Previous", disabled=page == 0, on_click=st.session_state.update, args=({"screen-page": page-1},))
        st.caption(f"{page*_PAGE+1}–{page*_PAGE+len(pairs)} of {count:,}")
        st.button("Next", disabled=(page+1)*_PAGE >= count, on_click=st.session_state.update,
                  args=({"screen-page": page+1},))
    return pairs[selected]


def render_screening(groups, evidence, user, projects):
    title, switch = st.columns([3, 1], vertical_alignment="center")
    title.subheader("Small Molecule Scope")
    switch.button("Library results", on_click=_launch, args=("small",), width="stretch")
    if not groups:
        st.info("No indexed redocking sets are available for this account and project.")
        return
    options = {group[0][0].run: group for group in groups.values()}
    names = {p["id"]: p["name"] for p in projects}
    requested = st.session_state["data-browser-screening"]
    if requested is not True:
        requested = next((key for key, group in options.items() if any(item.run == requested for item, _ in group)), None)
    if requested is not True and requested not in options:
        st.warning("That set is no longer available. Return to Home to choose another.")
        return

    def label(run):
        group = options[run]
        project = group[0][0].project
        name = names.get(project, "Project") if project else "Personal"
        return _label(group) if _label(group).startswith(name + " · ") else name + " · " + _label(group)

    run = st.selectbox("Redocked compound set", options.keys(), format_func=label,
                       index=list(options).index(requested) if requested is not True else 0, key="screen-set")
    group = options[run]
    item, info = group[0]
    total = sum(i["expected"] for _, i in group)
    measured = sum(i["measured"] for _, i in group)
    engines = {engine for _, i in group for engine in i["engines"]}
    st.markdown(f"**{info['compounds']:,} compounds**  ·  {len(group)} runs  ·  {len(engines)} engines  ·  "
                f"{total:,} rows  ·  {measured:,} measured  ·  {total-measured:,} without a measured assessment")
    root = screening.app_home() / "database"
    waiting = [c for c, i in [*group, *evidence] if (c.owner, c.project) == (item.owner, item.project)
               and screening.pending_poses(root, c, i)]
    if waiting:
        st.warning(f"Pose files are still syncing for {len(waiting)} runs. Some structures may require their original workstation.")
    gaps = [(c, i) for c, i in group if i.get("requested", i["compounds"]) != i["compounds"]
            or any(n < i["compounds"] for n in i["coverage"].values())]
    if gaps:
        st.warning("Some inputs are missing from the recorded outputs. Check Source runs and completeness.")
    with st.expander("Source runs and completeness"):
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
    try:
        identity = _choose_compound(item)
        if not identity:
            return
        rows = screening.comparison(group, identity)
    except (ValueError, sqlite3.Error, OSError):
        st.warning("The saved results changed or became unavailable. Return to Home to refresh.")
        return
    try:
        _history(item, evidence, identity, user)
    except (OSError, ValueError, KeyError, TypeError, sqlite3.Error):
        st.warning("Earlier interactions could not be verified.")
    st.markdown("**Redocking results**")
    display = [_display(row) for row in rows]
    st.dataframe(display, hide_index=True, width="stretch", row_height=32)
    st.caption("Scores are specific to each engine. Contacts and H-bonds count residues. "
               "Measured means the assessment ran, independent of shortlist eligibility.")
    chosen = st.selectbox("Inspect a pose", range(len(rows)),
                          format_func=lambda i: f"{display[i]['Receptor']} · {display[i]['Engine']} · {rows[i]['run']}")
    row = rows[chosen]
    _pose(row, user)
    with st.expander("Recorded metrics and provenance"):
        st.text(identity[0] + "  ·  " + identity[1])
        st.text(row["target"] + "  ·  " + row["run"] + "  ·  " + row["candidate"])
        st.json({"pose": row["pose"], "measurements": row["details"]})

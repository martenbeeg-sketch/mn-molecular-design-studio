"""Edit an interaction reference inside the ordinary pipeline step dialog."""
import streamlit as st

from . import interaction_profile as profiles


def render(values, owner_id, project_id, key):
    from .auth import accessible_project_ids, development_user, list_users
    from .job_catalog import search_jobs

    user = next((u for u in list_users() if u["id"] == owner_id and not u["disabled"]), None)
    if not user and owner_id == development_user()["id"]:
        user = development_user()
    if not user or not project_id:
        st.info("Choose the project that will use this reference.")
        return False

    st.caption("Use one measured protein–ligand pose as the reference for every connected comparison.")
    query = st.text_input("Find a native interaction analysis", key=key + "-search",
                          placeholder="Search by name or run ID")
    jobs = search_jobs(query=query, task_group="analysis", tools=[profiles.TOOL],
                       statuses=["completed", "succeeded"], limit=100, include_hidden=True,
                       access_owner_id=user["id"], accessible_project_ids=accessible_project_ids(user),
                       access_admin=user.get("role") == "admin")
    labels = {j["run_id"]: f"{j.get('campaign_name') or j.get('name') or 'Native interactions'} · {j['run_id']}"
              for j in jobs["items"] if not j.get("project_id") or j["project_id"] == project_id}
    current = values.get("analysis_run")
    if current and not query:
        labels.setdefault(current, current)
    if not labels:
        st.info("No matching results. Run Native Ligand Interactions on the reference complex first.")
        return False
    options = list(labels)
    selected = st.selectbox("Reference analysis", options, format_func=labels.get,
                            index=options.index(current) if current in options else None,
                            placeholder="Select a saved result", key=key + "-analysis")
    if not selected:
        return False
    try:
        _, items, _ = profiles.saved_items(selected, user, project_id)
        if not items:
            st.warning("No completed ligand poses in this analysis.")
            return False
        previous = values.get("analysis_item") if current == selected else None
        index = list(items).index(previous) if previous in items else (0 if len(items) == 1 else None)

        def label(item_id):
            item = items[item_id]
            ligand = item.get("ligand_selection") or {}
            return " · ".join(str(x) for x in (item.get("candidate_id"), ligand.get("ccd"),
                                               ligand.get("residue_key"), item_id) if x)

        pose = st.selectbox("Reference pose", list(items), index=index, format_func=label,
                            placeholder="Choose one pose", key=key + "-pose-" + selected)
        if not pose:
            return False
        receipt = profiles.reference({"analysis_run": selected, "analysis_item": pose}, user, project_id)
    except (OSError, PermissionError, KeyError, ValueError, TypeError) as exc:
        st.warning(str(exc) if isinstance(exc, ValueError) else
                   "This pose is unavailable here. Choose an accessible analysis with its saved contact files.")
        return False
    p = receipt["profile"]
    bonds = [r for r, _, kind in p["interactions"] if kind == "hydrogen_bond"]
    st.markdown(f"**Contact residues · {len(p['contacts'])}** | Typed interactions · {len(p['interactions'])} | "
                f"Hydrogen bonds · {len(bonds)}")
    if bonds:
        st.caption("Hydrogen bonds at " + ", ".join(bonds))
    st.caption("Match using verified author numbering." if p["numbering"] == "author" else
               "This analysis has no author map. Comparisons require the same verified receptor and residue numbering.")
    with st.expander("Inspect reference contacts"):
        st.table([{"Residue": r, "Region": "Side chain" if part == "SC" else "Backbone",
                   "Interaction": kind.replace("_", " ")} for r, part, kind in p["interactions"]])
        st.caption("All contact residues · " + ", ".join(p["contacts"]))
    if previous == pose and values.get("profile_digest") and values["profile_digest"] != receipt["digest"]:
        if not st.checkbox("Replace the previous reference with this changed analysis", key=key + "-confirm-" + receipt["digest"]):
            return False
    values.update(analysis_run=selected, analysis_item=pose, profile_digest=receipt["digest"])
    return True


def explain():
    st.markdown("**Each pose keeps three separate measurements**")
    st.write("Contact coverage counts the fraction of reference residues contacted. "
             "Interaction similarity counts shared interactions divided by all distinct interactions in either pose. "
             "Hydrogen-bond recovery counts the fraction of reference hydrogen bonds reproduced.")
    st.caption("Matches use the residue, backbone or side chain, and interaction type. "
               "A reference without hydrogen bonds has no recovery fraction. "
               "Pharmit feature matching is independent. Choose thresholds and ranking in the next filter.")

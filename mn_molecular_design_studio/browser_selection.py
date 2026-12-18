"""Keep checked results and the inspected result independent of table positions."""


def binder_candidate(index, entry):
    """Cheap metadata gate. Preflight still verifies the exact coordinates and chain roles."""
    outcome = entry.get("outcome") or {}
    result = entry.get("result") or {}
    if outcome.get("outcome_kind") != "Design":
        return False
    structures = set(result.get("structure_ids") or ())
    if entry.get("structure_id"):
        if entry["structure_id"] not in structures:
            return False
    elif len(structures) != 1:
        return False
    molecule = index["molecules"].get(result.get("molecule_id"), {})
    proteins = [row for row in molecule.get("components", ()) if row.get("type") == "protein"]
    return bool(proteins and (len(proteins) > 1 or outcome.get("target_id")
                or result.get("target_chains") or any(p.get("role") == "binder" for p in proteins)))


def model_ids(result):
    models = list(result.get("structure_ids") or ())
    if result.get("receipt", {}).get("representation_role") == "refolded_validation" and result.get("source_structure_id"):
        models.append(result["source_structure_id"])
    return models


def model_result(original, identifier):
    if identifier in original["structure_ids"]:
        return original
    # A generated comparison structure must never inherit the refold's evaluation.
    return {**original, "structure_ids": [identifier], "evaluation_id": "", "observation_id": "", "evaluation": {},
            "metrics": {}, "source_structure_id": "", "source_structure_digest": "",
            "structure_digest": original.get("source_structure_digest") or "",
            "receipt": {**original.get("receipt", {}), "representation_role": "generated_design"}}


def identity(entry):
    """Distinguish a replacement evaluation or a changed set of representations."""
    result = entry.get("result") or {}
    return (entry["id"], result.get("group_id"), result.get("molecule_id"), result.get("id"),
            result.get("evaluation_id"), result.get("observation_id"), entry.get("structure_id"),
            result.get("structure_digest"), result.get("source_structure_digest"), tuple(sorted(model_ids(result))))


def reconcile(state, context, visible, inventory):
    """Validate retained references against the authorized, *unfiltered* listing."""
    if not state or state.get("context") != context or "identities" not in state:
        state = {"context": context, "selected": [], "inspected": "", "versions": {}, "identities": {}}
    retained = set(state["selected"]) | set(state["versions"]) | {state["inspected"]}
    current = {row["id"]: identity(row) for row in inventory if row["id"] in retained}
    valid = {key for key, value in current.items() if state["identities"].get(key) == value}
    removed = len(state["selected"]) - len(valid.intersection(state["selected"]))
    state["selected"] = [key for key in state["selected"] if key in valid]
    state["versions"] = {key: value for key, value in state["versions"].items()
                         if key in valid and value in current[key][-1]}
    if state["inspected"] not in valid:
        if state["inspected"] in current:
            state["needs_choice"] = True
        state["inspected"] = ""
    if removed:
        state["table_revision"] = state.get("table_revision", 0) + 1
    state["identities"] = {key: current[key] for key in valid}
    state["identities"].update((entry["id"], identity(entry)) for entry in visible)
    if not state["inspected"] and visible and not state.get("needs_choice"):
        state["inspected"] = visible[0]["id"]
    state["focused"] = ""
    if visible and not state.get("needs_choice"):
        state["focused"] = (state["inspected"] if any(e["id"] == state["inspected"] for e in visible)
                            else visible[0]["id"])
    return state, removed


def set_page_checks(state, visible, checked):
    """A table event only describes the visible page."""
    page = {entry["id"] for entry in visible}
    selected = dict.fromkeys(state["selected"])
    for key in page.difference(checked):
        selected.pop(key, None)
    selected.update(dict.fromkeys(checked))
    state["selected"] = list(selected)


def exact_model(state, entry):
    version = state["versions"].get(entry["id"])
    if version and not entry.get("structure_id") and version in model_ids(entry["result"]):
        return {**entry, "structure_id": version, "result": model_result(entry["result"], version)}
    return entry


# Only navigation controls and exact IDs belong in history. Never cache result payloads,
# authorization decisions, preflight dialogs or action/button state.
_VIEW_KEYS = {
    "data-browser-entry-v2", "data-browser-scope", "data-browser-folder", "data-browser-scope-path",
    "data-browser-expanded", "data-browser-layout", "data-browser-pin-folders", "data-browser-rows-shown",
    "data-browser-folder-query", "data-browser-listing", "data-browser-result-query",
    "data-browser-result-query-context", "data-browser-type", "data-browser-coordinates",
    "data-browser-page-selection", "md-browser-snapshot-choice", "data-browser-detail-tabs",
}


def save_view(session, scope, folder, page_key, measurement_key, md_id):
    keys = _VIEW_KEYS | {"data-browser-activity-" + scope, "data-browser-construct-" + folder, page_key}
    if md_id:
        prefix = "md-browser-" + md_id + "-"
        keys.update(key for key in session if key.startswith(prefix) and key[len(prefix):].startswith(
            ("replica-", "production-", "view", "overview-report", "endpoint-", "analysis-")))
    if measurement_key:
        keys.update(key for key in session if key.startswith(measurement_key))
    session["data-browser-current-view"] = {key: session[key] for key in keys if key in session}


def push_view(session):
    view = session.pop("data-browser-current-view", None)
    if view:
        session["data-browser-back-stack"] = [*session.get("data-browser-back-stack", [])[-9:], view]


def restore_view(session):
    stack = session.get("data-browser-back-stack", [])
    if stack:
        view = stack.pop()
        session.pop("data-browser-current-view", None)
        session.pop("binderscope-browser-preflight", None)
        session.pop("data-browser-selection-dialog", None)
        session.update(view)

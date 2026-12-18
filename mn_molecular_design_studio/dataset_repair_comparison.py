"""Compare the exact submitted trim with a verified Studio preparation output."""
from __future__ import annotations

from collections import defaultdict
import json

import streamlit as st

from mn_molecular_design_studio.dataset_health_ui import health_report
from mn_molecular_design_studio.dataset_trim_ui import read_selection
from mn_molecular_design_studio.preparation_history import sha256

OUTPUTS = {"prepared_complex.pdb": "Prepared complex", "review_complex.pdb": "Complex for review only",
           "prepared_target.pdb": "Prepared protein"}
COLORS = {"added": "gap", "replaced": "modified", "atoms": "incomplete", "removed": "excluded"}
LEGEND = {"added": ":orange-background[New residues]", "replaced": ":violet-background[Replacements]",
          "atoms": ":red-background[Atom changes]", "removed": ":gray-background[Removed residues]"}


def _atom_index(data, sites):
    """Match polymer atoms by author site, keeping alternate positions distinct."""
    atoms = defaultdict(dict)
    for line in data.decode("utf-8", errors="replace").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54 or line[76:78].strip() in {"H", "D"}:
            continue
        site = (line[21].strip() or "_", int(line[22:26]), line[26].strip())
        if sites.get(site) == line[17:20].strip():
            alt = line[16].strip()
            name = line[12:16].strip() + (f" ({alt})" if alt else "")
            atoms[site][name] = (int(line[6:11]), line[30:54])
    return atoms


def _label(site):
    return f"{site[1]}{site[2]}"


def _changes(before, after, left, right):
    rows = []
    for site in sorted(before.keys() | after.keys()):
        old, new = before.get(site), after.get(site)
        if not old or not new:
            kind = "added" if new else "removed"
            last = rows[-1]["sites"][-1] if rows and rows[-1]["kind"] == kind else None
            if last and last[0] == site[0] and 0 <= site[1] - last[1] <= 1:
                rows[-1]["sites"].append(site)
                continue
            detail = "New coordinates" if new else "Removed"
        elif old != new:
            kind, detail = "replaced", f"{old} → {new}"
        else:
            a, b = left[site], right[site]
            added, removed = b.keys() - a.keys(), a.keys() - b.keys()
            moved = [key for key in a.keys() & b.keys() if a[key][1] != b[key][1]]
            edits = [label + " " + ", ".join(sorted(names)) for label, names in (
                ("added", added), ("removed", removed), ("moved", moved)) if names]
            if not edits:
                continue
            kind, detail = "atoms", f"{old} · " + " · ".join(edits)
        rows.append({"kind": kind, "sites": [site], "detail": detail})
    for row in rows:
        first, last = row["sites"][0], row["sites"][-1]
        span = _label(first) if first == last else f"{_label(first)}–{_label(last)}"
        row["label"] = f"{first[0]} · {span} · {row['detail']}"
    return rows


@st.cache_data(scope="session", max_entries=4, show_spinner=False)
def _compare(before, after):
    reports = [health_report(data, "structure.pdb") for data in (before, after)]
    atoms = [_atom_index(data, report["sites"]) for data, report in zip((before, after), reports)]
    rows = _changes(reports[0]["sites"], reports[1]["sites"], *atoms)
    return reports, atoms, rows


def _points(sites, row):
    present = [site for site in row["sites"] if site in sites]
    if present:
        return present
    # A missing segment cannot be selected in the input. Focus its actual flanks.
    first, last = row["sites"][0], row["sites"][-1]
    chain = sorted(site for site in sites if site[0] == first[0])
    return [s for s in chain if s < first][-1:] + [s for s in chain if s > last][:1]


def _panel(data, report, atoms, rows, chosen, sticks, key):
    from mn_molecular_design_studio.dataset_preparation_ui import _viewer_coordinates
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import (
        StructureVisualization, molstar_custom_component,
    )

    sites = report["sites"]
    marks = [(*site, sites[site], COLORS[row["kind"]]) for row in ([chosen] if chosen else rows)
             for site in _points(sites, row)]
    focus = [serial for site in _points(sites, chosen) for serial, _ in atoms[site].values()] if chosen else []
    camera = {"atoms": focus, "direction": [0, 0, -1], "up": [0, 1, 0]} if focus else None
    structure = StructureVisualization(pdb=_viewer_coordinates(data, report), representation_type="cartoon",
        interaction_focus=camera, pocket_atoms=focus if sticks and focus else None)
    molstar_custom_component([structure], key=key, height=440, show_controls=True, show_structure_tools=False,
                             pick_residue=True, preparation_marks=marks, component_names=report["components"])
    if chosen and chosen["sites"][0] not in sites:
        st.caption("No coordinates for this region here. Available flanking residues are marked.")


def _change_index(sites, rows, point):
    # A flanking residue may itself have a repair. Prefer that direct match.
    for index, row in enumerate(rows, 1):
        if point in row["sites"]:
            return index
    for index, row in enumerate(rows, 1):
        if row["kind"] in {"added", "removed"} and point in _points(sites, row):
            return index
    return None


def _picked_change(key, reports, rows):
    detail = bool(st.session_state.get(key + "-change"))
    for index, report in enumerate(reports):
        event = st.session_state.get(f"{key}-panel-{index}-{detail}")
        latest = f"{key}-last-{index}"
        if not event or event == st.session_state.get(latest):
            continue
        st.session_state[latest] = event
        picked = read_selection(event, report["sites"])
        if picked and (change := _change_index(report["sites"], rows, picked[0])):
            st.session_state[key + "-change"] = change


def _read_pair(source, output, payload, output_name):
    from mn_molecular_design_studio.dataset_preparation_ui import MAX_INLINE_COORDINATE_BYTES

    data = []
    for path, digest in ((source, payload.get("source_sha256")),
                         (output, (payload.get("output_sha256") or {}).get(output_name))):
        with path.open("rb") as stream:
            content = stream.read(MAX_INLINE_COORDINATE_BYTES + 1)
        if len(content) > MAX_INLINE_COORDINATE_BYTES:
            raise ValueError("A structure exceeds the inline preview size limit.")
        if not digest or sha256(content) != digest:
            raise ValueError("The coordinates could not be verified against the preparation report.")
        data.append(content)
    return data


def render_comparison(source, output, payload, key, *, output_name=None, version_labels=None):
    output_name = output_name or output.name
    try:
        pair = _read_pair(source, output, payload, output_name)
        reports, atoms, rows = _compare(*pair)
    except (OSError, ValueError, StopIteration, KeyError) as exc:
        st.warning(f"Comparison unavailable. {exc}")
        return
    key += "-" + sha256(pair[1])
    title = "**Preparation comparison**" if version_labels else "**Before and after repair**"
    refinement = ((payload.get("protein_repair") or {}).get("pdbfixer") or {}).get("refinement") or {}
    if "ligand_sites" in refinement:
        sites = [f"{s['name']} {s['chain']}{s['residue_number']}{s.get('insertion_code', '')}"
                 for s in refinement["ligand_sites"]]
        title += "  ·  OpenMM with " + ("fixed poses " + ", ".join(sites) if sites else "protein only")
    st.markdown(title)
    chosen, sticks = None, False
    if rows:
        _picked_change(key, reports, rows)
        labels = [f"All changes ({len(rows)})", *(row["label"] for row in rows)]
        options, display = st.columns([3, 2], vertical_alignment="bottom")
        index = options.selectbox("Inspect a change", range(len(labels)), format_func=labels.__getitem__,
                                  key=key + "-change", help="Select here or click a changed residue in either viewer.")
        chosen = rows[index - 1] if index else None
        sticks = display.checkbox("Show atoms at this site", disabled=not chosen, key=key + "-atoms")
        kinds = {row["kind"] for row in ([chosen] if chosen else rows)}
        st.markdown("  ·  ".join(legend for kind, legend in LEGEND.items() if kind in kinds))
    else:
        st.caption("No polymer residue or heavy-atom changes detected.")
    titles = version_labels or ("Before · job input", "After · " + OUTPUTS[output_name])
    for i, (column, title) in enumerate(zip(st.columns(2), titles)):
        with column:
            count = len(reports[i]["findings"].get("components", []))
            other = f"{count} other component" + ("" if count == 1 else "s")
            st.markdown(f"**{title}**  \n{len(reports[i]['sites'])} polymer residues · {other}")
            _panel(pair[i], reports[i], atoms[i], rows, chosen, sticks, f"{key}-panel-{i}-{bool(chosen)}")
    if any(row["kind"] == "added" for row in rows):
        st.caption("New residue coordinates are predictions. The input shows the observed edges of each gap.")


def _saved_pair(user, context):
    """Use only the original local job that the current viewer may still access."""
    from mn_molecular_design_studio import auth, job_catalog
    from mn_molecular_design_studio.runtime import runs_root

    run_id = context["preparation_run_id"]
    job = job_catalog.get_job_access_record("ligand-preparation", run_id)
    if not job or job["hidden"] or not auth.can_access_job(user, job):
        return None
    root = runs_root().resolve()
    run = (root / job["run_relative_path"]).resolve()
    if not run.is_relative_to(root) or run.name != run_id or run.parent != root / "ligand-preparation":
        return None
    history = context.get("preparation_history") or {}
    record = next((item for item in reversed(history.get("artifacts", []))
                   if item.get("run_id") == run_id and item.get("path") in OUTPUTS), None)
    if not record or history.get("structure_sha256") != record.get("sha256"):
        return None
    source = run / "artifacts/input/source_complex.pdb"
    report = run / "artifacts/prepared/repair_report.json"
    if not all(path.resolve().is_relative_to(run) for path in (source, report)):
        return None
    raw = report.read_bytes()
    if sha256(raw) != record.get("report_sha256"):
        return None
    payload = json.loads(raw)
    if (payload.get("output_sha256") or {}).get(record["path"]) != record.get("sha256"):
        return None
    return source, payload, record["path"]


@st.dialog("Repair comparison", width="large")
def show_saved_comparison(view, user, selected):
    try:
        saved = view.structure_file(user, selected["id"])
        pair = _saved_pair(user, selected["context"])
        if pair:
            source, payload, name = pair
            render_comparison(source, saved, payload, "dataset-pair-" + selected["id"], output_name=name)
            return
    except (OSError, ValueError, KeyError):
        pass
    st.info("The original preparation job and matching coordinates must be accessible on this workstation.")

"""Search and compare portable pipeline templates before creating a draft."""
from __future__ import annotations

from base64 import b64encode
from collections import defaultdict
from graphlib import TopologicalSorter
from html import escape

import streamlit as st

from . import pipeline_graph as graphs, workspace_controls as controls
from .pipeline_templates import catalog


# Offer a mix of starting points on first visit. Search and categories always
# use the full catalog, including less frequently used and lab-defined recipes.
_FEATURED = (
    "compare_docking_cofolding", "protein_design", "sequence_compound_pairs", "cluster_structures",
    "unidock_active_learning", "md_analysis", "check_saved_poses", "compare_sequence_folds",
)


# Highlight complete, wired drafts. The step picker below is also available
# for users who already have outputs from earlier stages.
SCREENING_WORKFLOWS = {
    "hybrid_library_screen": ("Library preparation and screening", "Compound files → fingerprints → centroids → Hybrid screen"),
    "hit_selection": ("Hit selection and interaction analysis", "Docking scores → pose assessment → contact and geometry filters"),
    "target_panel": ("Multi-target and multi-engine comparison", "One compound set → parallel engines → comparison by compound"),
    "rank_screening_hits": ("Compound selection for MD", "Saved measurements → rank and limit → shortlist for review"),
    "library_to_md": ("Complete library-to-MD workflow", "Library → screening → comparison → one selected complex → OpenMM → trajectory analysis"),
}

# Keep every stage tied to the same permission-filtered template records.
SCREENING_STAGES = (
    ("Prepare the library", ("prepare_compounds",)),
    ("Reduce the library", ("reduce_compounds",)),
    ("Screen compounds", ("unidock_active_learning", "hybrid_library_screen", "dock_compounds")),
    ("Select hits by score", ("select_docking_hits", "hit_selection", "diverse_poses")),
    ("Assess docking poses", ("assess_selected_poses", "check_saved_poses")),
    ("Filter interactions", ("filter_pose_measurements", "reference_hits")),
    ("Screen additional targets", ("screen_additional_target", "screen_shortlist", "hybrid_counter_screen")),
    ("Redock selected compounds", ("four_engine_redocking", "redock_shortlist", "compare_docking", "compare_docking_cofolding")),
    ("Compare target and engine results", ("target_panel", "saved_target_panel", "paired_pose_shortlist",
                                           "saved_screen_to_shortlist", "reference_screen_to_shortlist")),
    ("Choose a shortlist", ("rank_screening_hits", "docked_pose_shortlist")),
    ("Prepare complexes for MD", ("prepare_md_complex",)),
    ("Run simulations", ("md_simulation", "gromacs_simulation")),
    ("Evaluate trajectories", ("md_analysis", "opengbsa_analysis", "md_segment_review")),
)


def _stage_cards(entries, cards, base):
    eligible = {entry.key: entry for entry in entries}
    primary = [eligible[k] for k in SCREENING_WORKFLOWS if k in eligible and eligible[k].origin == "Studio"]
    stages = {f"{i} · {title}": [eligible[k] for k in keys if k in eligible]
              for i, (title, keys) in enumerate(SCREENING_STAGES, 1) if any(k in eligible for k in keys)}
    if not stages and not primary:
        return cards
    left, right = st.columns([1, 1.4], vertical_alignment="bottom")
    choices = (["Main workflows"] if primary else []) + ["All workflows", *stages]
    choice = left.selectbox("Start at a stage", choices, key=base + "-stage")
    right.caption("Open a connected canvas to edit its nodes. Choose a stage to resume earlier work.")
    if choice == "Main workflows":
        return primary
    return stages.get(choice, cards)


def _workflow_cards(cards, base):
    for i, item in enumerate(cards):
        if i % 2 == 0:
            row = st.columns(1 if i == len(cards) - 1 else 2)
        name, summary = SCREENING_WORKFLOWS[item.key]
        with row[i % 2], st.container(border=True, gap="xsmall"):
            st.markdown(f"**{name}**")
            st.caption(summary)
            show_diagram(item.graph)
            if item.key == "library_to_md":
                st.caption("Includes one simulation if a reference pose passes. Check the ranking and MD settings before Run.")
            with st.container(horizontal=True, vertical_alignment="center"):
                if st.button("Open canvas", icon=":material/account_tree:", key=base + "-use-" + item.key):
                    return "canvas", item
                st.caption(f"{len(item.graph['nodes'])} nodes · {len(item.graph['edges'])} connections")


def _configure_panel(cards, base, preset):
    from . import screening_panel as panel, screening_recipes as recipes, screening_stages as stages
    from .pipeline_templates import Template, available

    offered = {item.key for item in cards if item.origin == "Studio"}
    starts = [start for start in recipes.PANEL_STARTS
              if ("saved_target_panel" if start == stages.EVIDENCE else "target_panel") in offered
              and (preset is None or available(recipes.target_panel(start=start), preset))]
    if not starts:
        return
    at_comparison = str(st.session_state.get(base + "-stage", "")).startswith("9 ·")
    with st.expander("Configure target comparison", expanded=at_comparison):
        source, count = st.columns([2, 1])
        start = source.selectbox("Start from", starts, key=base + "-panel-source")
        number = count.number_input("Targets", min_value=2, max_value=10, value=3, key=base + "-panel-count")
        saved = start == stages.EVIDENCE
        st.caption({
            recipes.COMPOUNDS: "One compound set feeds every target. Choose each receptor and reference ligand on the canvas.",
            stages.SHORTLIST: "Reuse only the passing compounds saved by an earlier pipeline. No new filtering.",
            stages.EVIDENCE: "Choose one saved pose collection per target on the canvas. No new docking or cofolding jobs.",
            stages.MEASUREMENTS: "Filter saved measurements, then run the chosen engines on the selected compounds.",
            stages.SCORES: "Set a score cutoff, assess the hits and filter them before comparing targets.",
            recipes.LIBRARY: "Prepare and screen the library with Uni-Dock Pro Hybrid, then assess and filter the hits.",
        }[start])
        targets = []
        for i in range(1, number + 1):
            key = f"{base}-panel-{i}"
            columns = st.columns([1, 1.4] if saved else [1, 1.55, 1.3])
            name = columns[0].text_input("Reference target" if i == 1 else f"Target {i}",
                                         f"Target {i}", max_chars=40, key=key + "-name").strip()
            engines = [] if saved else columns[1].multiselect(
                f"Engines · {i}", list(recipes.ENGINES), default=list(recipes.ENGINES)[:2],
                format_func=recipes.ENGINES.get, key=key + "-engines")
            criterion = columns[-1].selectbox(f"Criterion · {i}", panel.CRITERIA, key=key + "-criterion")
            targets.append((name, engines, criterion))
        st.caption("Report poses needs a usable pose. Agreement compares engines within one target. "
                   "Missing evidence goes to review. The first target supplies the representative structure.")
        if any(c in panel.CONTACTS for _, _, c in targets):
            st.caption("Use the same site across engines for each target. Require accepts one observed contact. "
                       "Avoid needs a measured absence from every engine.")
        try:
            graph = recipes.target_panel(targets, start=start)
        except ValueError as exc:
            st.warning(str(exc))
            return
        if available(graph, preset) and st.button("Open comparison canvas", type="primary", key=base + "-panel-use"):
            return Template("saved_target_panel" if saved else "target_panel", graph["name"], "", graph, "Studio")


def diagram(graph):
    """Lay out the real wires by dependency depth, independent of canvas pan and zoom."""
    nodes = {n["id"]: n["data"] for n in graph["nodes"]}
    parents = {key: set() for key in nodes}
    for wire in graph["edges"]:
        if not wire.get("loop_back"):
            parents[wire["target"]].add(wire["source"])
    layers, depth = defaultdict(list), {}
    for key in TopologicalSorter(parents).static_order():
        depth[key] = max((depth[p] + 1 for p in parents[key]), default=0)
        layers[depth[key]].append(key)

    width, height = 360, 82
    step = (width - 12) / len(layers)
    points = {}
    for i, layer in layers.items():
        for j, key in enumerate(layer):
            points[key] = (6 + step * (i + .5), 12 + 54 * (j + .5) / len(layer))

    title = escape(" · ".join(data["label"] for data in nodes.values()), quote=True)
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{title}" '
             'style="width:100%;max-height:90px;display:block" xmlns="http://www.w3.org/2000/svg">',
             '<rect width="360" height="82" rx="9" fill="#ecf2ef"/>']
    for wire in graph["edges"]:
        x, y = points[wire["source"]]
        u, v = points[wire["target"]]
        if wire.get("loop_back"):
            path = f"M{x} {y} V76 H{u} V{v}"
            style = 'stroke="#c58d42" stroke-dasharray="3 3"'
        else:
            mid = (x + u) / 2
            path = f"M{x} {y} C{mid} {y} {mid} {v} {u} {v}"
            style = 'stroke="#8aa59b"'
        parts.append(f'<path d="{path}" fill="none" {style} stroke-width="1.6"/>')
    max_rows = max(map(len, layers.values()))
    simple = len(nodes) <= 5 and max_rows == 1
    branched = 1 < max_rows <= 3 and len(layers) <= 4
    for key, (x, y) in points.items():
        data = nodes[key]
        output = data["kind"] in {"results", "active_results"}
        color = "#99702d" if output else "#29725d" if not parents[key] else "#6264aa"
        label = data["label"].split(" · ")[0]
        if simple or branched:
            label = "Results" if output else {
                "target": "Target", "tile_complex_prepare": "Preparation",
                "docked_pose_source": (data.get("params") or {}).get("pose_input", "Docked poses"),
                "docked_pose_assess": "Assessment",
                "docked_pose_rank": "MD shortlist",
                "compound_set_input": "Compounds", "structure_set_input": "Structures",
                "sequence_set_input": "Partners" if label == "Partner sequences" else "Sequences",
                "cofold_input": "Molecular inputs", "molecule_source": "Proteins",
            }.get(data["kind"], label)
            limit = int((step - 5) / 5.1)
            short = label if len(label) <= limit else label[:limit - 1] + "…"
            if branched:
                # Put the method name on the node itself to avoid crossing
                # labels and wires when several methods run side by side.
                w = step - 6
                parts.append(f'<g><title>{escape(data["label"])}</title>'
                             f'<rect x="{x-w/2}" y="{y-8}" width="{w}" height="16" rx="4" fill="{color}"/>'
                             f'<text x="{x}" y="{y+3.4}" font-family="sans-serif" font-size="9.5" '
                             f'fill="white" text-anchor="middle">{escape(short)}</text></g>')
                continue
            parts.append(f'<text x="{x}" y="67" font-family="sans-serif" font-size="10" fill="#213f37" '
                         f'text-anchor="middle">{escape(short)}</text>')
        r = 9 if simple else min(7, step * .27, 21 / len(layers[depth[key]]))
        parts.append(f'<g><title>{escape(data["label"])}</title>'
                     f'<rect x="{x-r}" y="{y-r}" width="{2*r}" height="{2*r}" rx="{r if not parents[key] else r*.42}" '
                     f'fill="{color}"/><circle cx="{x}" cy="{y}" r="{r*.32}" fill="white"/></g>')
    return "".join(parts) + "</svg>"


def show_diagram(graph):
    # Streamlit sanitizes inline SVG. A self-contained image also avoids a
    # media-server round trip for every card on each filter change.
    encoded = b64encode(diagram(graph).encode()).decode("ascii")
    labels = escape(" · ".join(node["data"]["label"] for node in graph["nodes"]), quote=True)
    st.html(f'<img src="data:image/svg+xml;base64,{encoded}" alt="{labels}" '
            'style="width:100%;height:90px;display:block;object-fit:contain;background:#ecf2ef;border-radius:9px"/>')


def _cards(entries, query, topic, recent):
    matches = [item for item in entries if item.matches(query, topic)]
    # Only one design card by default. Searching for a method previews that
    # method instead of the family's default. Every route is still selectable.
    grouped = [item for item in matches if item.group]
    chosen = next((item for item in grouped if item.key == recent), None)
    if grouped:
        chosen = chosen or grouped[0]
    cards = [item for item in matches if not item.group or item == chosen]
    priority = {key: i for i, key in enumerate(_FEATURED)}
    cards.sort(key=lambda item: (item.key != recent, item.origin == "Studio",
                                 priority.get(item.key, len(priority))))
    return cards, grouped


def _include_all_in_search(base):
    if st.session_state.get(base + "-topic") == "Featured":
        st.session_state[base + "-topic"] = "All"


def gallery(prefix, owner_id, project_id, preset, *, user=None, can_edit_templates=False):
    entries, errors = catalog(owner_id, project_id, preset, user=user)
    base = prefix + "-template"
    origins = [label for label in ("Personal", "Project", "Lab", "Studio")
               if any(item.origin == label for item in entries)]
    saved = st.session_state.pop(prefix + "-show-template", None)
    if st.session_state.pop(base + "-reset", False) or saved:
        st.session_state[base + "-search"] = ""
        st.session_state.pop(base + "-topic", None)
        st.session_state[base + "-origin"] = "All sources"
    if saved:
        st.session_state[prefix + "-last-template"] = saved["id"]
        st.session_state[base + "-origin"] = saved["origin"] if saved["origin"] in origins else "All sources"
    filters = controls.header(base + "-filters")
    with filters:
        if len(origins) > 1:
            origin = st.selectbox("Show templates from", ["All sources", *origins], key=base + "-origin",
                                  width=160, label_visibility="collapsed")
            if origin != "All sources":
                entries = [item for item in entries if item.origin == origin]
    recent = st.session_state.get(prefix + "-last-template")
    all_cards, _ = _cards(entries, "", "All", recent)
    topics = ["All", "Small molecules", "Proteins", "MD", "Analysis"]
    if len(all_cards) > len(_FEATURED):
        topics.insert(0, "Featured")
    default = "All" if st.session_state.get(base + "-search") else topics[0]
    with filters:
        topic = st.segmented_control("Template category", topics,
                                     format_func=lambda label: f"All · {len(all_cards)}" if label == "All" else label,
                                     key=base + "-topic", default=default, required=True, wrap=True,
                                     label_visibility="collapsed")
        query = controls.search("Find a template", "Search by template, tool or input", base + "-search", width=300,
                                on_change=_include_all_in_search, args=(base,))
    cards, routes = _cards(entries, query, "All" if topic == "Featured" else topic, recent)
    if topic == "Featured":
        cards = cards[:len(_FEATURED)]
    if errors:
        st.warning(f"Could not open {len(errors)} saved {'template' if len(errors) == 1 else 'templates'}. "
                   "Check the saved steps and connections.")
    if topic == "Small molecules" and not query:
        cards = _stage_cards(entries, cards, base)
        if cards and st.session_state.get(base + "-stage") == "Main workflows":
            if choice := _workflow_cards(cards, base):
                return choice
            if comparison := _configure_panel(entries, base, preset):
                return "canvas", comparison
            return
        if comparison := _configure_panel(cards, base, preset):
            return "canvas", comparison
    if not cards:
        if entries:
            st.info("No templates match. Try another tool name or clear the filters.")
            st.button("Clear filters", key=base + "-clear", on_click=st.session_state.update,
                      args=({base + "-topic": "All", base + "-search": "", base + "-origin": "All sources"},))
        else:
            st.info("No complete templates in this tool view. Start from inputs or choose another preset.")
        return

    for index, item in enumerate(cards):
        if index % 2 == 0:
            row = st.columns(2)
        with row[index % 2], st.container(border=True, gap="xsmall"):
            key = item.key
            scoped = item.origin in {"Personal", "Project"}
            if scoped:
                st.text(item.name)
            elif st.button(item.name, key=base + "-" + key, type="tertiary",
                           icon=":material/visibility:", help="Preview the full canvas"):
                return "preview", item
            steps = len(item.graph["nodes"])
            tag = item.origin
            if item.origin == "Project" and item.mine:
                tag += " · By you"
            if key == recent and not saved:
                tag += " · Recently used"
            st.caption(f"{tag} · {steps} {'step' if steps == 1 else 'steps'} · {item.level}")
            show_diagram(item.graph)
            if item.description:
                st.write(item.description)
            sources = " + ".join(n["data"]["label"] for n in item.sources)
            st.caption("Inputs · " + sources)
            with st.container(horizontal=True, vertical_alignment="center"):
                use_key = prefix + "-use-saved-template-" + key if scoped else base + "-use-" + key
                direct = topic == "Small molecules" or key in SCREENING_WORKFLOWS
                if st.button("Open canvas" if direct else "Use template", key=use_key, icon=":material/arrow_forward:"):
                    return ("canvas" if direct else "use"), item
                if scoped or (item.origin == "Lab" and key not in graphs.SHARED_TEMPLATE_STARTERS and not item.group):
                    if st.button("Copy or share…", key=base + "-copy-" + key, icon=":material/content_copy:",
                                 type="tertiary", help="Save a separate copy and choose who can use it"):
                        return "copy", item
                    if item.mine or (item.origin == "Lab" and can_edit_templates):
                        if st.button("Remove…", key=base + "-remove-" + key, type="tertiary",
                                     icon=":material/delete:", help="Remove this template from the gallery"):
                            return "remove", item
                if item.group and len(routes) > 1:
                    with st.popover(f"{len(routes)} methods", icon=":material/account_tree:"):
                        for group in dict.fromkeys(route.group for route in routes):
                            st.caption(group)
                            for route in routes:
                                if route.group == group:
                                    label = route.name if route.key != "protein_design" else "RFdiffusion3 · separate evaluation"
                                    if st.button(label, key=base + "-route-" + route.key, type="tertiary"):
                                        return "preview", route


def confirm_removal(prefix, item, project_id, submit_api):
    def close():
        st.session_state.pop(prefix + "-template-removal", None)

    @st.dialog("Remove template?", on_dismiss=close)
    def dialog():
        _remove_template(prefix, item, project_id, submit_api, close)

    dialog()


def _remove_template(prefix, item, project_id, submit_api, close):
    st.text(item.name)
    audience = {"Personal": "your personal gallery", "Project": "the project gallery for all members",
                "Lab": "the lab gallery for all users"}[item.origin]
    st.write(f"This removes the template from {audience}. Existing pipelines and results stay unchanged.")
    remove, cancel = st.columns(2)
    if cancel.button("Cancel", width="stretch", key=prefix + "-template-cancel-remove"):
        close()
        st.rerun()
    if remove.button("Remove template", type="primary", width="stretch", key=prefix + "-template-confirm-remove"):
        try:
            submit_api("/api/v1/pipelines/template-library/remove", {
                "scope": item.origin.lower(), "template_id": item.key, "expected_revision": item.revision,
                **({"project_id": project_id} if item.origin == "Project" else {}),
            })
        except (ValueError, RuntimeError, OSError, LookupError) as exc:
            st.error(str(exc))
            return
        close()
        st.session_state[prefix + "-template-reset"] = True
        st.session_state[prefix + "-library-notice"] = "Template removed. Existing pipelines are unchanged."
        st.rerun()

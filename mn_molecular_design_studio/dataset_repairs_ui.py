"""One opt-in checklist for the exact structure being prepared in Datasets."""
from __future__ import annotations

import streamlit as st

from mn_molecular_design_studio import dataset_trim_ui
from mn_molecular_design_studio.engine.workflow_engine.workflows.ligand_tools import (
    inspect_preparation_findings, inspect_preparation_ligand,
)
from mn_molecular_design_studio.preparation_findings import parse_preparation_options, validate_selection
from mn_molecular_design_studio.preparation_history import sha256
from mn_molecular_design_studio.protein_modelling import MAX_MODELED_GAP


@st.cache_data(scope="session", max_entries=8, show_spinner=False)
def _inspect(content):
    return inspect_preparation_findings(content)


@st.cache_data(scope="session", max_entries=16, show_spinner=False)
def _check_ligand(content, key, reference):
    return inspect_preparation_ligand(content, key, reference)


def _ligand_reference(content, site, code, widget):
    from mn_molecular_design_studio.selected_pose_interactions_ui import _reference_ccd_smiles

    try:
        local = _reference_ccd_smiles(code) if code else ""
    except (OSError, RuntimeError, ValueError):
        local = ""
    if local:
        st.caption(f"Reference · {code} from the local PDB Chemical Component Dictionary (CCD).")
    with st.expander("Reference SMILES", expanded=not code):
        supplied = st.text_input("Use a known reference SMILES", key=widget + "-smiles", max_chars=4096,
                                 placeholder="Paste a SMILES string").strip()
    reference = supplied or local
    if reference and reference.isascii() and not any(ch.isspace() for ch in reference):
        result = _check_ligand(content, site, reference)
        if warning := result.get("warning"):
            st.warning(warning)
        else:
            st.caption("Local check passed. Run preparation to save the ligand files.")
    elif not reference and code:
        st.caption(f"On Run, MN-Ligand requests the {code} reference from RCSB CCD. Only the code is sent. "
                   "Supply a reference above to check locally instead.")
    return reference


def _focus(key, scope, token):
    dataset_trim_ui._dismiss(key)
    if token:
        st.session_state[key + "-focus"] = (scope, token)


def _site(identity):
    name, chain, number, insertion = identity.split("|")
    return f"{chain} · {name} {number}{insertion.strip('_')}", (chain, int(number), insertion.strip("_"))


def _rows(available, report):
    for site, target in available["modified"].items():
        label, point = _site(site)
        yield "modified", site, f"{label} → {target or 'review only'}", [point], bool(target)
    for gap in available["gaps"]:
        chain, first, last = gap["chain"], gap["author_start"], gap["author_end"]
        spans = report.get("ranges", {}).get(chain)
        if spans and not any(start <= first - 1 and last + 1 <= end for start, end in spans):
            continue  # never offer to fill a deliberate cut
        span = str(first) if first == last else f"{first}–{last}"
        label = f"{chain} · {span} · rebuild {gap['numbering_gap_length']} aa"
        yield "gaps", gap, label, [(chain, first - 1, ""), (chain, last + 1, "")], True

    for site, missing in available["atoms"].items():
        label, point = _site(site)
        yield "atoms", site, f"{label} · add {', '.join(missing)}", [point], True
    for site in available.get("ligands", {}):
        label, point = _site(site)
        yield "ligands", site, f"{label} · check bond orders", [point], True


def _confirm_gap(gap, report, widget):
    chain, left, right = gap["chain"], gap["left_resseq"], gap["right_resseq"]
    hint = next((row for row in report.get("segments", [])
                 if row["kind"] == "unobserved" and row["chain"] == chain and row["first"] == str(left + 1)
                 and row["last"] == str(right - 1)), {})
    st.caption(f"Observed edges · {gap['left_code']}{left} and {gap['right_code']}{right}. "
               + (f"Sequence evidence · {hint['source']}." if hint.get("sequence")
                  else "Numbering alone cannot confirm a gap. Check the expected sequence."))
    sequence = st.text_input("Missing amino-acid sequence", value=hint.get("sequence") or "",
                             max_chars=MAX_MODELED_GAP, key=widget + "-sequence")
    confirmed = st.checkbox("I confirm the missing sequence and both flanking residues",
                            key=widget + "-confirm-" + sha256(sequence.encode()), disabled=not sequence.strip())
    return {"chain": chain, "left_resseq": left, "right_resseq": right, "sequence": sequence, "confirmed": confirmed}


def _set_atom_choices(keys, value):
    for widget in keys:
        st.session_state[widget] = value


def openmm_context(content, key):
    """Select fixed poses independently of HiQBind checks or retained components."""
    sites = list(_inspect(content).get("ligands", {}))
    if not sites:
        return {"openmm_ligands": []}
    chosen = st.multiselect("Ligands for OpenMM", sites, default=sites[:1],
                            format_func=lambda site: _site(site)[0], placeholder="Protein only",
                            key=key + "-context-" + sha256(content))
    st.caption("Selected poses stay fixed during refinement. Clear all for protein only. "
               "Every retained ligand stays in the complex.")
    return {"openmm_ligands": chosen}


def _plan(selected, gaps, refine):
    steps = ["Apply trim"]
    if selected.get("modified"):
        steps.append("MODELLER replacements")
    if gaps:
        steps.append("MODELLER gaps")
    if selected.get("atoms"):
        steps.append("PDBFixer")
        if refine:
            steps.append("OpenMM")
    steps.append("Check geometry")
    if selected.get("ligands"):
        steps.append("HiQBind")
    return " → ".join(steps)


def render_repairs(content, report, key):
    available = _inspect(content)
    rows = list(_rows(available, report))
    scope = key + "-repairs-" + sha256(content)
    if not rows:
        st.info("No supported repairs for this trim. Review the structure checks or use Manual edits.")
        return {}, False, []
    st.caption("Check a repair to include it. Show highlights the site in Mol*. Changing the trim resets the plan.")
    selected, gaps, highlights, references = {}, [], [], {}
    focus = st.session_state.get(key + "-focus")
    viewer = st.session_state.get(key + "-trim-viewer")
    value = st.session_state.get(viewer) if viewer else None
    picked = None
    if value and st.session_state.get(key + "-dismissed") != (viewer, value):
        sites = dict(report.get("sites", {}))
        for site in available.get("ligands", {}):
            sites[_site(site)[1]] = site.split("|")[0]
        picked = dataset_trim_ui.read_selection(value, sites)
    titles = {"atoms": "Missing atoms", "modified": "Modified residues", "gaps": "Missing segments",
              "ligands": "Bound ligands · HiQBind"}
    previous = None
    shown = None
    with st.container(height=400 if len(rows) > 10 else "content", border=False, gap="xxsmall"):
        for kind, item, label, points, enabled in rows:
            token = f"{kind}-{item}" if kind != "gaps" else f"gaps-{item['chain']}-{item['left_resseq']}-{item['right_resseq']}"
            widget = scope + "-" + token
            if previous != kind:
                if kind == "atoms" and 1 < len(available["atoms"]) <= 500:
                    widgets = [f"{scope}-atoms-{site}" for site in available["atoms"]]
                    all_checked = all(st.session_state.get(widget) for widget in widgets)
                    with st.container(horizontal=True, vertical_alignment="center", horizontal_alignment="distribute"):
                        st.markdown(f"**Missing atoms** · {len(widgets)} sites")
                        st.button("Clear sites" if all_checked else "Select all sites", key=scope + "-atom-group",
                                  type="tertiary", on_click=_set_atom_choices, args=(widgets, not all_checked))
                else:
                    st.markdown(f"**{titles[kind]}**")
                previous = kind
            active = (picked[0] == picked[1] and picked[0] in points) if picked else focus == (scope, token)
            if active:
                shown = label
                highlights = [entry for point in points for entry in dataset_trim_ui._highlights(point, point)]
            with st.container(horizontal=True, vertical_alignment="center", gap="xxsmall"):
                checked = st.checkbox(label, key=widget, width="stretch", disabled=not enabled,
                                      on_change=_focus, args=(key, scope, token))
                st.button("Shown" if active else "Show", type="tertiary", icon=":material/visibility:",
                          key=widget + "-show", help="Clear highlight" if active else f"Show {label} in Mol*",
                          on_click=_focus, args=(key, scope, None if active else token))
            if enabled and checked:
                if kind == "gaps":
                    gaps.append(_confirm_gap(item, report, widget))
                else:
                    selected.setdefault(kind, []).append(item)
                    if kind == "ligands":
                        reference = _ligand_reference(content, item, available[kind][item]["ccd"], widget)
                        if reference:
                            references[item] = reference
    if shown:
        st.caption(f":green-background[In Mol*]  {shown}")
    count = sum(map(len, selected.values())) + len(gaps)
    st.markdown(f"**{count} selected** · {len(rows) - count} left unchanged")
    if not count:
        return {}, False, highlights
    open_sites = any(len(selected.get(kind, [])) < len(available[kind]) for kind in ("atoms", "modified"))
    if open_sites or len(gaps) < len(available["gaps"]):
        st.caption("Unresolved protein findings leave the complex for review only. No receptor is published.")
        if selected.get("atoms") and len(gaps) < len(available["gaps"]):
            st.caption("Disconnected fragments are cleaned separately. Unchecked gaps stay open.")
    refine = False
    if selected.get("modified"):
        st.caption("MODELLER replaces only the checked residues. This changes their identity and can remove extra atoms.")
    if gaps:
        st.caption("MODELLER predicts coordinates between the confirmed edges.")
    if selected.get("atoms"):
        st.caption("PDBFixer checks the protein. Only missing heavy atoms at the checked sites are added to the complex.")
        refine = st.checkbox("Refine rebuilt atoms with OpenMM", value=True, key=scope + "-openmm",
                             help="Relax the new positions while keeping the observed protein backbone fixed.")
    context = openmm_context(content, key) if refine else {}
    st.markdown(f"**Run order**  \n{_plan(selected, gaps, refine)}")
    if selected.get("ligands"):
        st.caption("MN-Ligand checks the ligand against its reference and writes separate SDF files. "
                   "The bound pose is retained. An uncertain match is labelled for review.")
    options = {"findings": selected, **context}
    if references:
        options["ligand_references"] = references
    parameters = {"repair": bool(selected.get("atoms")), "map_modified_residues": False, "max_internal_gap": 0,
                  "preserve_original_backbone": True, "refine_rebuilt_positions": refine, "modelling_options": options}
    if gaps:
        options["gaps"] = gaps
    try:
        validate_selection(options, available)
        parameters["modelling_options"] = parse_preparation_options(parameters)
    except ValueError as exc:
        st.info(str(exc))
        return {}, False, highlights
    return parameters, True, highlights

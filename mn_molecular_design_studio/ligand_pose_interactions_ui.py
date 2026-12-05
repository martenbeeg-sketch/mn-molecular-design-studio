"""Shared inspector for a single saved protein–ligand interaction analysis."""

import base64
import re

import streamlit as st

from mn_molecular_design_studio.ligand_pose_contacts import (
    POSE_METHODS, PROTEIN_REGIONS, author_contact_csv, contact_diagram_data, pose_atoms, pose_contacts,
)
from mn_molecular_design_studio.md_atom_interactions import INTERACTIONS, build_interaction_diagram


_contact_map = st.components.v2.component(
    "studio_ligand_contact_map",
    html='<div class="map" role="group" aria-label="Select a contacting residue from the 2D diagram"></div>',
    css="""
        .map { position: relative; width: 100%; }
        .map img { display: block; width: 100%; }
        .map button {
            position: absolute; transform: translate(-50%, -50%);
            background: transparent; padding: 0; border: 0; border-radius: 50%; cursor: pointer;
        }
        .map button:hover, .map button:focus-visible, .map button[aria-pressed=true] {
            outline: 2px solid #16695a; background: #16695a12;
        }
    """,
    js="""
        export default function({data, parentElement, setTriggerValue}) {
            const map = parentElement.querySelector('.map');
            const image = document.createElement('img');
            image.src = data.image;
            image.alt = 'Ligand and its recorded contacting residues';
            const buttons = data.nodes.map(([residue, x, y, radius]) => {
                const button = document.createElement('button');
                button.type = 'button';
                button.setAttribute('aria-label', 'Inspect residue ' + residue);
                button.setAttribute('aria-pressed', String(data.active === residue));
                button.style.left = (100 * x / 900) + '%';
                button.style.top = (100 * y / 790) + '%';
                button.style.width = (200 * radius / 900) + '%';
                button.style.height = (200 * radius / 790) + '%';
                button.onclick = () => setTriggerValue('residue', residue);
                return button;
            });
            map.replaceChildren(image, ...buttons);
        }
    """,
)

_POLAR = {"hydrogen_bond", "salt_bridge", "water_bridge", "halogen_bond"}


def ligand_block(atoms):
    rows = [atom.pdb_line for atom in atoms.values() if atom.ligand]
    return "\n".join(rows + ["END", ""]) if rows else ""


def _residue_selection(residue):
    chain, _, rest = residue.partition(":")
    author_number, _, _ = rest.partition(":")
    match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", author_number)
    if not match:
        return []
    return [f"{chain}:{match[1]}^{match[2] or '_'}"]


def _pose_view(atoms, pdb, contacts, pocket_residues, displayed_residues, selected_residue, selected_contact, key,
               *, features=(), pick_residue=False):
    if not atoms:
        st.caption("The saved atom coordinates for this analysis are unavailable.")
        return
    from mn_molecular_design_studio.engine.workflow_engine.app.components.molstar_viewer import (
        ChainVisualization, StructureVisualization, molstar_custom_component,
    )

    ligand_ids = [atom.serial for atom in atoms.values() if atom.ligand]
    pocket_ids = [atom.serial for atom in atoms.values()
                  if (atom.ligand or atom.residue in pocket_residues) and atom.pdb_line[76:78].strip() not in {"H", "D"}]
    distances = []
    used = set()
    for contact in contacts:
        if (not contact.endpoints or contact.residue not in displayed_residues
                or (selected_residue and contact.residue != selected_residue)
                or (selected_contact and contact != selected_contact)):
            continue
        signature = (contact.kind, contact.endpoints)
        if signature in used or len(distances) >= 24:
            continue
        used.add(signature)
        distance_only = contact.evidence == "distance only"
        distances.append({
            "atoms": contact.endpoints, "color": INTERACTIONS[contact.kind][2],
            "label": f"{contact.distance:.2f} Å" + (" · distance only" if distance_only else ""),
            "selected": bool(selected_contact or selected_residue),
            "dash_length": 0.34 if distance_only else 0.14,
        })
    structures = [StructureVisualization(
        pdb=pdb, color="uniform", color_params={"value": "0x98aba3"},
        pocket_atoms=pocket_ids, focus_atoms=ligand_ids, interaction_distances=distances,
        highlighted_selections=_residue_selection(selected_residue) if selected_residue else None,
    )]
    if features:
        from collections import defaultdict
        from mn_molecular_design_studio.ligand_reference_overlay import FEATURE_COLORS, feature_marker_pdb

        by_kind = defaultdict(list)
        for feature in features:
            by_kind[feature[0]].append(feature)
        for kind, local_features in by_kind.items():
            color = FEATURE_COLORS.get(kind, "#536878")
            structures.append(StructureVisualization(pdb=feature_marker_pdb(local_features),
                representation_type=None, chains=[ChainVisualization(chain_id="Z", label=kind,
                    representation_type="ball-and-stick", color="uniform", color_params={"value": color.replace("#", "0x")})]))
        st.caption("Pharmacophore feature centers")
        st.markdown(" · ".join(f":{color}[●] {kind} ({len(by_kind[kind])})" for kind, color in
                               (("HydrogenDonor", "blue"), ("HydrogenAcceptor", "red"), ("Hydrophobic", "orange"),
                                ("PositiveIon", "violet"), ("NegativeIon", "orange"), ("Aromatic", "green"))
                               if kind in by_kind) or "Saved feature positions")
    picked = molstar_custom_component(structures, key=key, height=440, show_structure_tools=False, pick_residue=pick_residue)
    if selected_contact and not selected_contact.endpoints:
        st.caption("The selected entry records a residue or group interaction. Its individual atom-pair geometry is unavailable.")
    return picked


def render_pose_interactions(method, pdb, pair_csv, *, smiles="", ligand_pdb="", numbering=None, key,
                             features=(), add_contact_rule=None):
    atoms = pose_atoms(pdb)
    if not ligand_pdb:
        ligand_pdb = ligand_block(atoms)
    contacts = pose_contacts(method, pair_csv, atoms)
    st.markdown("**" + POSE_METHODS[method] + "**")
    labels = numbering["residues"] if numbering else {}
    if labels:
        st.caption(f"Author numbering · {numbering['reference_label']}. Unmapped residues use analyzed structure labels.")
    else:
        st.caption("Analyzed structure numbering. An original author reference has not been verified.")
    if not contacts:
        st.caption("No contacts were recorded for this pose.")
        if pdb:
            _pose_view(atoms, pdb, [], set(), set(), "", None, key + "-viewer")
        return
    kinds = {contact.kind for contact in contacts}
    options = {"all": "All recorded contacts", **{kind: info[0] for kind, info in INTERACTIONS.items() if kind in kinds}}
    if kinds & _POLAR:
        options = {"polar": "Polar contacts", **options}
    selection_key = key + "-focus"
    def clear_focus():
        st.session_state.pop(selection_key, None)

    interaction_column, region_column = st.columns(2)
    with interaction_column:
        mode = st.selectbox("Show interactions", list(options), format_func=options.get, key=key + "-filter",
                            on_change=clear_focus,
                            help="Polar contacts include hydrogen bonds, salt bridges, water bridges and halogen bonds.")
    with region_column:
        regions = {"all": "All protein regions", **{region: label for region, label in PROTEIN_REGIONS.items()
                    if any(contact.protein_region == region for contact in contacts)}}
        region = st.selectbox("Protein region", list(regions), format_func=regions.get, key=key + "-region",
                              on_change=clear_focus)

    filtered = [contact for contact in contacts if (region == "all" or contact.protein_region == region)
                and (mode == "all" or contact.kind == mode or (mode == "polar" and contact.kind in _POLAR))]
    if not filtered:
        st.info("No recorded contacts match these filters.")
        return
    diagram = build_interaction_diagram(contact_diagram_data(filtered), ligand_smiles=smiles,
                                        ligand_pdb=ligand_pdb, minimum_occupancy=0, scope=POSE_METHODS[method],
                                        residue_labels=labels)
    left, right = st.columns(2)
    table_key, map_key = f"{key}-{mode}-{region}-pairs", key + "-map"

    def pick_map():
        residue = st.session_state[map_key].get("residue")
        if residue in {node[0] for node in diagram.nodes}:
            st.session_state[selection_key] = ("residue", residue)

    def pick_pair():
        selection = st.session_state[table_key]["selection"]["rows"]
        if selection and 0 <= selection[0] < len(filtered):
            st.session_state[selection_key] = ("pair", selection[0])

    selected_kind, value = st.session_state.get(selection_key, ("", None))
    selected_contact = filtered[value] if selected_kind == "pair" and isinstance(value, int) and 0 <= value < len(filtered) else None
    selected_residue = selected_contact.residue if selected_contact else value if selected_kind == "residue" else ""
    with left:
        _contact_map(data={
            "image": "data:image/svg+xml;base64," + base64.b64encode(diagram.svg.encode()).decode(),
            "nodes": diagram.nodes, "active": selected_residue,
        }, key=map_key, on_residue_change=pick_map)
        st.download_button("Download 2D interaction diagram", diagram.svg, file_name=method + "_interactions.svg",
                           mime="image/svg+xml", key=key + "-svg")
    with right:
        visible = {node[0] for node in diagram.nodes}
        if selected_residue:
            visible.add(selected_residue)
        pocket = {contact.residue for contact in contacts}
        picked = _pose_view(atoms, pdb, filtered, pocket, visible, selected_residue, selected_contact, key + "-viewer",
                            features=features, pick_residue=bool(add_contact_rule))
        event = picked.get("residuePick") if isinstance(picked, dict) else None
        if isinstance(event, dict) and event.get("eventId") and st.session_state.get(key + "-pick") != event["eventId"]:
            st.session_state[key + "-pick"] = event["eventId"]
            insertion = str(event.get("insertionCode") or "").strip().strip("\x00")
            residue = f"{event.get('chainId') or '_'}:{event.get('residueNumber')}{insertion}:{event.get('residueName')}"
            if residue in labels and any(contact.residue == residue for contact in contacts):
                selected_contact, selected_residue = None, residue
                st.session_state[selection_key] = ("residue", residue)
        st.caption("Select a residue in 2D or an atom pair below to focus the pocket view. Longer blue dashes mark distance-only hydrogen bonds.")
        if selected_residue:
            st.button("Clear interaction focus", on_click=clear_focus,
                      key=key + "-clear")
    st.dataframe([{
        "Interaction": contact.label,
        **({"Author residue": labels.get(contact.residue, "—")} if labels else {}),
        "Analyzed residue": contact.residue, "Protein region": PROTEIN_REGIONS[contact.protein_region],
        "Protein atom": contact.protein_atom or "—",
        "Ligand atom": contact.ligand_atom or "—", "Evidence": contact.evidence,
        "Distance (Å)": contact.distance,
    } for contact in filtered], hide_index=True, height=220, on_select=pick_pair, selection_mode="single-row", key=table_key)
    if add_contact_rule and selected_residue in labels:
        from mn_molecular_design_studio.docked_pose_shortlist import CONTACT_REGIONS

        initial_region = {"SC": "side_chain", "BB": "backbone"}.get(
            selected_contact.protein_region if selected_contact else None, "either")
        region_key = f"{key}-rule-{selected_residue}-{initial_region}"
        rule_region = st.selectbox("Contact rule region", list(CONTACT_REGIONS), format_func=CONTACT_REGIONS.get,
                                   index=list(CONTACT_REGIONS).index(initial_region), key=region_key)
        if st.button(f"Use {labels[selected_residue]} as contact rule", key=key + "-add-rule"):
            add_contact_rule({"residue": labels[selected_residue], "region": rule_region,
                              "mode": "prefer", "atom": "", "interaction": ""})
    if labels:
        st.download_button("Download contacts with author numbering",
                           author_contact_csv(method, pair_csv, labels, numbering["reference_label"], numbering["reference_sha256"]),
                           file_name=method + "_author_contacts.csv", mime="text/csv", key=key + "-author-csv")
    st.download_button("Download recorded contacts", pair_csv, file_name=method + "_contacts.csv",
                       mime="text/csv", key=key + "-csv")

"""MD interaction diagrams with source-named ligand-atom endpoints."""
from __future__ import annotations

from dataclasses import dataclass
from html import escape
import math
from xml.etree import ElementTree

from mn_molecular_design_studio.result_details_ui import render_result_details


INTERACTIONS = {
    "contact": ("Geometric contact", "contact_occupancy", "#64748b"),
    "hydrogen_bond": ("Hydrogen bond", "hydrogen_bond_occupancy", "#2563eb"),
    "hydrophobic": ("Hydrophobic", "hydrophobic_occupancy", "#b8791c"),
    "water_bridge": ("Water bridge", "water_bridge_occupancy", "#0891b2"),
    "salt_bridge": ("Salt bridge", "salt_bridge_occupancy", "#a855b5"),
    "halogen_bond": ("Halogen bond", "halogen_bond_occupancy", "#0f766e"),
    "pi": ("π interaction", "pi_occupancy", "#be185d"),
    "other": ("Other recorded interaction", "other_occupancy", "#475569"),
}


def _occupancy(value):
    if isinstance(value, bool):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return number if math.isfinite(number) and 0 <= number <= 1 else None


def interaction_residues(structural):
    contacts = structural.get("contacts")
    contacts = contacts if isinstance(contacts, dict) else {}
    network = structural.get("interaction_network")
    network = network if isinstance(network, dict) else {}
    source = contacts.get("residues")
    if not isinstance(source, list) or not source:
        source = network.get("nodes")
    if not isinstance(source, list):
        return []
    grouped = {}
    for row in source:
        if not isinstance(row, dict):
            continue
        residue = str(row.get("residue") or row.get("id") or "").strip()
        if not residue:
            continue
        values = {kind: value for kind, (_, field, _) in INTERACTIONS.items()
            if (value := _occupancy(row.get(field))) is not None}
        endpoints = row.get("atom_endpoints") if isinstance(row.get("atom_endpoints"), dict) else {}
        representative = max((kind for kind in values if isinstance(endpoints.get(kind), dict)
                              and endpoints[kind].get("ligand_atom")), key=values.get, default=None)
        pair = endpoints.get(representative, {})
        grouped.setdefault(residue, []).append({"residue": residue, "occupancies": values,
            "ligand_atom": str(row.get("top_ligand_atom") or pair.get("ligand_atom") or "").strip(),
            "atom_endpoints": endpoints,
            "protein_atom": str(row.get("top_protein_atom") or pair.get("protein_atom") or "").strip(),
            "pose_links": row.get("pose_links") if isinstance(row.get("pose_links"), list) else None,
            "protein_regions": str(row.get("protein_regions") or "").strip()})
    return [rows[0] for _, rows in sorted(grouped.items()) if all(row == rows[0] for row in rows)]


@dataclass(frozen=True)
class LigandDrawing:
    svg: str
    atoms: dict[str, tuple[float, float]]
    atom_mapping_note: str


def _named_ligand(smiles, pdb_text):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    records = [line for line in pdb_text.splitlines() if line.startswith(("ATOM  ", "HETATM"))]
    residues = {(line[17:20], line[21:22], line[22:27]) for line in records}
    if not records or len(records) > 1200 or len(residues) != 1:
        raise ValueError("The saved ligand block must identify one residue.")
    template = Chem.MolFromSmiles(smiles)
    source = Chem.MolFromPDBBlock(pdb_text, sanitize=False, removeHs=False)
    if template is None or source is None:
        raise ValueError("The saved ligand chemistry could not be read.")
    source = Chem.RemoveHs(source, sanitize=False)
    if not 1 <= source.GetNumAtoms() <= 300 or source.GetNumAtoms() != template.GetNumHeavyAtoms():
        raise ValueError("The saved ligand atom count differs from its linked chemical identity.")
    names = [atom.GetPDBResidueInfo().GetName().strip() if atom.GetPDBResidueInfo() else "" for atom in source.GetAtoms()]
    if any(not name for name in names) or len(set(names)) != len(names):
        raise ValueError("Saved ligand atom names are missing or ambiguous.")
    molecule = AllChem.AssignBondOrdersFromTemplate(template, source)
    Chem.AssignStereochemistryFrom3D(molecule, replaceExistingTags=True)
    if Chem.MolToSmiles(molecule, isomericSmiles=False) != Chem.MolToSmiles(template, isomericSmiles=False) or not molecule.HasSubstructMatch(template, useChirality=True):
        raise ValueError("The saved ligand block disagrees with the linked chemical identity.")
    if [atom.GetPDBResidueInfo().GetName().strip() for atom in molecule.GetAtoms()] != names:
        raise ValueError("Ligand atom names changed while assigning chemical bonds.")
    return molecule, names


def ligand_drawing(smiles, *, ligand_pdb="", label_atoms=()):
    if not isinstance(smiles, str) or not smiles.strip() or len(smiles) > 4096:
        return None
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDepictor
        from rdkit.Chem.Draw import rdMolDraw2D

        names = []
        note = "A saved, matching ligand atom-name block is unavailable; atom endpoints are not guessed."
        molecule = None
        if isinstance(ligand_pdb, str) and ligand_pdb and len(ligand_pdb) <= 256 * 1024:
            try:
                molecule, names = _named_ligand(smiles, ligand_pdb)
                note = "Original atom names are retained from the source ligand block, matched to its linked chemical identity."
            except (RuntimeError, ValueError) as exc:
                note = str(exc) + " Atom endpoints are not guessed."
        if molecule is None:
            molecule = Chem.MolFromSmiles(smiles)
        if molecule is None or not 1 <= molecule.GetNumAtoms() <= 300:
            return None
        rdDepictor.Compute2DCoords(molecule)
        drawer = rdMolDraw2D.MolDraw2DSVG(440, 330)
        drawer.drawOptions().clearBackground = False
        drawer.drawOptions().padding = 0.08
        for atom_index, name in enumerate(names):
            if name in label_atoms:
                drawer.drawOptions().atomLabels[atom_index] = name
        drawer.DrawMolecule(molecule)
        drawer.FinishDrawing()
        positions = {name: (230 + drawer.GetDrawCoords(index).x, 200 + drawer.GetDrawCoords(index).y)
            for index, name in enumerate(names)}
        drawing = drawer.GetDrawingText()
        svg = drawing[drawing.index("<svg"):].replace("<svg", '<svg x="230" y="200"', 1)
        return LigandDrawing(svg, positions, note)
    except (ImportError, RuntimeError, ValueError):
        return None


@dataclass(frozen=True)
class InteractionDiagram:
    svg: str
    shown: int
    eligible: int
    chemical_depiction: bool
    mapped_residues: int
    atom_mapping_note: str
    atom_rows: tuple[dict, ...]
    nodes: tuple[tuple[str, float, float, int], ...]


def _node_positions(rows, drawing):
    from mn_molecular_design_studio.md_interaction_layout import distribute_labels, reduce_crossings

    atoms = drawing.atoms if drawing else {}
    anchors = []
    for row in rows:
        anchor = atoms.get(row["ligand_atom"]) or next((link["position"] for link in row["mapped_links"]), (450, 365))
        anchors.append((anchor[0] - 450, anchor[1] - 365))
    positions = distribute_labels(anchors, x_radius=350, y_radius=255)
    return reduce_crossings(anchors, positions) + (450, 365)


def _diagram_links(row):
    if row["pose_links"] is not None:
        return [link for link in row["pose_links"] if link["kind"] in row["occupancies"]]
    pairs = row["atom_endpoints"]
    return [{**(pairs.get(kind) or {"ligand_atom": "" if pairs else row["ligand_atom"]}), "kind": kind}
            for kind in row["occupancies"]]


def _ligand_link_atoms(link):
    if group := link.get("ligand_group"):
        return group
    name = link.get("ligand_atom")
    return (name,) if name else ()


def _pose_region_labels(links):
    pairs = {}
    for link in links:
        region = link.get("protein_region")
        if region in {"BB", "SC"}:
            pair = "/".join(link["protein_group"]) if link.get("protein_group") else f'{link["protein_atom"]} → {link["ligand_atom"]}'
            names = pairs.setdefault(region, [])
            if pair not in names:
                names.append(pair)
    return [f"{region} {names[0]}" + (f" +{len(names) - 1}" if len(names) > 1 else "")
            for region in ("BB", "SC") if (names := pairs.get(region))]


def _region_marker(region, x, y, color):
    style = f'fill="white" stroke="{color}" stroke-width="1.7"'
    if region == "BB":
        return f'<rect x="{x - 3.5:.2f}" y="{y - 3.5:.2f}" width="7" height="7" {style}/>'
    if region == "SC":
        return f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.5" {style}/>'
    return ""


def _atom_label_mask(svg):
    depiction = ElementTree.fromstring(svg)
    glyphs = []
    for element in depiction:
        tag = element.tag.rsplit("}", 1)[-1]
        classes = element.get("class", "").split()
        if tag not in {"path", "text"} or len(classes) != 1 or not classes[0].startswith("atom-"):
            continue
        # Mask the rendered letters and their margin, including charges and
        # subscripts that can extend away from the atom's anchor.
        element.tag = tag
        element.set("style", element.get("style", "") +
                    ";fill:black;stroke:black;stroke-width:12px;stroke-linejoin:round")
        glyphs.append(ElementTree.tostring(element, encoding="unicode"))
    if not glyphs:
        return ""
    x, y = float(depiction.get("x", 0)), float(depiction.get("y", 0))
    return ('<mask id="atom-label-clearance" maskUnits="userSpaceOnUse" x="0" y="0" width="900" height="790">'
            '<rect width="900" height="790" fill="white"/>'
            f'<g transform="translate({x:g} {y:g})">{"".join(glyphs)}</g></mask>')


def build_interaction_diagram(structural, *, ligand_smiles="", ligand_pdb="", ligand_label="Ligand",
                              interaction="all", minimum_occupancy=0.1, residue_limit=12, scope="Selected production segment",
                              residue_labels=None, focused_residue=""):
    residue_labels = residue_labels or {}
    if interaction != "all" and interaction not in INTERACTIONS:
        raise ValueError("Unknown recorded interaction type.")
    threshold = _occupancy(minimum_occupancy)
    if threshold is None or isinstance(residue_limit, bool) or not isinstance(residue_limit, int) or not 1 <= residue_limit <= 16:
        raise ValueError("Invalid diagram occupancy threshold or residue limit.")
    pose = structural.get("input_type") == "pose"
    selected = []
    for row in interaction_residues(structural):
        values = {kind: value for kind, value in row["occupancies"].items()
            if value > 0 and value >= threshold and (interaction == "all" or kind == interaction)}
        if not pose and interaction == "all" and any(kind != "contact" for kind in values):
            values.pop("contact", None)
        if values:
            included = {**row, "occupancies": values}
            selected.append({**included, "links": _diagram_links(included)})
    selected.sort(key=lambda row: (-max(row["occupancies"].values()), row["residue"]))
    eligible = len(selected)
    focused = next((row for row in selected[residue_limit:] if row["residue"] == focused_residue), None)
    selected = selected[:residue_limit]
    if focused is not None:
        selected[-1] = focused
    atom_names = {name for row in selected for link in row["links"] for name in _ligand_link_atoms(link)}
    drawing = ligand_drawing(ligand_smiles, ligand_pdb=ligand_pdb, label_atoms=atom_names) if selected or pose else None
    if pose:
        description = "Interactions in one static pose."
    elif structural.get("method_version"):
        description = "Percentages report residue-level trajectory occupancy. Lines use one representative atom pair per interaction type."
    else:
        description = ("Endpoints use recorded representative ligand atoms (top_ligand_atom). "
                       "Percentages are residue-level occupancies, not atom-pair occupancies or atom-specific bonds.")
    note = drawing.atom_mapping_note if drawing else "Chemical depiction and atom-name mapping are unavailable."
    atom_positions = drawing.atoms if drawing else {}
    for row in selected:
        row["mapped_links"] = []
        for link in row["links"]:
            names = _ligand_link_atoms(link)
            if names and all(name in atom_positions for name in names):
                center = tuple(sum(coordinates) / len(names) for coordinates in zip(*(atom_positions[name] for name in names)))
                row["mapped_links"].append({**link, "position": center})
    mapped = sum(bool(row["mapped_links"]) for row in selected)
    positions = _node_positions(selected, drawing)
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="900" height="790" viewBox="0 0 900 790" role="img">',
        '<title>Recorded ligand atom–residue associations</title>',
        '<desc>' + escape(str(scope) + ". " + description + " Recorded analysis window: " +
            str(structural.get("analysis_window") or "not recorded")) + '</desc>',
        '<rect width="900" height="790" rx="24" fill="#f8fafc"/>',
        '<g font-family="Arial, sans-serif" fill="#1e293b">',
        '<text x="450" y="35" text-anchor="middle" font-size="23" font-weight="bold">Ligand atom–residue associations</text>',
        '<text x="450" y="61" text-anchor="middle" font-size="14" fill="#475569">' +
        ("One saved pose · recorded atoms and groups" if pose else "Named atom = representative · % = residue occupancy") + '</text>']
    mask = _atom_label_mask(drawing.svg) if drawing and drawing.svg and mapped else ""
    if mask:
        parts.extend([f'<defs>{mask}</defs>', '<g mask="url(#atom-label-clearance)">'])
    radius = 42 if len(selected) > 12 else 49
    markers = []
    group_markers = []
    for row, (node_x, node_y) in zip(selected, positions):
        links = row["mapped_links"]
        for offset, link in enumerate(links):
            kind = link["kind"]
            occupancy = row["occupancies"][kind]
            atom = link["position"]
            direction_x, direction_y = node_x - atom[0], node_y - atom[1]
            distance = math.hypot(direction_x, direction_y)
            if distance <= radius:
                continue
            end_x, end_y = node_x - radius * direction_x / distance, node_y - radius * direction_y / distance
            bend = (offset - (len(links) - 1) / 2) * min(24, 108 / len(links))
            control_x = (atom[0] + end_x) / 2 - direction_y / distance * bend
            control_y = (atom[1] + end_y) / 2 + direction_x / distance * bend
            color = INTERACTIONS[kind][2]
            distance_only = link.get("evidence") in {"distance_only", "distance only"}
            dash = "8 6" if kind == "hydrogen_bond" and distance_only else "5 4"
            measure = "" if pose else f" {occupancy:.1%} residue occupancy"
            label = residue_labels.get(row["residue"], row["residue"])
            region = link.get("protein_region", "")
            if group := link.get("ligand_group"):
                ligand_names, protein_names = "/".join(group), "/".join(link["protein_group"])
                description = f"ligand group {ligand_names} · {region} group {protein_names}"
                attributes = f'data-ligand-group="{escape(ligand_names)}" data-protein-group="{escape(protein_names)}"'
                group_markers.append(f'<rect x="{atom[0]-4:.2f}" y="{atom[1]-4:.2f}" width="8" height="8" '
                                     f'transform="rotate(45 {atom[0]:.2f} {atom[1]:.2f})" fill="white" stroke="{color}" stroke-width="2"/>')
            else:
                name, protein = link["ligand_atom"], link.get("protein_atom", "")
                partner = f" · {region} {protein}" if pose and protein else ""
                description = f"ligand atom {name}{partner}"
                attributes = f'data-ligand-atom="{escape(name)}" data-protein-atom="{escape(protein)}"'
            title = escape(f'{label} · {INTERACTIONS[kind][0]}{measure} · {description}')
            width = 4.5 if link.get("selected") else 1.2 + 2.5 * occupancy
            parts.append(f'<path {attributes} data-residue="{escape(row["residue"])}" data-protein-region="{escape(region)}" '
                f'd="M {atom[0]:.2f},{atom[1]:.2f} Q {control_x:.2f},{control_y:.2f} {end_x:.2f},{end_y:.2f}" '
                f'stroke="{color}" stroke-width="{width:.2f}" stroke-dasharray="{dash}" opacity="0.72" fill="none"><title>{title}</title></path>')
            if pose:
                t = 0.84
                x = (1 - t)**2 * atom[0] + 2 * t * (1 - t) * control_x + t**2 * end_x
                y = (1 - t)**2 * atom[1] + 2 * t * (1 - t) * control_y + t**2 * end_y
                markers.append(_region_marker(region, x, y, color))
    parts.extend([*markers, *group_markers])
    if mask:
        parts.append('</g>')
    if drawing:
        parts.append(drawing.svg)
    else:
        parts.extend(['<circle cx="450" cy="365" r="65" fill="#e2ece8"/>',
            '<text x="450" y="463" text-anchor="middle" font-size="14">Chemical depiction unavailable</text>'])
    label = str(ligand_label).strip()
    if label and label.casefold() != "ligand":
        parts.append(f'<text x="450" y="557" text-anchor="middle" font-size="14" font-weight="bold" '
                     f'paint-order="stroke" stroke="#f8fafc" stroke-width="5" stroke-linejoin="round">'
                     f'{escape(label[:42] + ("…" if len(label) > 42 else ""))}</text>')
    for row, (node_x, node_y) in zip(selected, positions):
        values = row["occupancies"]
        dominant = max(values, key=values.get)
        display_label = residue_labels.get(row["residue"], row["residue"])
        residue, separator, chain = display_label.partition(" · ")
        mapped_names = sorted({name for link in row["mapped_links"] for name in _ligand_link_atoms(link)})
        atom_name = ", ".join(mapped_names) or "unmapped"
        title = escape(display_label + ": " + "; ".join(
            INTERACTIONS[kind][0] if pose else f"{INTERACTIONS[kind][0]} {value:.1%}" for kind, value in values.items()
        ))
        measure = "" if pose else f"{max(values.values()):.1%}"
        sublabel = row["protein_regions"] if pose and row["protein_regions"] else chain[:18] if separator else "Residue"
        region_labels = _pose_region_labels(row["mapped_links"]) if pose else []
        if focused_residue == row["residue"]:
            parts.append(f'<circle cx="{node_x:.2f}" cy="{node_y:.2f}" r="{radius+5}" fill="none" stroke="#28745d" stroke-width="3"/>')
        parts.extend([f'<g><title>{title}</title><circle cx="{node_x:.2f}" cy="{node_y:.2f}" r="{radius}" fill="white" stroke="{INTERACTIONS[dominant][2]}" stroke-width="2"/>',
            f'<text x="{node_x:.2f}" y="{node_y - 18:.2f}" text-anchor="middle" font-size="14" font-weight="bold">{escape(residue[:17])}</text>'])
        if region_labels:
            for index, text in enumerate(region_labels):
                parts.append(f'<text x="{node_x:.2f}" y="{node_y + 4 + 17 * index:.2f}" '
                             f'text-anchor="middle" font-size="10">{escape(text)}</text>')
        else:
            parts.extend([f'<text x="{node_x:.2f}" y="{node_y - 1:.2f}" text-anchor="middle" font-size="11" fill="#64748b">{escape(sublabel)}</text>',
                f'<text x="{node_x:.2f}" y="{node_y + 16:.2f}" text-anchor="middle" font-size="14">{measure}</text>',
                f'<text x="{node_x:.2f}" y="{node_y + 33:.2f}" text-anchor="middle" font-size="11">atom: {escape(atom_name[:16])}</text>'])
        parts.append('</g>')
    used_kinds = {kind for row in selected for kind in row["occupancies"]}
    legend = [value for kind, value in INTERACTIONS.items() if kind in used_kinds]
    for position, (title, _, color) in enumerate(legend):
        legend_x, legend_y = 80 + (position % 3) * 275, 690 + (position // 3) * 28
        parts.append(f'<line x1="{legend_x}" y1="{legend_y}" x2="{legend_x + 26}" y2="{legend_y}" stroke="{color}" stroke-width="3" stroke-dasharray="5 4"/>'
            f'<text x="{legend_x + 35}" y="{legend_y + 5}" font-size="14">{escape(title)}</text>')
    if pose and any(markers):
        parts.extend([_region_marker("BB", 314, 777, "#475569"), _region_marker("SC", 489, 777, "#475569"),
            '<text x="324" y="781" font-size="12" fill="#475569">Backbone (BB)</text>',
            '<text x="499" y="781" font-size="12" fill="#475569">Side chain (SC)</text>'])
    endpoint_summary = f"{mapped} residues with mapped links" if pose else f"{mapped} named-atom endpoints · no guessed atom links"
    parts.extend([f'<text x="450" y="759" text-anchor="middle" font-size="13" fill="#64748b">{len(selected)} of {eligible} residues · {endpoint_summary}</text>', '</g></svg>'])
    atom_rows = tuple({"Residue": residue_labels.get(row["residue"], row["residue"]), "Recorded representative ligand atom": row["ligand_atom"] or "not recorded",
        "Reported protein atom (separate statistic)": row["protein_atom"] or "not recorded",
        "Atom endpoint": "mapped" if row["ligand_atom"] in atom_positions else "unavailable / ambiguous",
        **({INTERACTIONS[kind][0]: ", ".join(dict.fromkeys(link.get("ligand_atom", "") for link in row["links"]
                                                         if link["kind"] == kind and link.get("ligand_atom")))
            for kind in row["occupancies"]} if pose else
           {INTERACTIONS[kind][0] + " residue occupancy (%)": 100 * value for kind, value in row["occupancies"].items()})}
        for row in selected)
    nodes = tuple((row["residue"], float(x), float(y), radius) for row, (x, y) in zip(selected, positions))
    return InteractionDiagram("".join(parts), len(selected), eligible, drawing is not None, mapped, note, atom_rows, nodes)


def render_interaction_diagram(st, structural, *, ligand_smiles="", ligand_pdb="", atom_source_note="", ligand_label="Ligand",
                               key_prefix="md", scope="Selected production segment", selection=None):
    rows = interaction_residues(structural)
    st.markdown("**Ligand atom–residue interactions**")
    if not rows or not any(value > 0 for row in rows for value in row["occupancies"].values()):
        st.info("No valid residue interaction occupancies are recorded for this segment. A contact map is not inferred from another structure or replica.")
        return
    with st.expander("Interaction diagram options"):
        if selection:
            interaction, focus = selection
        else:
            focus = ""
            interaction = st.selectbox("Interaction type", ["all", *INTERACTIONS],
                format_func=lambda value: "All recorded types" if value == "all" else INTERACTIONS[value][0], key=key_prefix + "-interaction-kind")
        threshold = 0 if structural.get("input_type") == "pose" else st.slider(
            "Minimum occupancy (%)", 0, 100, 0 if selection else 10, key=key_prefix + "-interaction-threshold")
        limit = st.slider("Maximum residues shown", 4, 16, 12, key=key_prefix + "-interaction-limit")
    diagram = build_interaction_diagram(structural, ligand_smiles=ligand_smiles, ligand_pdb=ligand_pdb,
        ligand_label=ligand_label, interaction=interaction, minimum_occupancy=threshold / 100, residue_limit=limit, scope=scope,
        focused_residue=focus)
    if focus and not any(node[0] == focus for node in diagram.nodes):
        st.caption("The selected residue has no positive occupancy at the current diagram threshold.")
    if not diagram.shown:
        st.info("No recorded interactions match these display settings. Lower the occupancy threshold or select another interaction type.")
        return
    if structural.get("input_type") == "pose":
        caption = scope + ". Dashed lines link the residue to a measured ligand atom. The pair table identifies distance-only evidence."
    elif structural.get("method") in {"plip", "pandamap"}:
        caption = scope + ". Percentages show residue occupancy. Lines connect residues to ligand atoms from the most frequent resolved pairs."
    elif structural.get("method_version"):
        caption = scope + ". Each line ends at the most frequent ligand atom for that interaction type. The pair table lists occupancies for individual atom pairs."
    else:
        caption = (scope + ". Dashed lines end at each residue's recorded representative ligand atom (top_ligand_atom). "
        "Percentages are residue-level trajectory occupancies, not atom-pair occupancies. "
        "The archive does not identify the exact ligand atom for each hydrogen bond; these are representative atom associations, not proven atom-specific bonds.")
    st.caption(caption)
    st.caption(" ".join(value for value in (diagram.atom_mapping_note, atom_source_note) if value))
    if diagram.mapped_residues < diagram.shown:
        st.warning(f"{diagram.shown - diagram.mapped_residues} displayed residue(s) have no verified atom endpoint. Their atom links are omitted, not placed on an arbitrary ligand atom.")
    st.image(diagram.svg, width="stretch")
    st.caption(f"Showing {diagram.shown} of {diagram.eligible} matching residues. The layout is schematic, not a spatial binding-site map or binding-energy estimate.")
    if st.button("Enlarge interaction diagram", key=key_prefix + "-interaction-enlarge"):
        @st.dialog("Ligand atom–residue interactions", width="large")
        def enlarged():
            with st.container(width=650):
                st.image(diagram.svg, width="stretch")
            st.caption(caption)
        enlarged()
    st.download_button("Download interaction diagram (SVG)", diagram.svg, file_name="md_ligand_atom_interactions.svg",
        mime="image/svg+xml", key=key_prefix + "-interaction-download")
    with st.expander("Atom assignments and recorded residue occupancies"):
        st.dataframe(list(diagram.atom_rows), hide_index=True, width="stretch")
        window = structural.get("analysis_window")
        if isinstance(window, dict) and window:
            render_result_details(st, window)

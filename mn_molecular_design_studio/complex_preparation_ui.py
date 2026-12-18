"""Protein repair and chain controls shared by Complex Preparation forms."""

import hashlib
import json

import streamlit as st

from mn_molecular_design_studio.engine.workflow_engine.workflows import ligand_tools


def render_preparation_settings(pdb_data, settings, *, key, source_connected=False):
    values = dict(settings)
    chains = ligand_tools._pdb_polymer_chain_ranges(pdb_data) if pdb_data else {}
    ready = True
    if pdb_data and not chains:
        st.error("The selected PDB has no protein chains with readable residue numbers.")
        ready = False

    with st.container(border=True):
        st.markdown("**Protein repair**")
        repair = st.checkbox(
            "Repair missing atoms and eligible internal gaps", value=values.get("repair", True),
            key=f"{key}-repair", persist_state="session",
            help="Studio uses its bundled MODELLER and PDBFixer preparation workflow.",
        )
        values["repair"] = repair
        columns = st.columns(2)
        for index, (field, label, default) in enumerate((
            ("map_modified_residues", "Map supported modified residues", True),
            ("skip_terminal_missing_residues", "Skip missing terminal residues", True),
            ("refine_rebuilt_positions", "Refine rebuilt positions with OpenMM", True),
            ("preserve_original_backbone", "Preserve the original protein backbone", False),
        )):
            values[field] = columns[index % 2].checkbox(
                label, value=values.get(field, default), disabled=not repair,
                key=f"{key}-{field}", persist_state="session",
            )
        values["max_internal_gap"] = columns[0].number_input(
            "Largest internal gap to rebuild", min_value=0, max_value=100, step=1,
            value=values.get("max_internal_gap", 15), disabled=not repair,
            key=f"{key}-max_internal_gap", persist_state="session",
        )

    with st.expander("Trim or extend protein chains"):
        if not chains:
            if source_connected:
                st.caption("Chain and residue settings require a readable PDB from the connected step.")
            else:
                st.caption("Select a PDB to see its protein chains and residue ranges.")
        else:
            source_key = key + "-" + hashlib.sha256(pdb_data.encode()).hexdigest()[:12]
            ready = _render_chain_settings(chains, values, key=source_key) and ready
    if values.get("modelling_options") or values.get("input_preparation_history_text"):
        st.caption("This step includes advanced modelling settings or preparation history from its saved configuration.")
    return values, ready


def _render_chain_settings(chains, values, *, key):
    ready = True
    chain_ids = list(chains)
    st.caption("The complex output keeps the bound ligand and other non-water heterogens.")
    extend = st.checkbox(
        "Append a C-terminal sequence", value=bool(values.get("extension_sequence")),
        key=f"{key}-extend", persist_state="session",
    )
    chain, sequence = "", ""
    if extend:
        columns = st.columns(3)
        previous = values.get("extension_chain")
        chain = columns[0].selectbox(
            "Chain to extend", chain_ids, index=chain_ids.index(previous) if previous in chains else 0,
            format_func=lambda value: "Blank chain" if value == "_" else value,
            key=f"{key}-extension-chain", persist_state="session",
        )
        sequence = columns[1].text_input(
            "Residues to append", value=values.get("extension_sequence", ""), max_chars=30,
            key=f"{key}-extension-sequence", persist_state="session", placeholder="e.g. GSG",
        ).strip().upper()
        values["extension_models"] = columns[2].number_input(
            "MODELLER conformations", min_value=1, max_value=50, step=1,
            value=values.get("extension_models", 10), key=f"{key}-extension-models", persist_state="session",
        )
        if not sequence or any(residue not in "ACDEFGHIKLMNPQRSTVWY" for residue in sequence):
            st.caption("Enter a sequence of canonical one-letter amino-acid codes.")
            ready = False
    values.update(extension_chain=chain, extension_sequence=sequence)

    saved_ranges = values.get("trim_ranges_json") or ""
    trim = st.checkbox(
        "Keep selected residue ranges", value=bool(saved_ranges), key=f"{key}-trim", persist_state="session",
    )
    if not trim:
        values["trim_ranges_json"] = ""
        return ready
    try:
        previous_ranges = json.loads(saved_ranges) if saved_ranges else {}
        if not isinstance(previous_ranges, dict):
            raise ValueError
    except ValueError:
        st.warning("Review the chain ranges to replace the saved trim settings.")
        previous_ranges = {}

    ranges = {}
    for candidate, residues in chains.items():
        minimum = residues["start"]
        maximum = residues["end"] + (len(sequence) if candidate == chain else 0)
        st.markdown(f"**Chain {'(blank)' if candidate == '_' else candidate}**")
        columns = st.columns(3)
        keep = columns[0].checkbox(
            "Keep this chain", value=not previous_ranges or candidate in previous_ranges,
            key=f"{key}-keep-{candidate}", persist_state="session",
        )
        previous = previous_ranges.get(candidate)
        if not isinstance(previous, (list, tuple)) or len(previous) != 2 or any(type(value) is not int for value in previous):
            previous = (minimum, maximum)
        bounds = [
            columns[index + 1].number_input(
                label, min_value=minimum, max_value=maximum, step=1,
                value=min(max(previous[index], minimum), maximum),
                key=f"{key}-{candidate}-{index}-{minimum}-{maximum}", persist_state="session",
                disabled=not keep,
            )
            for index, label in enumerate(("First residue", "Last residue"))
        ]
        if keep:
            ranges[candidate] = bounds
            if bounds[0] > bounds[1]:
                st.error(f"The trim range for chain {candidate} starts after it ends.")
                ready = False
    if not ranges:
        st.caption("Keep at least one protein chain.")
        return False
    values["trim_ranges_json"] = json.dumps(ranges, sort_keys=True)
    return ready

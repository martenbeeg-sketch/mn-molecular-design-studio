"""Link an analyzed receptor to the exact author representation in Datasets."""

import streamlit as st


def render_numbering_reference(database, user, receptor, key):
    from mn_molecular_design_studio import dataset_inventory, datasets
    from mn_molecular_design_studio.database_actions_ui import ERRORS
    from mn_molecular_design_studio.target_residue_numbering import protein_residue_inventory
    from mn_molecular_design_studio.target_residue_numbering_database import save_target_residue_numbering

    groups = datasets.catalog(database, user, source="imported")
    references = {item["structure_id"]: item for item in dataset_inventory.structure_entries(database, groups)}
    if not references:
        st.info("Import the original target structure in Datasets to verify its numbering.")
        return None
    reference_id = st.selectbox("Original target from Datasets", list(references), index=None,
                                format_func=lambda value: references[value]["name"], key=key + "-author-reference")
    if reference_id is None:
        return None
    entry = references[reference_id]
    try:
        # Validate permissions before offering to persist a shared link.
        database.group(entry["group_id"], user, write=True)
        reference = database.structure_file(user, reference_id)
        model_chains = protein_residue_inventory(receptor, "receptor.pdb")
        author_chains = protein_residue_inventory(reference.read_bytes(), reference.name)
    except ERRORS as exc:
        st.info(str(exc))
        return None
    chain_pairs = {}
    keep = st.multiselect("Analyzed target chains", list(model_chains), default=list(model_chains),
                          key=key + "-target-chains")
    for chain in keep:
        options = list(author_chains)
        value = st.selectbox(f"Original chain for analyzed chain {chain}", options,
                             index=options.index(chain) if chain in options else None,
                             key=f"{key}-original-chain-{reference_id}-{chain}")
        if value is not None:
            chain_pairs[chain] = value
    if st.button("Verify and save numbering", disabled=not keep or len(chain_pairs) != len(keep),
                 key=key + "-save-author-numbering"):
        try:
            mapping = save_target_residue_numbering(
                database, user, structure_id=reference_id, model=receptor,
                model_filename="receptor.pdb", chain_pairs=chain_pairs,
                reference_label=entry["accession"] or entry["name"],
            )
        except ERRORS as exc:
            st.error(str(exc))
        else:
            st.success("Author numbering saved for this exact receptor.")
            return mapping
    return None

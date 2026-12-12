"""Dataset picker for the grouped mode of the Database selection step."""

import streamlit as st

from mn_molecular_design_studio import auth, grouped_dataset_inputs
from mn_molecular_design_studio.cluster.candidate_batches import actor
from mn_molecular_design_studio.datasets import catalog, display_labels
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.workspace import load_organization


def render(key, owner_id, project_id, saved):
    database = MolecularDatabase()
    try:
        user = actor(owner_id, project_id, allow_development=auth.is_development_mode())
        groups = [group for group in catalog(database, user, source="")
                  if group["category"] in {"Reference structures", "Protein & sequence libraries", "Mixed molecular datasets"}]
    except (OSError, PermissionError, ValueError) as exc:
        st.warning(str(exc))
        return {}
    labels = display_labels(groups, load_organization().get("projects", []))
    options = ["", *(group["id"] for group in groups)]
    columns = st.columns(2)
    chosen = {}
    for column, field, label in zip(columns, ("target_dataset_id", "design_dataset_id"),
                                    ("Target Dataset", "Design Dataset")):
        initial = saved.get(field)
        chosen[field] = column.selectbox(label, options, index=options.index(initial) if initial in options else 0,
                                        format_func=lambda value: labels.get(value, "Choose a Dataset"),
                                        key=f"{key}-{field}")
    if not all(chosen.values()):
        return {}
    try:
        targets, designs = grouped_dataset_inputs.load_records(database, user, chosen)
    except (OSError, PermissionError, ValueError) as exc:
        st.warning(str(exc))
        return {}
    matches = grouped_dataset_inputs.design_matches(targets, designs)
    by_target = {target_id: [] for target_id in targets}
    for design, refs in matches.items():
        for target in refs:
            by_target[target].append(design)
    available = [target for target, candidates in by_target.items() if candidates]
    counts = (sum(len(refs) == 1 for refs in matches.values()),
              sum(len(refs) > 1 for refs in matches.values()), sum(not refs for refs in matches.values()))
    st.caption(f"{counts[0]:,} uniquely matched designs · {counts[1]:,} with several references · {counts[2]:,} without an exact match")
    if not available:
        return {}
    same_datasets = all(saved.get(field) == value for field, value in chosen.items())
    previous = {group["target_id"]: group for group in saved.get("groups", [])} if same_datasets else {}
    auto = [target for target in available if any(len(matches[design]) == 1 for design in by_target[target])]
    scope_key = f"{key}-{chosen['target_dataset_id']}-{chosen['design_dataset_id']}"
    all_targets = st.checkbox("All uniquely matched targets", value=not previous or set(previous) == set(auto),
                              key=f"{scope_key}-all")
    if all_targets:
        selected_targets = auto
        st.caption("Designs with multiple possible references require a target selection.")
    else:
        selected_targets = st.multiselect("Targets", available, default=[target for target in previous if target in available],
                                          format_func=lambda value: targets[value]["name"], key=f"{scope_key}-target-ids")
    groups = []
    selected_set = set(selected_targets)
    for target_id in selected_targets:
        target = targets[target_id]
        previous_group = previous.get(target_id, {})
        possible = by_target[target_id]
        defaults = [design for design in possible if (
            len(matches[design]) == 1 if all_targets else len(selected_set.intersection(matches[design])) == 1)]
        representations = grouped_dataset_inputs.structures(target)
        by_structure = {entry["id"]: entry for entry in representations}
        structure_ids = list(by_structure)
        prior_structure = previous_group.get("structure_id")
        chain_ids = ", ".join(part["chain"] for part in grouped_dataset_inputs.target_chains(target))
        with st.expander(f"{target['name']} · {len(defaults):,} matched designs"):
            structure_id = st.selectbox("Reference structure", structure_ids,
                index=structure_ids.index(prior_structure) if prior_structure in structure_ids else (0 if len(structure_ids) == 1 else None),
                format_func=lambda value, choices=by_structure: choices[value]["label"], key=f"{scope_key}-{target_id}-structure")
            st.caption(f"Reference chains {chain_ids}")
            prior_designs = previous_group.get("design_ids", defaults)
            use_all = st.checkbox("Use all uniquely matched designs for this target", value=set(prior_designs) == set(defaults),
                                  key=f"{scope_key}-{target_id}-all-designs")
            design_ids = defaults if use_all else st.multiselect(
                "Designs", possible, default=[design for design in prior_designs if design in possible],
                format_func=lambda value: designs[value]["name"], key=f"{scope_key}-{target_id}-designs")
            if not structure_id or not design_ids:
                st.info("Choose the reference structure and at least one matched design.")
            else:
                groups.append({"target_id": target_id, "structure_id": structure_id, "design_ids": design_ids})
    if not groups or len(groups) != len(selected_targets):
        return {}
    try:
        selection = grouped_dataset_inputs.normalize({**chosen, "groups": groups})
    except ValueError as exc:
        st.warning(str(exc))
        return {}
    st.caption(f"{len(groups):,} targets and {sum(len(group['design_ids']) for group in groups):,} designs selected for one run.")
    from mn_molecular_design_studio.batching import MAX_PREDICTION_ITEMS

    if any(len(group["design_ids"]) > MAX_PREDICTION_ITEMS for group in groups):
        st.caption("Large target groups are split into prediction batches automatically.")
    return selection

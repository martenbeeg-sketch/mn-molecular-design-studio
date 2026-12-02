"""Read-only projections for imported data and verified project coordinate inputs."""
from __future__ import annotations

import json


SOURCE_LABELS = {
    "imported": "Imported data",
    "project_inputs": "Project inputs",
    "results": "From results",
}
MEMBER_LABELS = {
    "protein": "Protein",
    "protein_protein": "Protein–protein complex",
    "protein_ligand": "Protein–ligand complex",
    "complex": "Other complex",
    "small_molecule": "Small molecule",
    "dna": "DNA",
    "rna": "RNA",
}
COMPLEX_KINDS = ("protein_protein", "protein_ligand", "complex")
INPUT_COORDINATES = """coalesce(json_extract(s.context,'$.database_structure_policy'),'')
    NOT IN ('best_docking_pose','best_prediction','accepted_design')
    AND coalesce(json_extract(s.context,'$.saved_selection'),0) <> 1
"""

# Native inputs are recorded on the representation. A molecule that was used
# as a target can also have predictions, so molecule-level roles are insufficient.
PROJECT_REPRESENTATION = """
    lower(s.format) IN ('pdb','ent','cif','mmcif')
    AND (json_extract(s.context,'$.input_role') IN ('target','receptor','source_structure')
         OR json_extract(s.context,'$.database_structure_policy')='docking_receptor')
    AND json_extract(s.context,'$.structural_reference') IS NOT 0
    AND (coalesce(json_extract(s.context,'$.portable_sha256'),json_extract(s.context,'$.sha256'),
                  json_extract(s.context,'$.content_sha256'),'') <> '' OR instr(s.path,'/molecular_files/') > 0)
    AND instr(lower(s.path),'idr_sequence_carrier')=0
"""
PROJECT_MEMBER = f"""m.type IN ('protein','complex')
    AND EXISTS (SELECT 1 FROM molecule_structures s
      WHERE s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id AND {PROJECT_REPRESENTATION})
"""
COORDINATE_MEMBER_KIND = """CASE
    WHEN m.type IN ('protein','complex') AND EXISTS (
        SELECT 1 FROM molecule_structures s WHERE s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id
          AND json_extract(s.context,'$.coordinate_partner_type')='protein_ligand'
          {representation_scope}
    ) THEN 'protein_ligand'
    WHEN m.type='complex' AND EXISTS (
        SELECT 1 FROM json_each(mm.components) WHERE json_extract(value,'$.type')='protein'
    ) AND EXISTS (
        SELECT 1 FROM json_each(mm.components) WHERE json_extract(value,'$.type')='small_molecule'
    ) THEN 'protein_ligand'
    WHEN m.type='protein' AND json_array_length(mm.components)>1 THEN 'protein_protein'
    ELSE m.type END"""
RESULTS_MEMBER = """EXISTS (
    SELECT 1 FROM molecule_sources src WHERE src.group_id=mm.group_id AND src.molecule_id=mm.molecule_id
      AND (json_extract(src.provenance,'$.type')='explicit_results_selection'
           OR json_extract(src.provenance,'$.saved_selection')=1)
)"""


def recorded_project_inputs(group):
    origin = group.get("origin") or {}
    return (
        group.get("collection_kind") in {"reference", "inputs"} and group.get("import_method") in {"tool_inputs", "agent_inputs"}
    ) or (origin.get("type") == "user" and origin.get("purpose") == "Reusable docking receptors")


def filtered_project_inputs(group):
    return recorded_project_inputs(group) and group.get("import_method") in {"tool_inputs", "agent_inputs"}


def member_kind_sql(*, project_inputs=False):
    return COORDINATE_MEMBER_KIND.format(
        representation_scope=f"AND ({PROJECT_REPRESENTATION})" if project_inputs else "",
    )


def summarize(database, groups, *, project_inputs=False):
    """Count eligible memberships and classify them by molecular composition."""
    if not groups:
        return {}
    kind = member_kind_sql(project_inputs=project_inputs)
    where = f"AND ({PROJECT_MEMBER})" if project_inputs else ""
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT mm.group_id, {kind} AS member_kind, count(*) AS count,
                   sum(CASE WHEN {'0' if project_inputs else RESULTS_MEMBER} THEN 1 ELSE 0 END) AS result_members,
                   max(EXISTS (SELECT 1 FROM molecule_structures s
                      WHERE s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id)) AS has_coordinates
            FROM molecule_members mm JOIN molecules m ON m.id=mm.molecule_id
            WHERE mm.group_id IN (SELECT value FROM json_each(?)) {where}
            GROUP BY mm.group_id, member_kind
        """, (json.dumps(list(groups)),)).fetchall()
    result = {}
    for row in rows:
        summary = result.setdefault(row["group_id"], {"member_kinds": {}, "result_members": 0, "has_coordinates": False})
        summary["member_kinds"][row["member_kind"]] = row["count"]
        summary["result_members"] += row["result_members"]
        summary["has_coordinates"] |= bool(row["has_coordinates"])
    return result


def source_kind(group, summary):
    from mn_molecular_design_studio.datasets import registration

    explicit = registration(group).get("source_kind")
    if explicit in SOURCE_LABELS:
        return explicit
    if recorded_project_inputs(group):
        return "project_inputs"
    if summary.get("result_members"):
        return "results"
    return "imported"


def matches_group_search(connection, group, query):
    """Search group labels and structure/member names within the authorized group."""
    if not query:
        return True
    searchable = " ".join([group["name"], *group.get("name_aliases", []),
                           *map(str, group.get("entity_properties", {}).values())]).casefold()
    terms = [term for term in query.casefold().split() if term not in searchable]
    if not terms:
        return True
    match = """lower(mm.name || ' ' || coalesce(json_extract(mm.metadata,'$.pdb_id'),'') || ' ' ||
        coalesce(json_extract(mm.metadata,'$.target_pdb_id'),'') || ' ' ||
        coalesce(json_extract(s.context,'$.target_pdb_id'),'') || ' ' || coalesce(s.label,'') || ' ' ||
        coalesce(json_extract(s.context,'$.source_filename'),'')) LIKE ?"""
    project_only = filtered_project_inputs(group)
    structure_scope = f"AND ({PROJECT_REPRESENTATION})" if project_only else ""
    if project_only:
        member_scope = "AND s.id IS NOT NULL AND m.type IN ('protein','complex')"
    else:
        member_scope = ""
    return bool(connection.execute(f"""
        SELECT 1 FROM molecule_members mm JOIN molecules m ON m.id=mm.molecule_id
        LEFT JOIN molecule_structures s ON s.group_id=mm.group_id AND s.molecule_id=mm.molecule_id {structure_scope}
        WHERE mm.group_id=? {member_scope} AND {' AND '.join([match] * len(terms))}
        LIMIT 1
    """, [group["id"], *[f"%{term}%" for term in terms]]).fetchone())

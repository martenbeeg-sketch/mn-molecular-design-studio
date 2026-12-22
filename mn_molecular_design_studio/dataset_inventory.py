"""Read-only projections for imported data and verified project coordinate inputs."""
from __future__ import annotations

import json
import re
from pathlib import Path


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
ACCESSION_SEARCH = " || ' ' || ".join(
    f"coalesce(json_extract({column},'$.{key}'),'')" for column, keys in (
        ("s.context", ("pdb_id", "target_pdb_id", "source_pdb_id", "target_reference.pdb_id", "input_version.family")),
        ("mm.metadata", ("pdb_id", "target_pdb_id", "source_pdb_id", "reference_pdb_id")),
    ) for key in keys
)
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


ORIGINS = ("Imported", "PDB structure", "Project input", "Design", "Prediction", "Docking",
           "Preparation", "Analysis", "Saved result")
OUTCOME_ORIGINS = {
    "Design": "Design", "Design validation": "Prediction", "Structure prediction": "Prediction",
    "Cofolding": "Prediction", "Binding/docking": "Docking", "Binding affinity": "Analysis",
    "Analysis": "Analysis", "Preparation": "Preparation",
}


def member_origins_sql(*, saved_results, project_inputs):
    """Use recorded membership and coordinate evidence, never folder names or other memberships."""
    fallback = "Saved result" if saved_results else "Project input" if project_inputs else "Imported"
    return f"""CASE
      WHEN json_type(mm.metadata,'$.dataset_origins')='array'
        AND json_array_length(mm.metadata,'$.dataset_origins')>0 THEN json_extract(mm.metadata,'$.dataset_origins')
      WHEN json_extract(mm.metadata,'$.generating_engine') IS NOT NULL THEN json_array('Design')
      WHEN EXISTS (SELECT 1 FROM molecule_structures s WHERE s.group_id=mm.group_id
        AND s.molecule_id=mm.molecule_id AND (json_type(s.context,'$.preparation_history')='object'
        OR json_extract(s.context,'$.preparation_run_id') IS NOT NULL)) THEN json_array('Preparation')
      WHEN EXISTS (SELECT 1 FROM molecule_structures s WHERE s.group_id=mm.group_id
        AND s.molecule_id=mm.molecule_id AND coalesce(json_extract(s.context,'$.pdb_id'),
        json_extract(s.context,'$.pdb_provenance.pdb_id')) IS NOT NULL) THEN json_array('PDB structure')
      ELSE json_array('{fallback}') END"""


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


def structure_accession(context, metadata):
    """Use recorded coordinate provenance, with member metadata as a fallback."""
    from mn_molecular_design_studio.target_registration import reference_context

    history = context.get("preparation_history")
    steps = history.get("steps", []) if isinstance(history, dict) and history.get("imported_from_bundle") else []
    source_steps = [(step.get("details") or {}) for step in reversed(steps) if isinstance(step, dict)]
    for source in (context, {"pdb_id": (context.get("input_version") or {}).get("family")}, *source_steps,
                   {**metadata, "source_pdb_id": metadata.get("reference_pdb_id") or metadata.get("source_pdb_id")}):
        if not isinstance(source, dict):
            continue
        reference = reference_context(source)["target_reference"]
        if reference["status"] != "unspecified" or (source.get("target_reference") or {}).get("status") == "conflicting":
            return reference["pdb_id"]
    return ""


def imported_preparation_name(context):
    history = context.get("preparation_history")
    filename = context.get("source_filename")
    if isinstance(history, dict) and history.get("imported_from_bundle") and isinstance(filename, str):
        return Path(filename).stem
    return ""


def structure_name(name, accession):
    if not accession:
        return name
    title = re.sub(rf"(?<!\w){re.escape(accession)}(?![A-Za-z0-9])", "", name, flags=re.IGNORECASE)
    title = re.sub(r"\(\s*\)|\[\s*\]", "", title)
    title = " · ".join(part.strip(" -·_:") for part in title.split("·") if part.strip(" -·_:"))
    return f"{accession} · {title}" if title else accession


def structure_title(name, label, context, accession):
    if prepared_name := imported_preparation_name(context):
        return structure_name(prepared_name, accession)
    # Older recovered docking labels were based on collection names. Use the
    # actual target recorded for the exact coordinates when those labels differ.
    if (context.get("pdb_provenance") or {}).get("basis") == "recorded_target_checksum":
        name = " · ".join(part for part in name.split(" · ") if not re.fullmatch(r"[0-9][A-Za-z0-9]{3}", part))
    if name.casefold() in {"content", "receptor", "target"} or re.fullmatch(r"target-[a-f0-9]+", name):
        name = label
    return structure_name(name, accession)


def version_label(context, label):
    """Use one label across the library, selection dialogs and connected inputs."""
    if version := (context.get("input_version") or {}).get("label"):
        return version
    if imported := imported_preparation_name(context):
        return imported
    history = context.get("preparation_history") or {}
    if context.get("derived_from_structure_id") and history:
        summary = (history.get("steps") or [{}])[-1].get("summary")
        if summary:
            return f"Prepared · {summary} · {history['structure_sha256'][:8]}"
    return label


def structure_entries(database, groups, *, member_kinds=(), include_ligands=False):
    """Read coordinate-backed entries from authorized input collections in one query."""
    if not groups:
        return []
    group_ids = [group["id"] for group in groups]
    captured = [group["id"] for group in groups if filtered_project_inputs(group)]
    results = [group["id"] for group in groups if group.get("source_kind") == "results"]
    member_kind = member_kind_sql()
    formats = ("pdb", "ent", "cif", "mmcif", "sdf", "mol", "mol2") if include_ligands else ("pdb", "ent", "cif", "mmcif")
    with database.connection() as connection:
        rows = connection.execute(f"""
            SELECT s.id,s.molecule_id,s.group_id,s.context,s.label,mm.name,mm.metadata
            FROM molecule_structures s JOIN molecule_members mm ON mm.group_id=s.group_id AND mm.molecule_id=s.molecule_id
            JOIN molecules m ON m.id=s.molecule_id
            WHERE s.group_id IN (SELECT value FROM json_each(?))
              AND lower(s.format) IN (SELECT value FROM json_each(?))
              AND (s.group_id IN (SELECT value FROM json_each(?)) OR ({INPUT_COORDINATES}))
              AND (s.group_id NOT IN (SELECT value FROM json_each(?)) OR ({PROJECT_REPRESENTATION}))
              AND (?='[]' OR ({member_kind}) IN (SELECT value FROM json_each(?)))
            ORDER BY s.created_at DESC,s.id
        """, (json.dumps(group_ids), json.dumps(formats), json.dumps(results), json.dumps(captured),
              json.dumps(member_kinds), json.dumps(member_kinds))).fetchall()
    entries = []
    for row in rows:
        context = json.loads(row["context"])
        accession = structure_accession(context, json.loads(row["metadata"]))
        label = version_label(context, row["label"])
        entries.append({"group_id": row["group_id"], "molecule_id": row["molecule_id"], "structure_id": row["id"],
            "accession": accession, "name": structure_title(row["name"], label, context, accession), "version": label,
            "prepared": bool(context.get("preparation_history")),
            "digest": context.get("portable_sha256") or context.get("content_sha256") or context.get("sha256") or row["id"]})
    return entries


def accession_entries(database, group, selected):
    """Keep the chosen file and variants explicitly linked to its accession."""
    entries = {(selected["molecule_id"], selected["digest"]): selected}
    if accession := selected["accession"]:
        for entry in structure_entries(database, [group], include_ligands=True):
            if entry["accession"] == accession:
                entries.setdefault((entry["molecule_id"], entry["digest"]), entry)
    return list(entries.values())


def matches_group_search(connection, group, query):
    """Search group labels and structure/member names within the authorized group."""
    if not query:
        return True
    searchable = " ".join([group["name"], group.get("owner_name", ""), *group.get("name_aliases", []),
                           *map(str, group.get("entity_properties", {}).values())]).casefold()
    terms = [term for term in query.casefold().split() if term not in searchable]
    if not terms:
        return True
    match = f"""lower(mm.name || ' ' || {ACCESSION_SEARCH} || ' ' || coalesce(s.label,'') || ' ' ||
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

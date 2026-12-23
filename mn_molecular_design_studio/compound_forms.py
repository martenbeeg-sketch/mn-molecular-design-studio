"""Preserve the exact docking input independently of the library or aggregate compound."""
import csv
import hashlib
import io
import json
from pathlib import Path


def attempt_forms(folder):
    """Use only the input table belonging to this attempt. Ambiguous IDs cannot be assigned."""
    folder = Path(folder)
    if folder.resolve() != folder.absolute():
        raise ValueError("Unsafe attempt path")
    path = folder / "input/compounds.tsv"
    if not path.is_file():
        path = folder / "artifacts/input/compounds.tsv"
    if not path.is_file():
        return {}
    if path.resolve() != path.absolute():
        raise ValueError("Unsafe input table")
    data = path.read_bytes()
    receipt = {"attempt": folder.name, "input_sha256": hashlib.sha256(data).hexdigest()}
    inputs = folder / "input.json"
    if inputs.is_file() and inputs.resolve() == inputs.absolute():
        artifacts = json.loads(inputs.read_bytes()).get("compound_artifacts") or []
        if len(artifacts) == 1 and isinstance(artifacts[0], dict):
            artifact = artifacts[0]
            meta = artifact.get("metadata") or {}
            receipt.update(selection_id=artifact.get("run_id"), selection_sha256=artifact.get("sha256"),
                           import_id=meta.get("source_compound_run_id"),
                           selection=meta.get("selection_mode"), parent_rule=meta.get("parent_identity"))
    result = {}
    for row in csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t"):
        cid = (row.get("compound_id") or "").strip()
        smiles = (row.get("smiles") or "").strip()
        if not cid or not smiles or cid in result:
            raise ValueError("Missing or repeated compound in docking inputs")
        result[cid] = dict(receipt, compound_id=cid, smiles=smiles)
    if not result:
        raise ValueError("Empty docking input table")
    return result


def score_forms(attempt_dirs, scores):
    """Validate the scored attempts before publishing any pose from the table."""
    tables = {}
    for score in scores:
        attempt = str(score.get("legacy_run_id") or "").strip()
        if attempt not in attempt_dirs:
            continue
        if attempt not in tables:
            tables[attempt] = attempt_forms(attempt_dirs[attempt])
        if tables[attempt] and score.get("compound_id") not in tables[attempt]:
            raise ValueError("The original attempt has no unique input for this compound.")
    return {key: value for key, value in tables.items() if value}


def compare(original, prepared):
    """Describe differences without assigning a parent, neutralizing or guessing stereo."""
    if original == prepared:
        return ["Same SMILES"]
    from rdkit import Chem

    a, b = (Chem.MolFromSmiles(value) for value in (original, prepared))
    if a is None or b is None:
        return ["Structure comparison unavailable"]
    if Chem.MolToSmiles(a) == Chem.MolToSmiles(b):
        return ["Equivalent SMILES"]
    changes = []
    if len(Chem.GetMolFrags(a)) != len(Chem.GetMolFrags(b)):
        changes.append("Fragment count changed")
    if Chem.GetFormalCharge(a) != Chem.GetFormalCharge(b):
        changes.append("Net charge changed")
    if sorted((x.GetSymbol(), x.GetIsotope()) for x in a.GetAtoms() if x.GetIsotope()) != sorted(
            (x.GetSymbol(), x.GetIsotope()) for x in b.GetAtoms() if x.GetIsotope()):
        changes.append("Isotope labels changed")

    def stereo(mol):
        return (sorted(label for _, label in Chem.FindMolChiralCenters(mol, includeUnassigned=True)),
                sorted(str(bond.GetStereo()) for bond in mol.GetBonds() if bond.GetStereo() != Chem.BondStereo.STEREONONE))

    if stereo(a) != stereo(b):
        changes.append("Stereochemistry labels changed")
    return changes or ["Different structures · review both forms"]


def source_member(database, user, owner, project, form):
    """The source dataset has its own visibility. Never resolve a supplier ID across imports."""
    if not form.get("import_id") or not owner or not project:
        return None
    ids = database._visible_ids(user, scope="all", collection="all")
    with database.connection() as conn:
        rows = conn.execute("""
            SELECT g.name,mm.name,mm.components FROM molecule_members mm
            JOIN molecule_groups g ON g.id=mm.group_id
            WHERE g.id IN (SELECT value FROM json_each(?)) AND g.owner_id=? AND g.project_id=?
            AND json_extract(g.origin,'$.source_application')='MN-Ligand'
            AND json_extract(g.origin,'$.source_import_run_id')=?
            AND json_extract(mm.metadata,'$.compound_id')=? LIMIT 2
        """, (json.dumps(ids), owner, project, form["import_id"], form["compound_id"])).fetchall()
    if len(rows) == 1:
        group, name, components = rows[0]
        smiles = [c["smiles"] for c in json.loads(components) if c.get("smiles")]
        if len(smiles) == 1:
            return dict(dataset=group, name=name, smiles=smiles[0])


def dataset_forms(database, user, group_id):
    """Report preparations only from visible results referencing this specific source import."""
    allowed = database._visible_ids(user, scope="all", collection="all")
    if group_id not in allowed:
        raise PermissionError("Dataset is not accessible")
    with database.connection() as conn:
        return [dict(row) for row in conn.execute("""
            SELECT json_extract(o.context,'$.compound_form.compound_id') AS compound,
                   json_extract(o.context,'$.compound_form.smiles') AS smiles,
                   json_extract(o.context,'$.compound_form.selection') AS selection,
                   count(DISTINCT o.namespace) AS engines
              FROM molecule_groups src JOIN molecule_groups g
                ON g.project_id=src.project_id AND g.owner_id=src.owner_id
              JOIN molecule_observations o ON o.group_id=g.id
             WHERE src.id=? AND g.id IN (SELECT value FROM json_each(?))
               AND json_extract(src.origin,'$.source_application')='MN-Ligand'
               AND json_extract(o.context,'$.task_group')='docking'
               AND json_extract(o.context,'$.compound_form.import_id')=json_extract(src.origin,'$.source_import_run_id')
               AND json_extract(o.context,'$.compound_form.compound_id')=json_extract(o.context,'$.row.compound_id')
               AND json_extract(o.context,'$.compound_form.attempt')=json_extract(o.context,'$.legacy_run_id')
             GROUP BY 1,2,3 ORDER BY 1,2,3
        """, (group_id, json.dumps(allowed)))]

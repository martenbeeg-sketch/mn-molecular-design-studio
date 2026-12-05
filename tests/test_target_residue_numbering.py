from hashlib import sha256

import gemmi
import pytest

from mn_molecular_design_studio import molecule_imports
from mn_molecular_design_studio.engine.workflow_engine.workflows.analysis import _collapse_target_chains_for_ipsae
from mn_molecular_design_studio.ligand_pose_contacts import author_contact_csv, contact_diagram_data, pose_atoms, pose_contacts
from mn_molecular_design_studio.md_atom_interactions import build_interaction_diagram
from mn_molecular_design_studio.molecular_database import MolecularDatabase
from mn_molecular_design_studio.target_residue_numbering import (
    author_labels, build_target_residue_numbering, rebind_target_residue_numbering,
)
from mn_molecular_design_studio.target_residue_numbering_database import (
    save_target_residue_numbering, saved_target_residue_numbering,
)


def protein(chain, residues):
    return "".join(f"ATOM  {index:5d}  CA  {name} {chain}{number:4d}{insertion:1s}   "
                   f"{index:8.3f}{0:8.3f}{0:8.3f}  1.00 10.00           C\n"
                   for index, (name, number, insertion) in enumerate(residues, start=1)).encode()


def test_original_ids_survive_trimming_chain_rename_and_mmcif():
    reference = protein("A", [("ALA", -4, ""), ("THR", -3, ""), ("SER", 277, "A"), ("GLY", 310, "")])
    ref_cif = gemmi.read_pdb_string(reference).make_mmcif_document().as_string().encode()
    prepared = protein("B", [("THR", 10, ""), ("SER", 11, ""), ("GLY", 12, "")])
    mapping = build_target_residue_numbering(prepared, "prepared.pdb", ref_cif, "original.cif", {"B": "A"},
                                             reference_label="Author structure")
    assert author_labels(mapping, sha256(prepared).hexdigest()) == {
        "B:10:THR": "A:-3:THR", "B:11:SER": "A:277A:SER", "B:12:GLY": "A:310:GLY",
    }
    changed = prepared.replace(b" 10.00", b" 20.00")
    copied = rebind_target_residue_numbering(mapping, prepared, "prepared.pdb", changed, "changed.pdb")
    assert copied["model_sha256"] == sha256(changed).hexdigest()
    assert copied["residues"] == mapping["residues"]
    with pytest.raises(ValueError, match="different coordinates"):
        author_labels(mapping, sha256(changed).hexdigest())
    reordered = protein("B", [("THR", 9, ""), ("SER", 10, ""), ("GLY", 11, "")])
    with pytest.raises(ValueError, match="changed mapped residue IDs"):
        rebind_target_residue_numbering(mapping, prepared, "prepared.pdb", reordered, "changed.pdb")


def test_internal_deletion_needs_unique_sequence_evidence():
    model = protein("A", [("ALA", 1, ""), ("SER", 2, "")])
    reference = protein("R", [("ALA", 9, ""), ("THR", 10, ""), ("SER", 24, "")])
    mapping = build_target_residue_numbering(model, "model.pdb", reference, "target.pdb", {"A": "R"},
                                             reference_label="Target")
    assert mapping["residues"]["A:2:SER"] == "R:24:SER"
    repeat = reference + protein("R", [("SER", 34, "")])
    with pytest.raises(ValueError, match="ambiguous"):
        build_target_residue_numbering(model, "model.pdb", repeat, "target.pdb", {"A": "R"}, reference_label="Target")


def test_author_diagram_labels_keep_native_viewer_selections_and_raw_csv():
    receptor = protein("B", [("SER", 11, "")])
    ligand = b"HETATM   29  O4  LIG L   1       3.100   0.000   0.000  1.00 10.00           O\n"
    pairs = ("interaction,protein_residue,protein_atom,ligand_atom,minimum_distance_angstrom,evidence\n"
             "hydrogen_bond,B:11:SER,CA,O4,2.1,distance_only\n")
    labels = {"B:11:SER": "A:277A:SER"}
    contacts = pose_contacts("native_ligand_interactions", pairs, pose_atoms((receptor + ligand).decode()))
    diagram = build_interaction_diagram(contact_diagram_data(contacts), minimum_occupancy=0, residue_labels=labels)
    assert "A:277A:SER" in diagram.svg
    assert diagram.nodes[0][0] == "B:11:SER"
    output = author_contact_csv("native_ligand_interactions", pairs, labels, "Author", "a" * 64)
    assert "hydrogen_bond,B:11:SER,CA,O4,2.1,distance_only,B:11:SER,A:277A:SER,Author," in output


def test_dataset_mapping_is_saved_and_respects_reference_access(tmp_path, monkeypatch):
    monkeypatch.setenv("MN_MOLECULAR_DESIGN_STUDIO_APP_HOME", str(tmp_path))
    database = MolecularDatabase(tmp_path / "database")
    user = {"id": "a" * 32, "role": "user"}
    reference = protein("A", [("ALA", 273, ""), ("SER", 277, "A"), ("GLY", 279, "")])
    model = protein("B", [("SER", 1, ""), ("GLY", 2, "")])
    imported = database.import_records(user, molecule_imports.parse_structure(reference, "reference.pdb"))
    entry = database.list_molecules(user, molecule_ids=imported["molecule_ids"], collection="all")["items"][0]
    structure = entry["representations"][0]
    mapping = save_target_residue_numbering(database, user, structure_id=structure["id"], model=model,
                                            model_filename="model.pdb", chain_pairs={"B": "A"},
                                            reference_label="Original target")
    digest = sha256(model).hexdigest()
    assert mapping == saved_target_residue_numbering(database, user, digest)
    assert mapping["residues"]["B:1:SER"] == "A:277A:SER"
    assert saved_target_residue_numbering(database, user, sha256(model + b"END\n").hexdigest()) is None
    assert saved_target_residue_numbering(database, {"id": "b" * 32, "role": "user"}, digest) is None


def test_ipsae_target_group_retains_original_scoring_ids(tmp_path):
    from json import loads

    path = tmp_path / "input.pdb"
    path.write_bytes(protein("A", [("ALA", 45, "")]) + protein("B", [("SER", 277, "A")])
                     + protein("C", [("GLY", -2, "")]))
    scored = _collapse_target_chains_for_ipsae(path, binder_chain="A", target_chains=["B", "C"])
    sidecar = loads(scored.with_suffix(".residue_numbering.json").read_text())
    assert sidecar["scoring_to_input"] == {"B:1A:SER": "B:277A:SER", "B:2:GLY": "C:-2:GLY"}
    assert sidecar["model_sha256"] == sha256(scored.read_bytes()).hexdigest()
    assert sidecar["input_sha256"] == sha256(path.read_bytes()).hexdigest()


def test_refolding_role_normalization_records_engine_ids(tmp_path):
    from json import loads

    from mn_molecular_design_studio.engine.workflow_engine.workflows.refolding import normalize_candidate_structure_roles

    model = tmp_path / "engine.pdb"
    model.write_bytes(protein("X", [("ALA", 3, "")])
                      + protein("Y", [("SER", 277, "A"), ("THR", 280, "")]))
    normalized, _, target_chains, _ = normalize_candidate_structure_roles(
        structure_path=model, output_dir=tmp_path, safe_id="sample",
        binder_source_chains=["X"], target_source_chains=["Y"],
    )
    out_chain, = target_chains
    evidence = loads(normalized.with_suffix(".role_normalization.json").read_text())
    assert evidence["target_residue_mapping_to_engine"] == {
        f"{out_chain}:1:SER": "Y:277A:SER", f"{out_chain}:2:THR": "Y:280:THR",
    }
    assert evidence["engine_structure_sha256"] == sha256(model.read_bytes()).hexdigest()
    assert evidence["normalized_structure_sha256"] == sha256(normalized.read_bytes()).hexdigest()


def test_pipeline_target_mapping_reaches_a_model_with_disjoint_fragments(tmp_path):
    import json
    from mn_molecular_design_studio.engine.workflow_engine.core.candidates import write_candidates

    original = protein("A", [("ALA", 150, ""), ("SER", 153, "A"), ("THR", 160, ""), ("GLY", 170, "")])
    prepared = protein("T", [("ALA", 1, ""), ("SER", 2, ""), ("THR", 3, ""), ("GLY", 4, "")])
    target = tmp_path / "target.pdb"
    target.write_bytes(prepared)
    model = tmp_path / "predicted.pdb"
    model.write_bytes(protein("X", [("TYR", 1, "")]) + protein("R", [("ALA", 1, ""), ("SER", 2, "")])
                      + protein("S", [("THR", 1, ""), ("GLY", 2, "")]))
    verification = build_target_residue_numbering(prepared, target.name, original, "original.pdb",
                                                  {"T": "A"}, reference_label="Verified Dataset")
    (tmp_path / "metadata.json").write_text(json.dumps({"target_residue_numbering": verification}))
    output, = write_candidates(tmp_path, "prediction", [{
        "candidate_id": "verified-fragments", "complex_pdb": str(model), "target_pdb": str(target),
        "binder_chains": ["X"], "target_chains": ["R", "S"], "binder_sequence": "Y",
    }])
    mapping = output["raw_metadata"]["target_residue_numbering"]
    assert author_labels(mapping, sha256(model.read_bytes()).hexdigest()) == {
        "R:1:ALA": "A:150:ALA", "R:2:SER": "A:153A:SER",
        "S:1:THR": "A:160:THR", "S:2:GLY": "A:170:GLY",
    }


def test_overlapping_fragments_and_identical_chains_need_explicit_evidence(tmp_path):
    from mn_molecular_design_studio.target_residue_numbering import map_to_verified_target

    parent = tmp_path / "target.pdb"
    parent.write_bytes(protein("A", [("SER", 10, ""), ("THR", 11, "")])
                       + protein("B", [("SER", 20, ""), ("THR", 21, "")]))
    model = parent.with_name("derived.pdb")
    model.write_bytes(protein("C", [("SER", 1, ""), ("THR", 2, "")])
                      + protein("D", [("SER", 3, ""), ("THR", 4, "")]))
    content = parent.read_bytes()
    source = build_target_residue_numbering(content, parent.name, content, parent.name,
                                             {"A": "A", "B": "B"}, reference_label="Original target")
    with pytest.raises(ValueError, match="no unique sequence correspondence"):
        map_to_verified_target(model, parent, source, model_chains=["C", "D"])
    with pytest.raises(ValueError, match="overlap"):
        map_to_verified_target(model, parent, source, chain_pairs={"C": "A", "D": "A"})
    explicit = map_to_verified_target(model, parent, source, chain_pairs={"C": "B", "D": "A"})
    assert explicit["residues"]["C:1:SER"] == "B:20:SER"


def test_md_target_projection_uses_exact_legacy_axis(tmp_path):
    from mn_molecular_design_studio.md_target_numbering import md_residue_mapping, project_saved_md_labels

    model = protein("B", [("SER", 21, ""), ("THR", 22, "")])
    original = protein("A", [("SER", 277, "A"), ("THR", 278, "")])
    path = tmp_path / "model.pdb"
    path.write_bytes(model)
    numbering = build_target_residue_numbering(model, path.name, original, "reference.pdb", {"B": "A"},
                                              reference_label="Deposited target")
    ordered = md_residue_mapping(path, numbering)
    assert ordered["residues"][0]["native_residue_number"] == 277
    assert ordered["residues"][0]["native_insertion_code"] == "A"
    report = {"rmsf": {"residues": ["SER21 · chain B", "THR22 · chain B"], "values": [0.2, 0.3]}}
    projected = project_saved_md_labels(report, numbering)
    assert projected["rmsf"] == {"residues": ["SER277A · chain A", "THR278 · chain A"], "values": [0.2, 0.3]}
    assert project_saved_md_labels(projected, numbering) is projected
    unrelated = {"rmsf": {"residues": ["SER1 · chain B", "THR2 · chain B"]}}
    assert project_saved_md_labels(unrelated, numbering) is unrelated


def test_numbered_sequence_range_requires_exact_snapshot_sequence():
    from mn_molecular_design_studio.target_residue_numbering import build_sequence_numbering

    model = protein("A", [("SER", 1, ""), ("THR", 2, "")])
    with pytest.raises(ValueError, match="carrier sequence"):
        build_sequence_numbering(model, "model.pdb", chain="A", start=214, sequence="TS",
                                 reference_label="Recorded range", provenance="input manifest")
    recorded = build_sequence_numbering(model, "model.pdb", chain="A", start=214, sequence="ST",
                                        reference_label="Recorded range", provenance="input manifest")
    assert recorded["residues"]["A:1:SER"] == "A:214:SER"
    assert recorded["reference_kind"] == "sequence_range"

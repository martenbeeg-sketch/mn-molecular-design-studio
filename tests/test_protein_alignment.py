"""Synthetic display fixtures for the saved-model alignment modes."""
from copy import deepcopy

import gemmi
import pytest

from mn_molecular_design_studio.protein_alignment import aligned_models, read_chains
from mn_molecular_design_studio.protein_comparison import comparison_document, display_coordinates


def _model(letters, *, rotated=False, missing=(), linear=False):
    lines = []
    for i, letter in enumerate(letters):
        x, y, z = (i, 0, 0) if linear else (i, i % 2, i % 3)
        if rotated:
            x, y, z = -y + 3, x + 7, z - 11
        name = gemmi.expand_one_letter_sequence(letter, gemmi.ResidueKind.AA)[0]
        atom = "N" if i in missing else "CA"
        number = i + (30 if rotated else 1)
        insertion = "B" if i == 2 else " "
        lines.append(f"ATOM  {i+1:5d} {atom:^4s} {name:3s} A{number:4d}{insertion}   "
                     f"{x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{10.:6.2f}          {atom[0]:>2s}")
    return {"pdb": display_coordinates("\n".join(lines).encode()), "name": "Test"}


def _aligned(models, ref=0, overlay=True):
    chains = [next(iter(read_chains(model).items()), ("", [])) for model in models]
    return aligned_models(models, chains, ref, overlay=overlay)


def test_rotated_copy_uses_known_pairs_and_preserves_input():
    originals = [_model("ACDEFG"), _model("ACDEFG", rotated=True, missing=(1,))]
    before = deepcopy(originals)
    for i in [0, 1]:
        models = _aligned(originals, i)["models"]
        assert models[i]["pdb"] == originals[i]["pdb"]
        assert models[1-i]["rmsd"] == pytest.approx(0, abs=1.e-6)
        assert models[1-i]["pairs"] == 5
        assert models[1]["sites"][1]["ca"] is None
        assert models[1]["sites"][2]["label"].endswith("32B")
        assert [s.xyz for s in read_chains(models[0])["A"] if s.ca != 2] == [
            s.xyz for s in read_chains(models[1])["A"] if s.ca is not None]
    assert before == originals


def test_reference_insertions_keep_gaps_and_link_exact_residues():
    models = [_model("ACDEFG"), _model("ACEFG"), _model("ACWDEFG"), {"pdb":""}]
    data = _aligned(models, overlay=False)
    sequences = ["".join(row["sites"][i]["aa"] if i is not None else "-" for i in row["columns"])
                 for row in data["models"]]
    assert sequences == ["AC-DEFG", "AC--EFG", "ACWDEFG", "-------"]
    assert [row["pdb"] for row in data["models"]] == [row["pdb"] for row in models]
    data["models"][0]["name"] = "</script><script>unexpected()</script>"
    html = comparison_document(data)
    assert 'id="sequence"' in html and "<script>unexpected()" not in html


def test_short_and_degenerate_fits_are_not_rendered_as_aligned():
    reference = _model("ACDEF")
    aligned = _aligned([reference, _model("AC"), _model("ACDEF", linear=True)])
    for item in aligned["models"][1:]:
        assert item["error"] and item["sites"] and not item["pdb"] and "rmsd" not in item
    with pytest.raises(ValueError, match="reference"):
        _aligned([{"pdb": ""}, reference])


def test_mmcif_chain_name_survives_viewer_renumbering():
    st = gemmi.read_pdb_string(_model("ACDEF")["pdb"])
    st[0][0].name = "long-chain"
    st.setup_entities()
    original = {}
    content = st.make_mmcif_document().as_string().encode()
    pdb = display_coordinates(content, chain_names=original)
    sites = read_chains({"pdb": pdb, "chain_names": original})["long-chain"]
    assert sites[0].label == "long-chain · ALA 1"
    assert sites[2].ca in sites[2].serials

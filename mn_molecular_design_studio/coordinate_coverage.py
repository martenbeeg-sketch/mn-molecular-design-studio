"""Coordinate coverage for structure import review and the structure preview API."""
from __future__ import annotations

from bisect import bisect_right
from collections import defaultdict
from itertools import pairwise
from pathlib import Path

from Bio.PDB.Polypeptide import is_aa, is_nucleic
from Bio.SeqUtils import seq1


MAX_PREVIEW_BYTES = 50_000_000


def _residue_code(name):
    code = seq1(name)
    return code if len(code) == 1 else "X"


def _cif_annotations(metadata, model_number):
    prefix = "_pdbx_unobs_or_zero_occ_residues."
    count = len(metadata.get(prefix + "id", ()))
    columns = ("auth_asym_id", "auth_seq_id", "PDB_ins_code", "PDB_model_num", "polymer_flag", "occupancy_flag", "auth_comp_id")
    for chain, number, insertion, model, polymer, occupancy, residue in zip(
        *(metadata.get(prefix + column, ["?"] * count) for column in columns), strict=True
    ):
        if polymer != "Y" or model not in {str(model_number), ".", "?"} or occupancy not in {"0", "1"}:
            continue
        try:
            position = (int(number), "" if insertion in {".", "?"} else insertion)
        except ValueError:
            continue
        yield "_" if chain in {".", "?"} else chain, position, (
            "unobserved" if occupancy == "1" else "zero_occupancy"), _residue_code(residue)


def _pdb_annotations(metadata, model_number):
    for row in metadata.get("missing_residues", ()):
        if row["model"] in {None, model_number}:
            yield row["chain"], (row["ssseq"], row["insertion"] or ""), "unobserved", _residue_code(row["res_name"])


def deposition_sites(metadata, filename, model_number):
    """Sparse deposited sites that a chain/model export would otherwise lose."""
    if Path(filename).suffix.lower() in {".cif", ".mmcif"}:
        return _cif_annotations(metadata, model_number)
    return _pdb_annotations(metadata, model_number)


def _position(first, last, bounds):
    if bounds is None:
        return "undetermined"
    if last < bounds[0]:
        return "before_observed"
    if first > bounds[1]:
        return "after_observed"
    return "internal"


def _segment(chain, first, last, count, kind, position, source):
    return {"chain": chain, "first": f"{first[0]}{first[1]}", "last": f"{last[0]}{last[1]}",
            "count": count, "kind": kind, "position": position, "source": source}


def _annotated_segments(chain, records, observed):
    bounds = (min(observed), max(observed)) if observed else None
    groups = []
    for site, (kind, source, code) in sorted(records.items()):
        if groups:
            first, last, previous_kind, previous_source, sequence = groups[-1]
            if (kind, source) == (previous_kind, previous_source) and not (site[1] or last[1]) and site[0] == last[0] + 1:
                groups[-1] = (first, site, kind, source, sequence + code)
                continue
        groups.append((site, site, kind, source, code))
    return [{**_segment(chain, first, last, len(sequence), kind, _position(first, last, bounds), source),
             "sequence": sequence if "X" not in sequence else ""}
            for first, last, kind, source, sequence in groups]


def inspect_coordinate_coverage(data: bytes, filename: str, *, annotation_source=None, ranges=None):
    """Report first-model coverage by author residue number using the original file."""
    from mn_molecular_design_studio.molecule_imports import read_coordinate_file

    structure, metadata = read_coordinate_file(data, filename)
    return model_coverage(structure, metadata, filename, annotation_source=annotation_source, ranges=ranges)


def model_coverage(structure, metadata, filename, *, annotation_source=None, ranges=None, deposited=None):
    """Reuse an already parsed model for the more detailed Datasets inspection."""
    from mn_molecular_design_studio.molecule_imports import read_coordinate_file

    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError("No coordinate models were found.")
    number = model.serial_num or 1
    source_name = filename
    observed, records = defaultdict(set), defaultdict(dict)
    for chain in model:
        chain_id = chain.id.strip() or "_"
        for residue in chain:
            if not (is_aa(residue) or is_nucleic(residue)):
                continue
            site = (residue.id[1], residue.id[2].strip())
            if all(atom.occupancy == 0 for atom in residue.get_unpacked_list()):
                records[chain_id][site] = ("zero_occupancy", "Atom occupancies", _residue_code(residue.resname))
            else:
                observed[chain_id].add(site)

    annotation_number = number
    if annotation_source is not None:
        source_data, source_name = annotation_source
        source_structure, metadata = read_coordinate_file(source_data, source_name)
        annotation_number = next(source_structure.get_models()).serial_num or 1
    cif = Path(source_name).suffix.lower() in {".cif", ".mmcif"}
    annotations = deposited or deposition_sites(metadata, source_name, annotation_number)
    source = "mmCIF deposition" if cif else "PDB REMARK 465"
    for chain, position, kind, code in annotations:
        site = tuple(position)
        if ranges is not None:
            if chain not in ranges:
                continue
            intervals = ranges[chain]
            if intervals is not None and not any(first <= site[0] <= last for first, last in intervals):
                continue
        if site not in observed.get(chain, ()):
            records[chain][site] = (kind, source, code)

    result = {"model_number": number, "chains": [], "segments": []}
    for chain in sorted(observed.keys() | records.keys()):
        observed_sites, annotated_sites = observed[chain], records[chain]
        result["chains"].append({"chain": chain, "observed_count": len(observed_sites)})
        result["segments"].extend(_annotated_segments(chain, annotated_sites, observed_sites))
        annotated_numbers = sorted({site[0] for site in annotated_sites})
        for left, right in pairwise(sorted({site[0] for site in observed_sites})):
            # A user-requested cut between separate retained spans is intentional.
            intervals = ranges.get(chain) if ranges else None
            if intervals and not any(first <= left and right <= last for first, last in intervals):
                continue
            if right <= left + 1:
                continue
            index = bisect_right(annotated_numbers, left)
            if index < len(annotated_numbers) and annotated_numbers[index] < right:
                continue
            result["segments"].append(_segment(chain, (left + 1, ""), (right - 1, ""), None,
                                               "numbering_jump", "internal", "Coordinate numbering"))
    return result


def select_coverage_chains(report, chains):
    if chains is None:
        return report
    keep = set(chains)
    return {**report, "chains": [row for row in report["chains"] if row["chain"] in keep],
            "segments": [row for row in report["segments"] if row["chain"] in keep]}


def expected_sequence_coverage(data, filename, expected_sequences):
    """Count aligned positions in the intended sequence, independent of author numbering."""
    from mn_molecular_design_studio.design_validation import protein_chains, residue_pairs, sequence
    from mn_molecular_design_studio.molecule_imports import read_coordinate_structure

    if not expected_sequences:
        return []
    chains = protein_chains(read_coordinate_structure(data, filename))
    coverage = []
    for chain, expected in expected_sequences.items():
        residues = chains.get(chain) or chains.get(" " if chain == "_" else chain)
        if not residues:
            continue
        observed = sequence(residues)
        pairs = residue_pairs(expected, observed)
        identical = sum(expected[i] == observed[j] for i, j in pairs)
        aligned = len(pairs)
        if not aligned or identical / aligned < 0.8:
            raise ValueError(f"The expected sequence for chain {chain} does not match the selected coordinates.")
        coverage.append({"chain": chain, "expected": len(expected), "mapped": aligned, "identical": identical})
    return coverage

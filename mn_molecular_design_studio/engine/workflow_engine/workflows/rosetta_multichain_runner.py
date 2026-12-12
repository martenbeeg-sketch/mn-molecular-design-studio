"""Run the installed Rosetta scorer on intact multi-chain targets."""

import json
import sys
from pathlib import Path


def _hotspots(pdb_file, binder_chain, target_chains, cutoff=4.0):
    import compute_rosetta_metrics as scorer

    binder = {}
    target = []
    for chain in target_chains:
        binder.update(scorer._hotspots_dict(pdb_file, binder_chain, chain, cutoff))
        contacts = scorer._hotspots_dict(pdb_file, chain, binder_chain, cutoff)
        chain_label = f"@{chain}" if len(target_chains) > 1 else ""
        target.extend(f"{contacts[number]}{chain_label}" for number in sorted(contacts))
    return ":".join(binder[number] for number in sorted(binder)), ":".join(target)


def _process_candidate(pdb_file, relaxed_dir, binder_chain, _):
    pdb_id = Path(pdb_file).stem
    target_chains = _target_groups[pdb_id]
    design_id, result = _native_process_one(pdb_file, relaxed_dir, binder_chain, target_chains)
    if len(target_chains) > 1:
        # The upstream buried-unsatisfied filter uses fixed jump 1, which
        # does not necessarily separate the binder from a multichain target.
        for key in ("rosetta_interface_unsat_hbonds", "rosetta_interface_delta_unsat_hbonds_percentage"):
            result["metrics"].pop(key, None)
    return design_id, result


def _run(scoring_script, target_groups_path):
    sys.path.insert(0, str(Path(scoring_script).parent))
    import compute_rosetta_metrics as scorer

    # Forked workers inherit the explicit target groups and scoring routine.
    global _target_groups, _native_process_one
    _target_groups = json.loads(Path(target_groups_path).read_text())
    _native_process_one = scorer.process_one
    scorer.compute_interface_hotspots = _hotspots
    scorer.process_one = _process_candidate
    scorer.main()


if __name__ == "__main__":
    _run(sys.argv.pop(1), sys.argv.pop(1))

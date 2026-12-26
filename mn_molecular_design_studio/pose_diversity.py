"""Select chemically diverse poses without rebuilding or changing their source chemistry."""
from __future__ import annotations

from collections import Counter


def select(rows, params):
    """Use the same feature Morgan fingerprints and greedy leaders as screening Results."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    from .docked_pose_shortlist import score

    generator = rdFingerprintGenerator.GetMorganGenerator(
        radius=2, fpSize=1024, includeChirality=True,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen())
    field = params["ranking_metric"].strip()
    candidates = []
    identities = {}
    conflicts = set()
    for i, row in enumerate(rows):
        meta = row["raw_metadata"]
        compound = meta.get("compound_id")
        smiles = meta.get("ligand_smiles")
        value = score(row["metrics"].get(field)) if field else i
        molecule = Chem.MolFromSmiles(smiles) if compound and isinstance(smiles, str) and smiles else None
        fingerprint = None
        if molecule is not None and molecule.GetNumHeavyAtoms():
            key = Chem.MolToSmiles(molecule)
            if identities.setdefault(compound, key) != key:
                conflicts.add(compound)
            fingerprint = generator.GetFingerprint(molecule)
        candidates.append((value, row, compound, fingerprint))
    if field:
        def rank_key(item):
            value, row, _, _ = item
            energy = score(row["metrics"].get("rosetta_ligand_interface_reu")) if params.get("energy_tiebreak") else None
            return (value is None, -(value or 0) if params["higher_is_better"] else (value or 0),
                    energy is None, energy or 0.)

        candidates.sort(key=rank_key)
    leaders, names = [], []
    counts = Counter()
    seen = set()
    for value, row, compound, fp in candidates:
        metrics = {}
        if fp is None or compound in conflicts or value is None:
            port = "unresolved"
            reason = "Missing score or missing, invalid or conflicting compound identity"
        elif identities[compound] in seen:
            port, reason = "fail", "A higher ranked pose already represents this compound"
        else:
            seen.add(identities[compound])
            similarities = DataStructs.BulkTanimotoSimilarity(fp, leaders)
            cluster = next((i for i, s in enumerate(similarities) if s >= params["similarity_threshold"]), None)
            if cluster is None and len(leaders) < params["cluster_limit"]:
                cluster = len(leaders)
                leaders.append(fp)
                names.append(compound)
                similarities.append(1.)
            if cluster is None:
                port, reason = "fail", "Cluster limit reached"
            else:
                counts[cluster] += 1
                metrics.update(tanimoto_cluster=cluster + 1, tanimoto_similarity=similarities[cluster],
                               tanimoto_member_rank=counts[cluster], tanimoto_leader=names[cluster])
                if counts[cluster] <= params["members_per_cluster"]:
                    port, reason = "out", "Selected within cluster"
                else:
                    port, reason = "fail", "Cluster already represented"
        decision = {"selected": port == "out", "status": "pass" if port == "out" else port,
                    "routed_to": port, "reasons": [reason]}
        meta = dict(row["raw_metadata"])
        if previous := meta.get("selection"):
            meta["prior_selections"] = [*meta.get("prior_selections", []), previous]
        meta["selection"] = decision
        yield {**row, "metrics": {**row["metrics"], **metrics}, "raw_metadata": meta}

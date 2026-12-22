"""Intersect the registered tiles and nodes with the input adapters we can populate."""
from __future__ import annotations

from dataclasses import dataclass

from . import docking_preparations, quality_tools
from .bound_docking import is_bound_pose
from .md_repetition import MD_WORKFLOWS


NODES = {"structure": "structure_set_input", "protein": "sequence_set_input",
         "small_molecule": "compound_set_input"}


@dataclass(frozen=True)
class Menu:
    workflows: dict[str, str]
    nodes: frozenset[str]

    @classmethod
    def registered(cls, tiles, nodes):
        workflows = {}
        for tile in tiles:
            title = tile["display_title"]
            for workflow in tile["workflow_ids"]:
                workflows[workflow] = title
            if tile.get("optimized_engine") == "boltz2":
                workflows["boltz2"] = title
        return cls(workflows, frozenset(nodes))

    def collection(self, counts, *, source_receptor=False):
        """A dataset may expose multiple input types for the same member."""
        docking = {k: v for k, v in self.workflows.items() if k in docking_preparations.WORKFLOWS}
        boltz = {k: v for k, v in self.workflows.items() if k == "boltz2"}
        compounds = {k: v for k, v in self.workflows.items() if k == "ligand.affinity.nesso"}
        tools = {}
        if counts.get("small_molecule"):
            tools["small_molecule"] = {**docking, **compounds, **boltz}
        if counts.get("protein"):
            tools["protein"] = boltz
        if counts.get("structure") and not source_receptor:
            tools["structure"] = {k + ":receptor": v for k, v in docking.items()}
        allowed = {}
        for kind, count in counts.items():
            node = "target" if kind == "structure" and count == 1 else NODES[kind]
            if count and node in self.nodes:
                allowed[kind] = node
        return {k: actions for k, actions in tools.items() if actions}, allowed

    def records(self, records):
        """Checked records must all be usable. Never silently narrow a selection."""
        from .dataset_structure_input import COORDINATE_FORMATS

        if not records:
            raise ValueError("Select one or more records first.")
        count = len(records)
        components = [r["components"] for r in records]
        compounds = all(len(c) == 1 and c[0].get("type") == "small_molecule" and c[0].get("smiles")
                        for c in components)
        chains = [[c for c in group if c["type"] == "protein"] for group in components]
        proteins = all(ch and all(c.get("sequence") for c in ch) for ch in chains)
        ligands = all(sum(c["type"] == "small_molecule" and bool(c.get("smiles"))
                          for c in group) == 1 for group in components)
        files = [r.get("structures", []) for r in records]
        exact = all(len(rows) == 1 for rows in files)
        coordinates = proteins and all(files) and all(
            f["format"] in COORDINATE_FORMATS and f.get("context", {}).get("structural_reference") is not False
            for rows in files for f in rows)
        multiple = any(len(rows) > 1 for rows in files)
        poses = exact and ligands and (coordinates or all(is_bound_pose(rows[0]) for rows in files))
        counts = {}
        if compounds:
            counts["small_molecule"] = count
        if proteins:
            counts["protein"] = count
        if coordinates:
            counts["structure"] = sum(map(len, files))
        tools, nodes = self.collection(counts)
        actions, pipelines = {}, {}
        if compounds:
            actions.update(tools.get("small_molecule", {}))
        if "boltz2" in self.workflows and all(components):
            actions["boltz2"] = self.workflows["boltz2"]
        if count == 1 and exact:
            if is_bound_pose(files[0][0]):
                actions.update({k: v + " · bound pose" for k, v in self.workflows.items() if k in MD_WORKFLOWS})
            actions.update({k: v + " · receptor" for k, v in tools.get("structure", {}).items()})
        if "small_molecule" in nodes:
            pipelines["compounds-input"] = "Compounds · SMILES"
        if "structure" in nodes:
            pipelines["structure-input"] = "Target structure" if counts["structure"] == 1 else "Structures"
        if "protein" in nodes:
            pipelines["sequence-input"] = "Protein sequences"
        if {"molecule_source", "results"} <= self.nodes:
            if proteins and not multiple and (not any(files) or coordinates):
                pipelines["pipeline"] = "Protein candidates"
            if poses:
                pipelines["ligand-pose-pipeline"] = "Saved ligand poses"
        accepts = {"sequence": proteins, "structure": coordinates and exact,
                   "interface": coordinates and exact and all(len(ch) > 1 for ch in chains),
                   "ligand": poses}
        methods = {k: profile["name"] for k, profile in quality_tools.WORKFLOWS.items()
                   if k in self.workflows and accepts.get(profile["kind"])}
        hint = ""
        if multiple:
            hint = "For a receptor or coordinate analysis, retain one version per molecule."
        elif proteins and not coordinates:
            hint = "Structure analysis needs a PDB or mmCIF file for each protein."
        elif ligands and not poses:
            hint = "For interaction analysis, select a saved pose with its receptor."
        return Routes(actions, pipelines, methods, hint)


@dataclass(frozen=True)
class Routes:
    tools: dict
    pipelines: dict
    analyses: dict
    hint: str = ""

    def unavailable(self, *, save=False, project=True, analysis_reason=""):
        reasons = {}
        for key, choices, missing in (
            ("tool", self.tools, "No tool in your menu can open these inputs directly."),
            ("pipeline", self.pipelines, "Your menu has no compatible input node for this selection."),
            ("analysis", self.analyses, analysis_reason or "No analysis in your menu accepts all selected records."),
        ):
            reasons[key] = ("" if choices else missing) if project else "Create or join a writable project first."
        if save:
            reasons["save"] = ""
        return reasons

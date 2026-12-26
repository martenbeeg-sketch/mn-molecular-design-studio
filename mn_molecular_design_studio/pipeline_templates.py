"""Pipeline library entries derived from the same graphs that open in the editor."""
from __future__ import annotations

from dataclasses import dataclass

from . import pipeline_graph as graphs


@dataclass(frozen=True)
class Template:
    key: str
    name: str
    description: str
    graph: dict
    origin: str
    group: str = ""
    revision: str = ""
    mine: bool = False

    @property
    def sources(self):
        incoming = {edge["target"] for edge in self.graph["edges"] if not edge.get("loop_back")}
        return [node for node in self.graph["nodes"] if node["id"] not in incoming]

    @property
    def topics(self):
        categories = {graphs.NODE_CATALOG[node["data"]["kind"]]["category"] for node in self.graph["nodes"]}
        topics = set()
        kinds = {node["data"]["kind"] for node in self.graph["nodes"]}
        if "md_source" in kinds or "tile_complex_prepare" in kinds or categories & {"Molecular dynamics", "Conformational sampling"}:
            topics.add("MD")
        if kinds & {"docked_pose_source", "compound_set_input", "posebusters", "plip", "native_ligand_interactions",
                    "tile_complex_prepare", "tile_md_openmm", "tile_md_gromacs"} or categories & {
            "Docking", "Ligand generation", "Active learning", "Ligand library",
        }:
            topics.add("Small molecules")
        if self.group or kinds & {"sequence_clustering", "foldseek", "structure_set_input"} or categories & {
            "Design pipeline", "Design engine", "Structure prediction", "Sequence design", "Antibody and peptide design",
        }:
            topics.add("Proteins")
        if not topics or categories & {"Analysis", "Antibody analysis"} or any(
            node["data"]["kind"] in {"md_source", "docked_pose_source", "run_source"} for node in self.sources
        ):
            topics.add("Analysis")
        return topics

    @property
    def level(self):
        count = len(self.graph["nodes"])
        if count > 7 or any(edge.get("loop_back") for edge in self.graph["edges"]):
            return "Advanced"
        return "Simple" if count <= 3 and len(self.sources) == 1 else "Intermediate"

    def matches(self, query, topic="All"):
        if topic != "All" and topic not in self.topics:
            return False
        terms = [self.name, self.key, self.description, self.origin, self.group, *self.topics]
        for node in self.graph["nodes"]:
            data = node["data"]
            terms.extend((data["kind"], data["label"], graphs.NODE_CATALOG[data["kind"]]["label"]))
        index = " ".join(terms).casefold()
        return all(word in index for word in query.casefold().split())


def available(graph, preset):
    """Presets limit newly offered steps. They never hide existing user drafts."""
    return preset is None or all(n["data"]["kind"] in preset["nodes"] for n in graph["nodes"])


def catalog(owner_id, project_id, preset, *, user=None):
    """Read each visible definition independently, without persisting or opening a draft."""
    entries, unavailable = [], []
    gallery = graphs.Gallery(graphs._shared_template_root())
    shared = dict.fromkeys(graphs.shared_template_ids(gallery=gallery), "")
    for point in graphs.PROTEIN_DESIGN_STARTING_POINTS:
        for route in point["routes"]:
            shared[route["id"]] = point["label"]
    for key, group in shared.items():
        try:
            record = graphs.get_shared_pipeline_template(key, gallery=gallery)
            graph = record["graph"]
            if not available(graph, preset):
                continue
            graphs.validate_graph(graph, allow_incomplete=True, require_files=False)
            if not graph["nodes"]:
                raise ValueError("Empty template")
            entries.append(Template(key, record["name"], record.get("description", ""), graph,
                                    "Lab" if record.get("saved_at") else "Studio", group,
                                    record.get("revision", "")))
        except (ValueError, KeyError, TypeError, LookupError, OSError):
            unavailable.append(key)
    if user and project_id:
        from .auth import require_project_access

        if str(user.get("id")) != owner_id:
            return entries, unavailable
        try:
            require_project_access(user, project_id)
        except PermissionError:
            # A stale project picker must not expose older per-project copies.
            project_id = None
    if project_id:
        for item in graphs.list_pipeline_templates(owner_id, project_id):
            try:
                graph = graphs.new_pipeline_from_template(owner_id, project_id, item["id"])
                if available(graph, preset):
                    # Legacy records belong to one account in this project.
                    entries.append(Template(item["id"], item["name"], "Private to you in this project.",
                                            graph, "Personal"))
            except (ValueError, KeyError, TypeError, LookupError, OSError):
                unavailable.append(item.get("id"))
    if user and str(user.get("id")) == owner_id:
        from . import pipeline_template_library as library

        audiences = [("personal", None)]
        if project_id:
            audiences.append(("project", project_id))
        for scope, project in audiences:
            try:
                saved, broken = library.entries(user, scope, project, include_graph=True)
            except (OSError, ValueError):
                unavailable.append(scope)
                continue
            unavailable.extend(broken)
            for record in saved:
                if available(record["graph"], preset):
                    entries.append(Template(record["id"], record["name"], "", record["graph"],
                                            scope.title(), revision=record["revision"], mine=record["mine"]))
    return entries, unavailable

"""Study-level navigation over authorized Data Browser outcomes. No artifact I/O."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

from .data_browser import result_search_text
from .md_browser import study_summary


@dataclass(frozen=True)
class Study:
    id: str
    name: str
    target: str
    method: str
    engine: str
    replicas: int | None
    segments: int
    status: str
    reports: tuple[str, ...]
    search: str

    @property
    def coverage(self):
        if not self.segments:
            return "Analysis only" if self.reports else "No production record"
        return "With production"


def studies(inventory):
    """Use the existing study identity, even when two poses share a display name."""
    rows = [r for r in inventory if r["outcome_kind"] == "Dynamics"]
    names = Counter(r["md_label"] for r in rows)
    result = {}
    for row in rows:
        meta = row["primary"].get("md") or {}
        summary = study_summary(row["originals"])
        name = row["md_label"] or "Unnamed study"
        if names[row["md_label"]] > 1:
            name += " · " + row["id"][:8]
        target = " · ".join(str(s) for s in (meta.get("target_receptor"), row.get("target_pdb_id")) if s)
        reports = tuple(title for tool, title in (
            ("md.analysis", "Analysis"), ("md.mmgbsa.gb", "MM/GBSA"), ("md.mmgbsa.pb", "MM/PBSA")
        ) if tool in row["origin_tools"])
        engine = summary["MD engine"]
        method = summary["Starting pose method"] or ""
        search = " ".join((result_search_text(row), name, target, method, engine, *reports,
                           str(meta.get("dataset_name") or ""))).casefold()
        study = Study(row["id"], name, target or "Target unrecorded", method, engine, summary["Replicas"],
                      summary["Production segments"], summary["Production status"], reports, search)
        result[study.id] = study
    return result


def filtered(studies, query="", target="", engine="", coverage=""):
    terms = query.casefold().split()
    return [s for s in studies if (not target or s.target == target) and (not engine or s.engine == engine)
            and (not coverage or s.coverage == coverage or coverage in s.reports)
            and all(term in s.search for term in terms)]


def reconcile(state, available):
    """Selection survives filtering, but never loss of access or a removed outcome."""
    previous = state.get("checked", [])
    state["checked"] = [key for key in previous if key in available]
    changed = previous != state["checked"]
    if state.get("focus") and state["focus"] not in available:
        state.pop("focus")
        changed = True
    if len(state["checked"]) < 2:
        state.pop("compare", None)
    return changed

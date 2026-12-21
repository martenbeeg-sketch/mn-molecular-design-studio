"""Home is an index of shortcuts into the authorized Data Browser snapshot."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import hashlib
import json

from mn_molecular_design_studio.cluster import config
from mn_molecular_design_studio.data_browser import matches_type, result_label, result_search_text, saved_results, scientific_inventory
from mn_molecular_design_studio.database_browser import subject_results
from mn_molecular_design_studio.database_browser_labels import tool_label
from mn_molecular_design_studio.database_design_evaluations import _design_identity
from . import browser_connections as connections


VIEWS = {
    "protein": ("ProteinScope", "Proteins, designs & complexes"),
    "ensemble": ("EnsembleScope", "Dynamics & ensembles"),
    "small": ("Small Molecule Scope", "Compounds & docking"),
}
FOLDERS = {"targets": "Targets", "ligands": "Compounds", "projects": "Projects",
           "campaigns": "Experiments", "collections": "Datasets"}


def views_for(index, row):
    """A cofold can be explored from either partner. Keep trajectory studies together."""
    if row["outcome_kind"] in {"Dynamics", "BioEmu ensemble"}:
        return {"ensemble"}
    views = set()
    if matches_type(index, row, "protein") or row["activity"] == "Protein design":
        views.add("protein")
    if matches_type(index, row, "small_molecule") or row["activity"] in {"Docking", "Binding affinity", "Small-molecule design"}:
        views.add("small")
    return views


@dataclass(frozen=True, slots=True)
class Shortcut:
    key: str
    category: str
    label: str
    detail: str
    search: str
    date: str = ""
    views: tuple[str, ...] = ()
    cohort: frozenset[str] | None = None
    linked: int = 0
    evidence: connections.Evidence | None = None

    def rank(self, terms):
        title = self.label.casefold()
        return (not title.startswith(" ".join(terms)), not all(t in title for t in terms),
                self.category != "results", title)


def _cohorts(index, ids):
    """Keep all representations of a design together, including changes in group roles."""
    owners = {}
    groups = {}
    for mid in sorted(ids):
        molecule = index["molecules"][mid]
        members = {mid}
        groups[mid] = members
        for group in molecule["group_ids"]:
            identity = _design_identity(molecule, group)
            if identity is None:
                continue
            other = groups[owners.setdefault(identity, mid)]
            if other is members:
                continue
            if len(other) > len(members):
                members, other = other, members
            members.update(other)
            for member in other:
                groups[member] = members
    frozen = {}
    for mid, members in groups.items():
        if id(members) not in frozen:
            frozen[id(members)] = frozenset(members)
        groups[mid] = frozen[id(members)]
    return groups


def _batches(cohorts, size):
    batch = set()
    seen = set()
    for cohort in cohorts.values():
        if id(cohort) in seen:
            continue
        seen.add(id(cohort))
        if batch and len(batch) + len(cohort) > size:
            yield batch
            batch = set()
        batch.update(cohort)
    if batch:
        yield batch


def _subset(subject, ids):
    return {**subject, "molecule_ids": ids, "direct_molecule_ids": ids}


def snapshot(database, cache, index, scopes, batch_size=2000, *, blocks=None):
    """Project large libraries in batches without filling the explorer cache with raw evidence."""
    from .database_browser_cache import MAX_SAVED_ROWS

    subject = scopes["projects"]["subject"]
    if len(subject["molecule_ids"]) <= batch_size:
        inventory = cache.get_saved_results(database, index, subject)
        return catalogue(index, scopes, scientific_inventory(inventory))
    cohorts = _cohorts(index, subject["molecule_ids"])
    proteins = []
    weight = 0

    items = {}
    reused = False
    batches = blocks.batches(cohorts, batch_size) if blocks else _batches(cohorts, batch_size)
    for ids in batches:
        prior = blocks.lookup(ids) if blocks else None
        if prior is not None:
            items.update(prior)
            reused = True
            continue
        raw = subject_results(database, index, _subset(subject, ids))
        rows = scientific_inventory(saved_results(index, raw))
        projected = _shortcuts(index, rows, cohorts)
        if blocks:
            blocks.remember(ids, projected, rows)
        items.update(projected)
        for row in rows:
            if not reused and weight <= MAX_SAVED_ROWS and "protein" in views_for(index, row):
                weight += max(1, len(row["originals"]))
                if weight <= MAX_SAVED_ROWS:
                    proteins.append(row)
                else:
                    proteins.clear()
        del raw, rows
    items, counts = _with_folders(index, scopes, items)
    if proteins and not reused:
        # Match the saved-results sort after joining batches. The list belongs to
        # this session's bounded cache, never to the shared index or shortcuts.
        proteins.sort(key=lambda row: (row["activity"], row["name"].casefold(), row["id"]))
        scope = view_scope("protein", items, subject)
        cache.remember_proteins(index, scope["subject"], proteins, weight)
    return items, counts


def catalogue(index, scopes, inventory, *, cohorts=None):
    """No coordinates, measurements or permissions are stored in shortcuts."""
    return _with_folders(index, scopes, _shortcuts(index, inventory, cohorts))


def _shortcuts(index, inventory, cohorts):
    items = {}
    for row in inventory:
        views = tuple(sorted(views_for(index, row)))
        key = "result:" + row["id"]
        primary = row["primary"]
        tools = sorted({tool_label(tool) for tool in row["origin_tools"] if tool})
        projects = {index["project_names"].get(index["groups"][original["group_id"]].get("project_id"))
                    for original in row["originals"]}
        detail = " · ".join(dict.fromkeys(filter(None, [row["activity"], *tools[:2], *sorted(projects - {None})])))
        components = index["molecules"][row["molecule_id"]]["components"]
        identifiers = [c.get("sequence") or c.get("smiles") or c.get("ccd") or "" for c in components]
        evidence = connections.result_evidence(index, row)
        terms = {result_search_text(row), detail, row.get("target_reference_label") or "",
                 *identifiers, *evidence.structures, *evidence.reports, *(VIEWS[v][0] for v in views)}
        for original in row["originals"]:
            terms.update(original.get("model_labels", {}).values())
            terms.update(str(original.get(field) or "") for field in ("model", "native_candidate_id"))
            md = original.get("md") or {}
            terms.update(str(md.get(field) or "") for field in (
                "dataset_name", "target_receptor", "md_engine", "experiment_label", "source_production_run_id",
                "selected_complex_run_id", "analysis_run_id", "endpoint_run_id"))
        search = " ".join(sorted(terms)).casefold()
        cohort = cohorts[row["molecule_id"]] if cohorts else None
        items[key] = Shortcut(key, "results", result_label(row), detail, search, primary.get("created_at") or "",
                              views, cohort, evidence=evidence)
    return items


def _with_folders(index, scopes, items):
    counts = dict.fromkeys(VIEWS, 0)
    by_group, by_run, by_molecule = defaultdict(set), defaultdict(set), defaultdict(set)
    for key, item in items.items():
        for view in item.views:
            counts[view] += 1
        evidence = item.evidence
        for group in evidence.groups:
            by_group[group].add(key)
        for run in evidence.runs:
            by_run[run].add(key)
        for mid in evidence.molecules | evidence.targets:
            by_molecule[mid].add(key)
    links = {"projects": (by_group, "group_ids"), "campaigns": (by_run, "run_keys"),
             "collections": (by_molecule, "molecule_ids")}
    for key, scope in scopes.items():
        category = scope["parent"]
        if category not in FOLDERS:
            continue
        subject = scope["subject"]
        n = len(subject["molecule_ids"])
        detail = f"{n:,} molecule" + ("s" if n != 1 else "")
        if category == "targets" and subject.get("type") == "protein" and subject.get("sequence"):
            detail = f"{len(subject['sequence']):,} aa · {detail}"
        title = scope["label"]
        projects = {index["project_names"].get(index["groups"][gid].get("project_id"))
                    for gid in subject.get("group_ids", ()) if gid in index["groups"]}
        search = " ".join((title, scope.get("search", ""), subject.get("smiles") or "",
                           *sorted(projects - {None}))).casefold()
        # Only count explicit links. Project folders use collection membership,
        # experiments use run identity, datasets can have outcomes in other groups.
        linked = set()
        if category in links:
            lookup, field = links[category]
            for identifier in subject[field]:
                linked.update(lookup.get(identifier, ()))
            detail += f" · {len(linked):,} linked result" + ("s" if len(linked) != 1 else "")
        items[key] = Shortcut(key, category, title, detail, search, linked=len(linked),
                              evidence=connections.folder_evidence(category, subject))
    return items, counts


def directory(items, category, query, recent, favourites):
    terms = query.casefold().split()
    if category == "recent":
        return [items[key] for key in recent if key in items]
    if category == "results" and not terms:
        return sorted((item for item in items.values() if item.category == "results"),
                      key=lambda item: item.date, reverse=True)
    rows = (item for item in items.values() if category in ("all", item.category)
            or (category == "favourites" and item.key in favourites))
    if terms:
        return sorted((item for item in rows if all(term in item.search for term in terms)),
                      key=lambda item: item.rank(terms))
    return sorted(rows, key=lambda item: (not item.linked, item.label.casefold()))


def search_sections(items, query, pins):
    """Partition a single ranked search without double-counting cofolds in All."""
    matches = directory(items, "all", query, [], pins)
    sections = defaultdict(list)
    sections["all"] = matches
    for item in matches:
        sections[item.category].append(item)
        if item.key in pins:
            sections["favourites"].append(item)
        if item.evidence and item.evidence.structures:
            sections["structures"].append(item)
        for key in item.views:
            sections[key].append(item)
    return sections


def view_scope(key, items, subject):
    """A filtered view always starts from the same authorized outcomes as Home."""
    if key in VIEWS:
        title = VIEWS[key][0]
        ids = set()
        for item in items.values():
            if item.cohort and key in item.views:
                ids.update(item.cohort)
        if ids or not any(key in item.views for item in items.values()):
            subject = _subset(subject, ids)
    elif key in items and items[key].category == "results":
        title = items[key].label
        if items[key].cohort:
            subject = _subset(subject, items[key].cohort)
    else:
        return None
    return {"id": key, "label": title, "parent": "", "subject": subject,
            "run_view": False, "loaded": True, "home_view": True}


def view_inventory(key, index, inventory):
    if key in VIEWS:
        return [row for row in inventory if key in views_for(index, row)]
    return [row for row in inventory if key == "result:" + row["id"]]


def _directory(database, user):
    owner = json.dumps([user["id"], str(database.path.resolve())]).encode()
    return config.home() / "data-browser-pins" / hashlib.sha256(owner).hexdigest()


def _marker(key):
    return hashlib.sha256(key.encode()).hexdigest()


def favourite_keys(database, user, items):
    """Never use the local markers to resolve an ID or fetch a record."""
    try:
        markers = {path.name for path in _directory(database, user).iterdir()}
    except OSError:
        return set()
    return {key for key in items if _marker(key) in markers} if markers else set()


def set_favourite(database, user, key, enabled):
    path = _directory(database, user) / _marker(key)
    if enabled:
        path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
        path.touch(mode=0o600)
    else:
        path.unlink(missing_ok=True)

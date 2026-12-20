"""Presentation of existing, evaluation-scoped evidence in ProteinScope."""
from __future__ import annotations

from collections import defaultdict
import math

from .binderscope_table import PREFIX, inspector_choices
from .browser_selection import coordinate_role
from .database_browser_labels import tool_label


# Preserve each tool's native scale. Never derive confidence from a coordinate
# file, rank different engines together, or fill a missing score from a sibling.
HIGHLIGHTS = (
    ("oracle_ppi.iptm_coi", "ipTM · COI"), ("oracle_ppi.plddt_coi", "pLDDT · COI"),
    ("oracle_ppi.ipae_coi", "iPAE · COI"), ("i_pTM", "i_pTM"), ("iptm", "ipTM"),
    ("ligand_iptm", "Ligand ipTM"), ("confidence_score", "Confidence"),
    ("pLDDT", "pLDDT"), ("plddt_mean", "Mean pLDDT"), ("Binder_RMSD", "Binder RMSD"),
    ("ptm", "pTM"), ("ranking_score", "Ranking score"), ("complex_plddt", "Complex pLDDT"),
    ("oracle_ppi.overall_iptm", "Overall ipTM"), ("oracle_ppi.overall_plddt", "Overall pLDDT"),
    ("oracle_ppi.overall_ptm", "Overall pTM"), ("plddt", "pLDDT"), ("confidence", "Confidence"),
)


def split_refold_scores(metrics, role):
    """Generator evaluations may carry the oracle's confidence alongside their own fields."""
    if role == "Refolded validation":
        return metrics, {}
    native, refold = {}, {}
    for key, value in metrics.items():
        target = refold if key.startswith(("oracle_ppi.", "oracle_dna.", "oracle.")) else native
        target[key] = value
    return native, refold


def native_scores(metrics):
    return [(name, label, metrics[name]) for name, label in HIGHLIGHTS
            if type(metrics.get(name)) in (float, int) and math.isfinite(metrics[name])]


def methods(outcome):
    return {tool_label(tool) for tool in outcome.get("origin_tools", ()) if tool} or {
        tool_label(outcome["primary"].get("tool")) or "Unspecified"}


def row_title(entry):
    """Keep the saved name intact and identify the specific model in individual rows."""
    row = entry["result"]
    parts = []
    if entry.get("structure_id") and not entry.get("model_selected"):
        role = coordinate_role(row)
        if role:
            parts.append(role.split()[0])
        for field, label in (("model", "Model"), ("replicate", "Rep")):
            value = row.get(field)
            if value not in (None, ""):
                parts.append(f"{label} {value:g}" if isinstance(value, float) else f"{label} {value}")
    parts.append(entry.get("display_name", entry["label"]))
    return " · ".join(parts)


def distinguish_rows(entries):
    """Disambiguate the complete listing before filters, on display copies only."""
    groups = defaultdict(list)
    for entry in entries:
        groups[row_title(entry)].append(entry)
    for rows in groups.values():
        if len(rows) < 2:
            continue
        by_method = defaultdict(list)
        for entry in rows:
            by_method[tool_label(entry["result"].get("tool"))].append(entry)
        for method, matching in by_method.items():
            hints = []
            if len(matching) > 1:
                for entry in matching:
                    candidate = str(entry["result"].get("candidate") or "")
                    hints.append(candidate if len(candidate) <= 14 else "…" + candidate[-10:])
                if not all(hints) or len(set(hints)) < len(matching):
                    ids = [row.get("structure_id") or row["id"] for row in matching]
                    if len(set(ids)) < len(matching):
                        ids = [row["id"] for row in matching]
                    width = 8
                    while len({key[-width:] for key in ids}) < len(matching) and width < max(map(len, ids)):
                        width += 4
                    hints = ["…" + key[-width:] for key in ids]
            for i, entry in enumerate(matching):
                entry["display_name"] = " · ".join(filter(None, (
                    method if len(by_method) > 1 else "", hints[i] if hints else "", entry["label"])))


def analysis_summaries(row):
    """Use the same linkage and ambiguity checks as the browser and CSV."""
    for key in sorted(row):
        if not (key.startswith("Analysis · ") and key.endswith(" · Status")):
            continue
        prefix = key.removesuffix("Status")
        status = row[key]
        if status == "Not assessed":
            continue
        scores = {}
        # The table only issues a scored ID for a unique, completed match.
        if row.get(prefix + "Scored evaluation ID"):
            start = prefix + "Result · "
            scores = {field.removeprefix(start): value for field, value in row.items() if field.startswith(start)}
        yield key.split(" · ")[1], status, scores


def binder_summary(row):
    choices = inspector_choices(row)
    if len(choices) != 1 or row.get(PREFIX + "Scored evaluation ID") != choices[0]["evaluation_id"]:
        return []
    start = PREFIX + "Result · "
    return binder_measurements({key.removeprefix(start): value for key, value in row.items() if key.startswith(start)})


def binder_measurements(metrics):
    fields = (("binderscope_buried_area_angstrom2", "Buried area (Å²)"),
              ("binderscope_hydrogen_bond_count", "H-bonds"),
              ("binderscope_salt_bridge_count", "Salt bridges"))
    return [(key, label, metrics[key]) for key, label in fields
            if type(metrics.get(key)) in (int, float) and math.isfinite(metrics[key])]


def comparison_rows(rows, selected):
    """Keep score-only replicas, even when no file can be opened for them."""
    for position, row in enumerate(rows, 1):
        current = bool(selected.get("evaluation_id") and row["Evaluation ID"] == selected["evaluation_id"]
                       and row["Observation ID"] == selected.get("observation_id"))
        metrics = {key.removeprefix("Result · "): value for key, value in row.items() if key.startswith("Result · ")}
        native, _ = split_refold_scores(metrics, row.get("Coordinate role"))
        scores = native_scores(native)
        label = []
        if row["Replicate"] is not None:
            label.append("Rep " + str(row["Replicate"]))
        if row["Model / pose"] is not None:
            label.append("Model " + str(row["Model / pose"]))
        if not label:
            label.append(row.get("Coordinate role") or f"Evaluation {position}")
        if not row["Structure ID"]:
            label.append("Scores only")
        if current:
            label.insert(0, "Selected")
        yield {"Evaluation": " · ".join(label), **{name: value for name, _, value in scores},
               "Method": row["Method"], "Run": row["Run"]}


def model_caption(entry):
    outcome = entry["outcome"]
    count = outcome["structure_count"]
    evaluations = {row["evaluation_id"]: row for row in outcome["originals"] if row.get("evaluation_id")}
    missing = sum(not row.get("structure_ids") for row in evaluations.values())
    parts = [f"{count:,} model" + ("s" if count != 1 else ""),
             f"{len(evaluations):,} evaluation" + ("s" if len(evaluations) != 1 else "")]
    if missing:
        parts.append(f"{missing:,} without coordinates")
    return " · ".join(parts)

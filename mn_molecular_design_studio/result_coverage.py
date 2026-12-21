"""Audit the full Studio result catalog, including hidden saved operations.

Run with --json for the complete crosswalk. This never queries the job catalog
or the user's enabled-tool preferences and never launches a scientific tool.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import json

from . import result_operations, result_profiles, result_views
from .result_outputs import KINDS


# These five private reporting operations are outside the execution graph.
_DECISIONS = {
    "step": "Selected step status", "all": "All step statuses",
    "if": "Conditional branches", "while": "Matched and remaining steps", "report": "Decision report",
}


def _require(condition, message):
    if not condition:
        raise ValueError(f"My Results coverage: {message}")


def _check_keys(keys, expected, scope):
    missing = set(expected) - set(keys)
    stale = set(keys) - set(expected)
    _require(not (missing or stale), f"{scope} missing {sorted(missing, key=str)}, stale {sorted(stale, key=str)}")


def _tool_modes(tiles, workflows, operations):
    from .engine.workflow_engine.core.job_identity import job_tool

    for tile in tiles:
        _require(tile["modes"], f"{tile['id']} has no mapped mode")
        for mode in tile["modes"]:
            key = mode["workflow"]
            _require(key in workflows, f"{tile['id']} has unregistered mode {key}")
            workflow = workflows[key]
            engine = mode["engine_profile"]
            producer = job_tool(workflow["tool"], {"engine": engine})
            profile = result_profiles.for_job({"task_group": workflow["task_group"], "tool": producer})
            _require(profile.key == workflow["family"] != "generic",
                     f"{tile['id']} saved as {producer} resolves to {profile.key}")
            for kind in mode["pipeline_operations"]:
                _require(operations[kind]["family"] == profile.key,
                         f"{tile['id']} and {kind} use different result families")
            yield {"tile": tile["id"], "title": tile["title"], "mode": mode["label"],
                   "workflow": key, "engine": engine, "producer": producer,
                   "operations": mode["pipeline_operations"], "family": profile.key,
                   "outputs": profile.outputs, "views": workflow["views"],
                   "viewers": workflow["viewers"], "review": workflow["review"]}


def _operations(nodes, visible, workflows):
    _require(result_operations.INLINE.keys() <= nodes.keys(), "stale inline operations")
    for kind, spec in sorted(nodes.items()):
        op = result_operations.for_operation(kind)
        _require(op and op.outputs and set(op.outputs) <= KINDS.keys(), f"operation {kind} needs an output contract")
        _require(not spec.get("workflow") or spec["workflow"] == op.workflow, f"workflow mismatch for {kind}")
        linked = workflows.get(op.workflow)
        views = result_views.operation_views(kind, op)
        _require(set(views) <= result_views.VIEWS.keys(), f"missing step view for {kind}")
        yield kind, {"title": spec["label"], "addable": kind in visible, "workflow": op.workflow or None,
                     "engine": spec.get("engine_profile"), "family": linked["family"] if linked else None,
                     "label": op.label, "outputs": op.outputs, "step_views": views,
                     "child_views": linked["views"] if linked else (),
                     "review": result_views.operation_review(kind, op)}


def report():
    from . import outcome_routing, tool_catalog, tool_connections
    from .engine.workflow_engine.workflows.optimized_prediction import ENGINE_PROFILES
    from .pipeline_graph import NODE_CATALOG

    _check_keys(result_profiles.WORKFLOW_PROFILES, tool_connections.WORKFLOWS, "workflows")
    _check_keys(result_views.REVIEWS, result_profiles.PROFILES, "review guides")
    _check_keys(result_views.INLINE_REVIEWS, result_operations.INLINE, "inline reviews")
    _check_keys(_DECISIONS, outcome_routing.PORTS, "decision operations")
    workflows = {row["workflow"]: row for row in result_profiles.inventory()}
    views = {name: asdict(view) for name, view in result_views.VIEWS.items()}
    families = {}
    for family, profile in result_profiles.PROFILES.items():
        keys = result_views.view_keys(family)
        _require(set(keys) <= views.keys() and set(profile.outputs) <= KINDS.keys(), f"unknown view or output in {family}")
        families[family] = {**asdict(profile), "views": keys, "review": result_views.REVIEWS[family][1]}
    for key, row in workflows.items():
        _require(set(row["views"]) <= views.keys() and row["review"], f"missing review for {key}")
    operations = dict(_operations(NODE_CATALOG, tool_connections.canvas_catalog([]), workflows))
    tiles = list(_tool_modes(tool_connections._tiles(), workflows, operations))
    expected = {tool_catalog.AF2_TILE_WORKFLOW if w == "refolding.af2_initial_guess" else w
                for w in tool_catalog.TOOL_CATALOG_WORKFLOW_IDS}
    _check_keys((tile["workflow"] for tile in tiles), expected, "tile workflows")
    _check_keys((tile["engine"] for tile in tiles if tile["workflow"] == "refolding.optimized_prediction"),
                ENGINE_PROFILES, "prediction engines")
    producers = [{"task_group": group, "tool": tool, "family": family}
                 for (group, tool), family in sorted(result_profiles.DIRECT_PRODUCERS.items())]
    for producer in producers:
        _require(result_profiles.for_job(producer).key == producer["family"] != "generic",
                 f"missing direct producer {producer['tool']}")
    decisions = {kind: {"label": label, "views": ["branches"], "outputs": ["report"]}
                 for kind, label in _DECISIONS.items()}
    counts = {"workflows": len(workflows), "tiles": len({row["tile"] for row in tiles}),
              "modes": len(tiles), "operations": len(operations),
              "addable": sum(row["addable"] for row in operations.values()), "decisions": len(decisions)}
    return {"counts": counts, "tiles": tiles, "operations": operations, "decisions": decisions,
            "direct_producers": producers, "workflows": workflows, "families": families, "views": views,
            "outputs": {name: asdict(kind) for name, kind in KINDS.items()}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="Print all mappings instead of counts")
    args = parser.parse_args()
    data = report()
    print(json.dumps(data if args.json else data["counts"], indent=2, ensure_ascii=False))

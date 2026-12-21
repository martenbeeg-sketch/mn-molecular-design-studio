"""Initial settings shared by tool forms and newly created canvas steps.

Only include overrides of the workflow schema. Do not merge these into saved
requests, which may deliberately use the underlying engine's own defaults.
"""
from __future__ import annotations


def initial_settings(workflow: str) -> dict:
    if workflow == "simulation.bioemu2":
        return {"batch_size": 8}
    if workflow == "ligand.docking.gnina":
        return {"compound_workers": 1}
    return {}

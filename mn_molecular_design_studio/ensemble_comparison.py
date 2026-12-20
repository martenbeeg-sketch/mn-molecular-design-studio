"""Compare saved means only where recorded MD topologies establish residue identity."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import PurePosixPath
import re

from .ensemble_interactions import REGIONS, _site, snapshot_links
from .ensemble_reports import linked_productions, replica_series, window_label
from .md_browser import matching_study, topology_references
from .md_plot_matrix import contact_rows


class ComparisonUnavailable(ValueError):
    """A user-facing reason why these reports cannot be compared."""


@dataclass(frozen=True)
class SavedMeans:
    report_id: str
    window: str
    replicas: tuple[int, ...]
    target: tuple
    residues: tuple
    labels: dict
    means: dict
    omitted: int


def _target(study):
    provenance = study.get("target_provenance") or {}
    pdb = str(study.get("target_pdb_id") or "").upper()
    reference = str(provenance.get("pdb_id") or "").upper()
    if reference and pdb and reference != pdb:
        raise ComparisonUnavailable("The recorded target IDs disagree.")
    pdb = pdb or reference
    digest = provenance.get("prepared_target_sha256") or provenance.get("sha256")
    if digest and not re.fullmatch("[a-f0-9]{64}", str(digest)):
        raise ComparisonUnavailable("The target checksum is invalid.")
    if not digest and not re.fullmatch(r"[1-9][A-Z0-9]{3}", pdb):
        raise ComparisonUnavailable("A target PDB ID or a prepared target checksum is required.")
    subtype = study.get("target_subtype") or study.get("target_receptor_subtype") or study.get("target_receptor")
    preparation = provenance.get("prepared_target_run_id") or provenance.get("prepared_target_id")
    return pdb, subtype, digest, preparation


def _verified_links(reader, outcome, replica, axis, sites):
    study = matching_study(reader, outcome)
    if not study:
        raise ComparisonUnavailable("The saved study manifest is unavailable.")
    run = reader.observation["context"]["source_production_run_id"]
    refs = topology_references(study, run, replica=replica)
    if len(refs) != 1 or PurePosixPath(refs[0]["path"]).suffix.lower() not in {".pdb", ".cif"}:
        raise ComparisonUnavailable(f"Replica {replica} has no unique MD topology snapshot.")
    ref = refs[0]
    text = reader.text(ref["path"], ref["label"], expected=ref["sha256"])
    if text is None:
        raise ComparisonUnavailable(f"The snapshot for replica {replica} is loading or unavailable.")
    links = snapshot_links(text, ref["path"], sites, axis)
    if links.error:
        raise ComparisonUnavailable(f"Replica {replica} · {links.error}")
    return _target(study), links.residues, {_site(label): site for site, label in links.matches.items()}


@dataclass(frozen=True)
class SavedAnalysis:
    report: dict
    choice: dict
    linked: dict
    series: dict

    @property
    def window(self):
        return window_label(self.report)


def saved_analysis(observations, choice, reader_for):
    """Recheck the chosen report and every linked production under current access rights."""
    report = reader_for(choice).report()
    if report is None:
        raise ComparisonUnavailable("The selected report is loading or unavailable.")
    linked = linked_productions(report, observations)
    series = replica_series(report, linked)
    if not linked or linked.keys() != series.keys():
        raise ComparisonUnavailable("A complete set of linked replica records is required.")
    for production in linked.values():
        if production["context"].get("study_id") != choice["context"].get("study_id"):
            raise ComparisonUnavailable("A production belongs to a different study.")
        for field in ("target_id", "target_pdb_id", "target_provenance", "target_receptor"):
            recorded = choice["context"].get(field)
            if recorded and recorded != production["context"].get(field):
                raise ComparisonUnavailable("The report and production target records disagree.")
    return SavedAnalysis(report, choice, linked, series)


def verified_positions(outcome, analysis, reader_for, sites=None):
    series = analysis.series
    axis = series[min(series)].get("protein_rmsf_residues")
    if not isinstance(axis, list) or not axis or any(r.get("protein_rmsf_residues") != axis for r in series.values()):
        raise ComparisonUnavailable("A common ordered residue list is missing from the saved replicas.")
    reference = None
    for replica, production in sorted(analysis.linked.items()):
        current = _verified_links(reader_for(production), outcome, replica, axis, axis if sites is None else sites)
        if reference is not None and current != reference:
            raise ComparisonUnavailable("Replicas disagree on the target or residue numbering.")
        reference = current
    target, residues, labels = reference
    numbering = analysis.report.get("residue_numbering") or {}
    return target + (numbering.get("target_reference_sha256"),), residues, labels


def saved_means(outcome, observations, choice, reader_for):
    analysis = saved_analysis(observations, choice, reader_for)
    entries = analysis.report.get("contact_consensus")
    if not isinstance(entries, list) or not entries:
        raise ComparisonUnavailable("This report has no saved interaction means.")
    if any(not isinstance(row, dict) or not isinstance(row.get("residue"), str) for row in entries):
        raise ComparisonUnavailable("Some interaction rows lack a residue label.")
    rows = {region: contact_rows(analysis.report, limit=len(entries), region=region) for region in REGIONS}
    sites = [row["residue"] for row in rows[""]]
    target, residues, labels = verified_positions(outcome, analysis, reader_for, sites)
    means = {}
    for region, group in rows.items():
        by_label = {row["residue"]: row["occupancies"] for row in group if row["occupancies"]}
        measurements = {key: by_label[s] for key, s in labels.items() if s in by_label}
        if measurements:
            means[region] = measurements
    if not means:
        raise ComparisonUnavailable("No saved interaction means have a unique snapshot position.")
    return SavedMeans(choice["id"], analysis.window, tuple(sorted(analysis.linked)), target, residues,
                      labels, means, len(entries) - len(labels))


def validate_comparison(reports):
    if not 2 <= len(reports) <= 4:
        raise ComparisonUnavailable("Select two to four studies to compare.")
    if any(r.target != reports[0].target for r in reports):
        raise ComparisonUnavailable("Targets or preparations differ. Select studies of the same prepared target.")
    if any(r.residues != reports[0].residues for r in reports):
        raise ComparisonUnavailable("Protein chains, residue numbers or names differ across the snapshots. "
                                    "Choose studies with matching topologies.")


def comparison_rows(reports, region, kind):
    """Index by the full normalized snapshot identity. Preserve zeros and missing values."""
    validate_comparison(reports)
    rows = {}
    for key in reports[0].residues:
        values = [r.means.get(region, {}).get(key, {}).get(kind) for r in reports]
        if any(value is not None for value in values):
            rows[key] = values
    return rows

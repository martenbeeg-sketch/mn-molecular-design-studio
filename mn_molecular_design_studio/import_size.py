"""Read-only estimates of the selected payload, independent of other users' collections."""
from contextlib import closing
from dataclasses import dataclass, field, replace
import json
from pathlib import Path
import sqlite3
import tempfile

from . import analysis_files as files
from .docking_storage import selected_file


def size(n):
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1000 or unit == "GB":
            return f"{n:,.0f} B" if unit == "B" else f"{n:,.1f} {unit}"
        n /= 1000


@dataclass
class Estimate:
    rows: int = 0
    metadata: int = 0
    coordinates: int = 0
    reports: int = 0
    extra_models: int = 0
    unmeasured: int = 0
    _seen: set = field(default_factory=set)

    def structure(self, item, row=None):
        if row is not None:
            item, source = selected_file(item, row)
            if source:
                self.extra_models += source["source_model_count"] - 1
        path = Path(item.get("path") or item["name"])
        digest = item.get("validated_content_sha256") or item["portable_sha256"]
        key = (digest, path.suffix.lower())
        if key not in self._seen:
            self._seen.add(key)
            self.coordinates += len(item["content"]) if "content" in item else path.stat().st_size
        return digest

    def describe(self, analyses=True):
        total = self.coordinates + self.metadata + (self.reports if analyses else 0)
        parts = [f"Estimated per computer · {size(total)}", f"{self.rows:,} records",
                 f"{size(self.coordinates)} coordinates", f"{size(self.metadata)} records and scores"]
        if analyses and self.reports:
            parts.append(f"{size(self.reports)} linked analyses")
        if self.extra_models:
            parts.append(f"{self.extra_models:,} additional models stay in My Results")
        if self.unmeasured:
            parts.append(f"{self.unmeasured:,} files still unmeasured")
        return " · ".join(parts)


def _bytes(value):
    return len(json.dumps(value, default=str).encode())


def selection(plan):
    estimate = Estimate(rows=len(plan.entries))
    primary = {}
    if not plan.exists and plan.receptor:
        estimate.structure(dict(path=plan.receptor, validated_content_sha256=plan.receptor_digest))
    for entry in plan.entries:
        if plan.exists:
            break
        estimate.metadata += _bytes(vars(entry))
        for item in entry.record.get("files", []):
            row = entry.context["row"] if item.get("database_structure_policy") == "selected_docking_pose" else None
            digest = estimate.structure(item, row)
            primary.setdefault(entry.identity, digest)
    for link in plan.analyses:
        estimate.reports += _bytes(link.candidate.get("metrics", {})) + link.report_bytes
        if link.report and link.coordinate_digest != primary.get(link.source):
            estimate.reports += link.coordinate_bytes
    return estimate


def ranked(run, user, limit, selected=None):
    """Use exactly the same verified rows as the explicit bulk importer."""
    from . import bulk_screening_results as bulk
    from .molecular_database_results import _authorized_run

    run = _authorized_run(run, user)[0]
    data = run / bulk.RESULT_DIRECTORY
    table = data / "docking_scores.parquet"
    _, rows = bulk._selected_rows(table, selected) if selected else bulk._head(table, bulk._limit(limit))
    estimate = Estimate(rows=len(rows))
    records = bulk._validated_records(run, rows)
    for row, _, _, record in records:
        estimate.metadata += _bytes(row) + _bytes(record["metadata"])
        for item in record["files"]:
            estimate.structure(item, row)
    receptor = data / "receptor.pdb"
    if receptor.is_file() and receptor.resolve() == receptor:
        estimate.coordinates += receptor.stat().st_size
    elif rows:
        estimate.unmeasured += 1
    return estimate


def campaigns(items):
    """Rehearse the same cohort selection in temporary indexes without publishing any files."""
    from . import screening_index as index
    from .cluster import config

    estimate = Estimate()
    cohort = None
    local = config.identity()
    with tempfile.TemporaryDirectory() as folder:
        for i, item in enumerate(sorted(items, key=lambda x: x.kind != "redocking")):
            temp = replace(item, index=Path(folder) / f"{i}.sqlite3")
            with closing(sqlite3.connect(temp.index)) as db:
                info = index._build(item, db, None if item.kind == "redocking" else cohort)
                if item.kind == "redocking":
                    found = index._identities(db)
                    if cohort is not None and found != cohort:
                        raise ValueError("The selected runs use different compounds.")
                    cohort = found
                db.commit()
                db.execute("VACUUM")
                index._check(db, item)
                estimate.rows += info["expected"]
                estimate.metadata += temp.index.stat().st_size
                remaining = {json.loads(r[0])["sha256"] for r in db.execute(
                    "SELECT pose FROM candidates WHERE pose!='{}'")}
            try:
                for sha, path, _ in files.local_pose_files(temp, local):
                    if sha in remaining:
                        estimate.coordinates += path.stat().st_size
                        remaining.remove(sha)
            except (OSError, ValueError):
                # A peer may still be the sole owner of these files.
                pass
            estimate.unmeasured += len(remaining)
    return estimate


def show(estimate, *, analyses=True, screening=False):
    import streamlit as st

    st.markdown(estimate.describe(analyses))
    note = "Before compression and reuse across collections. Database overhead varies."
    if screening:
        note += " Separate interaction archives are excluded."
    if estimate.unmeasured:
        note += " Remote or unavailable files may increase the total."
    st.caption(note)


def review(key, selection, measure, *, screening=False, disabled=False, label="Review import"):
    """Keep expensive reads off routine page loads. Cache only totals for this session."""
    import streamlit as st

    state = "import-size-" + key
    signature = files.key(selection)
    if st.button(label, key=state + "-review", disabled=disabled, help="Check rows and storage before importing."):
        st.session_state.pop(state, None)
        try:
            with st.spinner("Checking selected rows and storage…"):
                result = measure()
                result._seen.clear()
                st.session_state[state] = signature, result
        except (ValueError, KeyError, OSError, sqlite3.Error):
            st.warning("Could not verify this selection. Check the original files and your access, then try again.")
    previous, estimate = st.session_state.get(state, (None, None))
    if previous != signature or disabled:
        st.session_state.pop(state, None)
        return False
    show(estimate, screening=screening)
    return True

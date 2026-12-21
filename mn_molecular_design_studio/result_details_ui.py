"""Bounded tables for supplementary run details with heterogeneous schemas."""

from collections.abc import Mapping
from html import escape
from itertools import islice
import math

_MAX_ROWS = 100
_MAX_COLUMNS = 20
_MAX_TEXT = 240
_METRIC_LABELS = {
    "pae": "PAE",
    "plddt": "pLDDT",
    "ptm": "pTM",
    "iptm": "ipTM",
    "ipsae": "ipSAE",
    "rmsd": "RMSD",
    "rmsf": "RMSF",
}


def render_summary(panel, summary, *, tool, pipeline="", context=()):
    """Same compact, escaped output strip for a catalog preview and a full inspection."""
    from .result_views import REVIEWS

    heading = " · ".join(dict.fromkeys(str(s) for s in (summary.profile.label, tool, pipeline) if s))
    values = [(m.label, m.display) for m in summary.measurements]
    if not values and summary.profile.key == "preparation" and "study" in summary.outputs:
        values.append(("Recorded output", "Prepared system"))
    chips = "".join(
        f'<span style="display:inline-flex;gap:.45rem;align-items:baseline;'
        f'padding:.32rem .62rem;background:var(--secondary-background-color,color-mix(in srgb,currentColor 5%,transparent));border-radius:.5rem">'
        f'<span style="opacity:.8">{escape(label)}</span><strong>{escape(str(value))}</strong></span>'
        for label, value in [*values, *context] if value != ""
    )
    guide = ""
    if values and summary.profile.key != "generic":
        question = REVIEWS[summary.profile.key][1]
        guide = (f'<details style="font-size:.85rem;margin-top:.4rem">'
                 f'<summary style="cursor:pointer">What to review</summary>{escape(question)}</details>')
    panel.html(
        f'<div class="result-summary" style="overflow-wrap:anywhere">'
        f'<div style="font-size:.9rem;opacity:.85">{escape(heading)}</div>'
        f'<div style="display:flex;flex-wrap:wrap;gap:.4rem;font-size:.84rem;margin-top:.5rem">{chips}</div>{guide}</div>'
    )


def render_acceptance(st, run_dir, run_id, metrics):
    """Keep unknown decisions distinct from measured zeroes in older validation runs."""
    import pandas as pd

    acceptance = metrics.get("validation_acceptance")
    acceptance = acceptance if isinstance(acceptance, dict) else {}
    st.subheader("Validation & Acceptance results")
    if acceptance:
        for column, label, key in zip(
            st.columns(5), ("Candidates", "Accepted", "Rejected", "Unresolved", "Not evaluated"),
            ("candidate_count", "accepted", "rejected", "unresolved", "not_evaluated"),
        ):
            value = acceptance.get(key)
            column.metric(label, value if type(value) is int and value >= 0 else "—")
        source = " · ".join(str(acceptance[k]) for k in ("source_tool", "source_run_id") if acceptance.get(k))
        if source:
            st.text("Source · " + source)
        prediction = acceptance.get("prediction_performed")
        if isinstance(prediction, bool):
            st.caption("Prediction performed" if prediction else "Evaluated saved evidence without a new prediction.")
        st.caption("An incomplete native interface check leaves the configured acceptance decision unchanged.")
    measurements_path = run_dir / "artifacts/analysis/acceptance_measurements.csv"
    if measurements_path.is_file():
        try:
            measured = pd.read_csv(measurements_path, low_memory=False)
            st.dataframe(measured, hide_index=True, width="stretch")
        except (OSError, ValueError, pd.errors.ParserError) as exc:
            st.warning(f"Could not display the acceptance measurements table: {exc}")
    report_path = run_dir / "artifacts/validation/acceptance.csv"
    if report_path.is_file():
        st.download_button(
            "Download acceptance decisions and rejection reasons",
            report_path.read_bytes(), file_name=f"{run_id}_acceptance.csv",
            mime="text/csv", key=f"saved-evidence-acceptance-{run_id}",
        )


def job_failure_reason(status, metadata, result):
    """Show the recorded cause for the current attempt, with a bounded fallback."""
    if str(status).casefold() not in {"failed", "error", "interrupted", "aborted", "lost"}:
        return ""
    summary = result.get("summary")
    for value in (metadata.get("artifact_collection_error"), metadata.get("worker_error"),
                  result.get("error"), result.get("worker_error"),
                  summary.get("error") if isinstance(summary, Mapping) else None):
        if isinstance(value, str) and value.strip():
            message = value.strip()
            return message if len(message) <= 1200 else message[:1199] + "…"
    if result.get("process_return_code"):
        return f"The process stopped with exit code {result['process_return_code']}."
    if result.get("scientific_status") == "failed":
        return "No valid measurements were recorded. Individual rows may contain more details."
    return "The worker did not record a failure reason."


def result_field_label(field):
    text = str(field).replace("_", " ")
    words = text.split()
    if not words:
        return text
    words[0] = words[0][:1].upper() + words[0][1:]
    return " ".join(_METRIC_LABELS.get(word.casefold(), word) for word in words)


def result_value_text(value, *, summarize_fields=False):
    """Format a table cell, keeping large structures out of the browser payload."""
    if value is None:
        return "—"
    if isinstance(value, bool):
        return "Yes" if value else "No"
    if isinstance(value, float):
        return str(value) if math.isfinite(value) else "—"
    if isinstance(value, Mapping):
        if summarize_fields and value:
            items = [f"{result_field_label(key)} = {result_value_text(item)}" for key, item in islice(value.items(), 6)]
            if len(value) > len(items):
                items.append(f"+{len(value) - len(items):,} more")
            return _short_text(" · ".join(items))
        return f"{len(value):,} fields" if value else "—"
    if isinstance(value, (list, tuple)):
        if len(value) <= 8 and all(isinstance(item, (str, int, float, bool)) for item in value):
            return _short_text(", ".join(result_value_text(item) for item in value)) or "—"
        return f"{len(value):,} entries"
    return _short_text(str(value))


def _short_text(text):
    return text if len(text) <= _MAX_TEXT else text[:_MAX_TEXT - 1] + "…"


def _field_rows(fields, path="", depth=0, omit=()):
    for field, value in fields.items():
        if field in omit or value is None or (isinstance(value, (str, list, tuple, Mapping)) and not value):
            continue
        label = result_field_label(field)
        label = f"{path} › {label}" if path else label
        if isinstance(value, Mapping) and depth < 3:
            yield from _field_rows(value, label, depth + 1)
        else:
            yield {"Field": label, "Value": result_value_text(value)}


def render_result_details(st, details, *, field="Value", table_fields=()):
    """Display scalar details and small record previews without serializing a payload."""
    if isinstance(details, Mapping):
        fields = _field_rows(details, omit=table_fields)
        rows = list(islice(fields, _MAX_ROWS + 1))
        if rows:
            st.dataframe(rows[:_MAX_ROWS], hide_index=True)
            if len(rows) > _MAX_ROWS:
                st.caption(f"Showing the first {_MAX_ROWS} fields.")
        for key in table_fields:
            if details.get(key):
                st.markdown(f"**{result_field_label(key)}**")
                render_result_details(st, details[key], field=result_field_label(key))
        return

    if isinstance(details, (list, tuple)):
        if not details:
            return
        visible = details[:_MAX_ROWS]
        if all(isinstance(row, Mapping) for row in visible):
            # Ordered union of the first available fields, bounded per record.
            columns = list(dict.fromkeys(
                key for row in visible for key in islice(row, _MAX_COLUMNS)
            ))
            st.dataframe(
                [{key: result_value_text(row.get(key)) for key in columns[:_MAX_COLUMNS]} for row in visible],
                hide_index=True,
                column_config={key: result_field_label(key) for key in columns[:_MAX_COLUMNS]},
            )
            if len(columns) > _MAX_COLUMNS or any(len(row) > _MAX_COLUMNS for row in visible):
                st.caption(f"Showing the first {_MAX_COLUMNS} fields per record.")
        elif len(details) <= 8 and all(isinstance(value, (str, int, float, bool)) for value in visible):
            st.dataframe([{"Field": field, "Value": result_value_text(details)}], hide_index=True)
        else:
            st.dataframe([{"Entry": index, "Value": result_value_text(value)}
                          for index, value in enumerate(visible, 1)], hide_index=True)
        if len(details) > _MAX_ROWS:
            st.caption(f"Showing {_MAX_ROWS} of {len(details):,} entries.")
    elif details is not None:
        st.dataframe([{"Field": field, "Value": result_value_text(details)}], hide_index=True)

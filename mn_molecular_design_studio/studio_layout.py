"""Layout shared by Studio workspace pages, tool forms and dialogs."""

from html import escape
from pathlib import Path

import streamlit as st


_WIDTHS = {"workspace": "1800px", "form": "960px", "wide": "none"}


def render_studio_style():
    st.html(Path(__file__).with_suffix(".css"))


def render_page_layout(layout="workspace"):
    width = _WIDTHS[layout]
    st.html(f"""
        <style>
        [data-testid="stMainBlockContainer"] {{
            max-width: {width};
            /* Keep first-row controls clear of the fixed Streamlit toolbar. */
            padding: 4rem clamp(1rem, 3vw, 2rem);
        }}
        </style>
    """)


def compute_summary(parameters, *, priority=False):
    """Describe explicit settings only. Queue availability and assignment are checked later."""
    parts = []
    cores = parameters.get("cpu_cores") or parameters.get("cpu_threads")
    if cores and str(cores).isdigit():
        parts.append(f"{cores} CPU core{'s' if str(cores) != '1' else ''}")
    device = parameters.get("gpu_device")
    device = str(device).lower().strip().removeprefix("device=") if device is not None else ""
    if device in {"cpu", "none", "off", "false", "0-gpu"}:
        parts.append("CPU only")
    elif device in {"auto", "any"}:
        count = parameters.get("gpu_count")
        parts.append(f"{count} GPUs · automatic" if type(count) is int and count > 1 else "Automatic GPU selection")
    elif device == "all":
        parts.append("GPU selector set to all")
    elif device and all(item.strip().isdigit() for item in device.split(",")):
        ids = [item.strip() for item in device.split(",")]
        parts.append(f"GPU{'s' if len(ids) > 1 else ''} {', '.join(ids)}")
    if priority:
        parts.append("Priority requested")
    return " · ".join(parts)


def render_request_summary(*details, parameters=None, priority=False, missing=(), inputs="", placement=""):
    """Show explicit quantities and the same blockers that disable the Run action."""
    from . import calculation_ui

    params = parameters or {}
    detected, work, batches = calculation_ui.request_facts(params)
    requested = " · ".join(detail for detail in details if detail) or work
    compute = compute_summary(params, priority=priority)
    calculation_ui.review(inputs=inputs or detected, work=requested, compute=compute or "Tool defaults",
                          batches=batches, placement=placement)
    reasons = list(dict.fromkeys(item for item in missing if item))
    if reasons:
        st.caption("Still needed · " + " · ".join(reasons))


def render_submission_checks(project_id, *requirements, parameters=None, priority=False):
    """Use one set of requirements for the visible checklist and button state."""
    missing = [] if project_id else ["project"]
    missing.extend(label for label, satisfied in requirements if not satisfied)
    supplied = [label for label, satisfied in requirements if satisfied and label in {
        "target structure", "input structure", "sequence", "structure", "input file", "library source"}]
    render_request_summary(parameters=parameters, priority=priority, missing=missing, inputs=" · ".join(supplied))
    return not missing


def _result_preview(workflow):
    """Use the same possible outputs and review guidance as My Results, without opening a job."""
    from .result_profiles import WORKFLOW_PROFILES
    from .result_views import REVIEWS

    profile = WORKFLOW_PROFILES.get(workflow)
    if not profile:
        return (), ""
    labels = {
        "confidence": "Confidence data", "series": "Time series", "study": "Prepared system",
        "report": "Summary report",
    }
    # Keep the header short. Prefer the actual result types over bookkeeping files.
    # The affinity family can include coordinates. Nesso returns scores for its inputs.
    outputs = tuple(kind for kind in profile.outputs
                    if not (workflow == "ligand.affinity.nesso" and kind == "structures"))
    primary = [kind for kind in outputs if kind not in {"manifest", "report", "candidates"}]
    others = [kind for kind in outputs if kind not in primary]
    kinds = primary[:3] if len(primary) >= 2 else (primary + others)[:3]
    return tuple(labels.get(kind, kind.capitalize()) for kind in kinds), REVIEWS[profile.key][1]


def render_tool_header(title, description, *, eyebrow="", metadata="", links=(), step=False):
    """Return a guide container so each tool can add its own reference material."""
    if step:
        _step_header(title, description, eyebrow, metadata, links)
        return None

    item = None
    setup = st.session_state.get("page") == "Workflow setup"
    if setup:
        from . import tool_browser_ui, tool_presets_ui

        actor = st.session_state.get("_molecular_database_user") or {}
        preset = tool_presets_ui.current_preset(actor)
        rows, _ = tool_presets_ui.tile_rows(preset)
        item = tool_browser_ui.setup_item(st.session_state, rows)
    # Saved work can still open a setup outside the current menu.
    summary = item["summary"] if item else description
    name = item["title"] if item else title
    outputs, review = _result_preview(st.session_state.get("selected_workflow")) if setup else ((), "")
    preview = ""
    if outputs:
        preview = ('<div class="studio-output-preview"><strong>Possible outputs</strong>'
                   f'<span>{escape(" · ".join(outputs))}</span></div>')
    with st.container(horizontal=True, vertical_alignment="top", key="tool-setup-heading"):
        st.html(f'<header class="studio-setup-header"><h1>{escape(name)}</h1>'
                f'<p>{escape(summary)}</p>{preview}</header>')
        guide = st.popover("Tool guide", icon=":material/menu_book:", key="tool-setup-guide")

    parts = [f'<div class="studio-tool-guide"><h3>{escape(name)}</h3>']
    if description and description != summary:
        parts.append(f'<p>{escape(description)}</p>')
    if item:
        parts.append('<dl>')
        for label, values in (("Accepted inputs", item["inputs"]), ("In Pipelines", item["nodes"])):
            if values:
                parts.append(f'<dt>{label}</dt><dd>{escape(" · ".join(values))}</dd>')
        parts.append("</dl>")
    if setup:
        parts.append("<strong>When you submit</strong><p>Studio checks your inputs first. "
                     "The scheduler assigns available resources. A job may wait for a compatible workstation. "
                     "Open My Results to follow its progress.</p>")
    if review:
        parts.append(f'<strong>In My Results</strong><p>{escape(review)}</p>')
    version = item.get("version") if item else None
    if metadata:
        parts.append(f'<p class="studio-tool-meta">{escape(metadata)}</p>')
    if version and version not in str(metadata):
        parts.append(f'<p class="studio-tool-meta">{escape(version)}</p>')
    sources = list(links)
    if item:
        sources.extend((ref.get("title") or ref["short"], ref["url"]) for ref in item["references"])
    if sources:
        parts.append("<strong>Resources</strong>")
        seen = set()
        for label, url in sources:
            if url not in seen:
                parts.append(f'<a href="{escape(url)}" target="_blank" rel="noopener noreferrer">{escape(label)}</a>')
                seen.add(url)
    parts.append("</div>")
    guide.html("".join(parts))
    return guide


def _step_header(title, description, eyebrow, metadata, links):
    parts = ['<header class="studio-tool-header">']
    if eyebrow:
        parts.append(f'<div class="studio-tool-eyebrow">{escape(eyebrow)}</div>')
    parts.append(f"<h2>{escape(title)}</h2><p>{escape(description)}</p>")
    if metadata:
        parts.append(f'<div class="studio-tool-meta">{escape(metadata)}</div>')
    if links:
        anchors = "".join(
            f'<a href="{escape(url)}" target="_blank" rel="noopener noreferrer">{escape(label)}</a>'
            for label, url in links
        )
        parts.append(f'<div class="studio-tool-links">{anchors}</div>')
    st.html("".join([*parts, "</header>"]))

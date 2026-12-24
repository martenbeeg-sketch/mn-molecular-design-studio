"""Compact, read-only presentation of an authorized page of runs."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path

from .result_summary import summarize
from .pipeline_outcome import WITH_ISSUES, completed_with_issues
from .results_calendar_ui import _submission_time
from .run_listing_ui import status_group

# A result can contain every structure in a screen. Never open those files or
# walk artifacts to populate a list, even if a run has no catalog measurements.
SUMMARY_LIMIT = 128 * 1024


def _local_details(row, root):
    """Only for rows returned by the local catalog, never peer-supplied paths."""
    parts = (row.get("task_group"), row.get("run_id"))
    if not all(isinstance(p, str) and p not in {"", ".", ".."} and Path(p).name == p for p in parts):
        return None
    directory = root.joinpath(*parts)
    if row.get("run_dir") != str(directory) or not row.get("result_mtime_ns"):
        return None
    path = directory / "result.json"
    try:
        if path.resolve() != path or not path.is_file():
            return None
        info = path.stat()
        if info.st_size > SUMMARY_LIMIT or info.st_mtime_ns != row["result_mtime_ns"]:
            return None
        with path.open("rb") as stream:
            raw = stream.read(SUMMARY_LIMIT + 1)
        if len(raw) > SUMMARY_LIMIT:
            return None
        return {"result": json.loads(raw)}
    except (OSError, ValueError, RuntimeError):
        return None


def _measurement(fact):
    if fact.field in {"round_number", "best_score_kcal_mol", "best_estimated_dg_reu"}:
        return f"{fact.label} {fact.display}"
    if fact.field == "verified_new_scores_and_poses":
        return f"{fact.display} verified scores and poses"
    label = fact.label[0].lower() + fact.label[1:] if not fact.label[:2].isupper() else fact.label
    if fact.value == 1:
        label = {"Analyses completed": "analysis completed", "Tasks completed": "task completed",
                 "Methods completed": "method completed", "MD analyses": "MD analysis",
                 "Surface analyses": "surface analysis", "Rows scored": "row scored",
                 "Engines completed": "engine completed", "Accepted designs imported": "accepted design imported",
                 }.get(fact.label, label.removesuffix("s"))
    return f"{fact.display} {label}"


def _highlights(summary):
    # Prioritize actual outputs over requests, and surface partial failures
    # without changing the execution status. Never infer a zero from absence.
    def priority(fact):
        if fact.value and fact.field.startswith(("failed_", "error_", "missing_", "unresolved_")):
            return 0
        if fact.field.startswith(("input_", "requested_")) or not fact.value:
            return 2
        return 1

    facts = sorted(summary.measurements, key=priority)
    if facts:
        return [_measurement(m) for m in facts[:2]]
    labels = {"candidates": "Candidate collection", "scores": "Scores", "structures": "Structures",
              "report": "Report", "study": "Study", "sequences": "Sequences", "poses": "Poses"}
    return [text for kind, text in labels.items() if kind in summary.outputs][:2]


def overview_item(row, *, project, tool, name="", status="", files="", workstation="",
                  steps="", collection="", matched_tool="", local_root=None):
    """Only display fields go to the component. References stay on the server."""
    title = str(name or row.get("campaign_name") or tool or "Run")
    state = status or str(row.get("status") or "unknown").replace("_", " ").capitalize()
    group = status_group(state)
    submitted = _submission_time(row.get("created_at"))
    date = submitted.strftime("%d %b %Y · %H:%M") if submitted else ""
    if collection:
        # A collection's first member is not a summary of all its batches.
        facts = [collection]
        tool = f"{tool} · Collection"
    else:
        details = _local_details(row, local_root) if local_root is not None else None
        if completed_with_issues(row, result=(details or {}).get("result"), local_root=local_root):
            state = WITH_ISSUES
        summary = summarize(row, details)
        facts = _highlights(summary)
        if steps:
            facts = [steps, *facts[:1]]
        if group == "Active" and (phase := row.get("current_phase") or row.get("current_engine")):
            facts = [str(phase).replace("_", " "), *facts[:1]]
        if not facts:
            if group == "Needs attention":
                facts = ["Review job details"]
            elif group == "Cancelled":
                facts = ["Stopped early"]
            elif group == "Completed":
                facts = ["Open for details"]
    return {
        "title": title, "tool": tool, "project": project, "date": date, "status": state,
        "issues": state == WITH_ISSUES,
        "matched_tool": matched_tool,
        "group": group, "facts": facts, "files": files, "workstation": workstation,
        "steps": bool(steps), "action": "Jobs" if collection else "Open",
    }


def _choice(event, items, page):
    if not isinstance(event, dict) or event.get("page") != page:
        return None
    index = event.get("index")
    if type(index) is not int or not 0 <= index < len(items):
        return None
    action = event.get("action")
    if action == "open" or (action == "steps" and items[index]["steps"]):
        return index, action
    return None


def render(items, identities, *, key):
    """A click can only target the same ordered set that was displayed."""
    import streamlit as st

    page = sha256(repr(identities).encode()).hexdigest()[:24]
    result = st.components.v2.component(
        "studio_results_overview", html='<div class="runs" role="list" aria-label="Runs"></div>',
        css=_STYLE, js=_SCRIPT,
    )(key=key, data={"page": page, "items": items}, on_choose_change=lambda: None)
    return _choice(result.get("choose"), items, page)

_STYLE = """
.runs {
  container-type:inline-size; font-size:14px; line-height:1.4; font-variant-numeric:tabular-nums;
  --line:color-mix(in srgb,currentColor 14%,transparent);
  --accent:var(--st-primary-color,#226c54);
  border:1px solid var(--line); border-radius:12px; overflow:hidden;
  background:var(--st-background-color,#fff);
}
.row {
  display:grid; grid-template-columns:minmax(0,1.45fr) minmax(0,1fr) minmax(0,1.1fr) minmax(122px,.76fr) 68px;
  align-items:center; gap:16px; padding:14px 18px; position:relative; border-top:1px solid var(--line);
}
.head {border:0; font-size:12px; font-weight:600; padding-block:10px;
       background:color-mix(in srgb, currentColor 4%,transparent)}
.row:not(.head):hover, .row:focus-within {background:color-mix(in srgb,var(--accent) 5%,transparent)}
.cell {display:grid; min-width:0; gap:4px; overflow-wrap:anywhere}
.name {font-size:15px; font-weight:650}
.sub {font-size:12.5px; opacity:.78}
.state {display:flex; align-items:center; gap:7px; font-weight:600; font-size:13px}
.state:before {content:""; width:8px; height:8px; border-radius:50%; flex:none; background:#92989b}
.state[data-group="Completed"]:before {background:#30916d}
.state[data-group="Active"]:before {background:#367fce}
.state[data-group="Needs attention"]:before {background:#d46838}
.actions {display:grid; gap:4px}
button {
  background:transparent; color:inherit; border:1px solid var(--line); font:inherit; font-size:13px;
  font-weight:600; padding:7px 4px; border-radius:7px; cursor:pointer
}
.open:after {content:""; position:absolute; inset:0}
.steps {position:relative; padding:2px; border-color:transparent; text-decoration:underline}
button:hover,.row:hover .open {background:color-mix(in srgb,var(--accent) 10%,transparent); border-color:var(--accent)}
button:focus-visible {outline:2px solid var(--accent); outline-offset:2px}
@container(max-width:850px) {
  .head {display:none}
  .row {grid-template-columns:minmax(0,1.2fr) minmax(0,1fr) minmax(116px,.7fr) 64px; gap:8px 12px; padding:13px 15px}
  .head + .row {border:0}
  .project {grid-row:2; grid-column:1/4; display:flex; flex-wrap:wrap; gap:5px 12px; font-size:12.5px; opacity:.82}
  .actions {grid-column:4; grid-row:1/3}
}
@container(max-width:580px) {
  .row {grid-template-columns:minmax(0,1fr) 105px; align-items:start}
  .project,.facts {grid-column:1; grid-row:auto}
  .result {grid-row:1; grid-column:2}
  .actions {grid-row:2/4; grid-column:2; align-self:center}
  .facts {font-size:13px; display:flex; flex-wrap:wrap; gap:4px 10px}
}
"""

_SCRIPT = """
export default function({data,parentElement,setTriggerValue}) {
  const list=parentElement.querySelector('.runs')
  list.replaceChildren()
  function add(root,cls,text='',tag='div') {
    const child=document.createElement(tag)
    child.className=cls
    child.textContent=text
    root.append(child)
    return child
  }
  const header=add(list,'row head')
  header.setAttribute('aria-hidden','true')
  for(const name of ['Run / tool','Project / submitted','Highlights','Status','']) add(header,'',name)
  data.items.forEach((v,index)=>{
    const row=add(list,'row')
    row.setAttribute('role','listitem')
    const run=add(row,'cell run')
    add(run,'name',v.title)
    if(v.tool!==v.title) add(run,'sub',v.tool)
    if(v.matched_tool) add(run,'sub','Matching step · '+v.matched_tool)
    const project=add(row,'cell project')
    add(project,'',v.project)
    if(v.date) add(project,'sub',v.date)
    const facts=add(row,'cell facts')
    if(!v.facts.length) add(facts,'sub','—')
    v.facts.forEach((text,i)=>add(facts,i?'sub':'',text))
    const result=add(row,'cell result')
    add(result,'state',v.status).dataset.group=v.issues ? 'Needs attention' : v.group
    if(v.files) add(result,'sub',v.files)
    if(v.workstation) add(result,'sub',v.workstation)
    const actions=add(row,'actions')
    function action(label,kind) {
      const button=add(actions,kind,label,'button')
      button.type='button'
      button.setAttribute('aria-label',label+' · '+v.title+' · '+v.tool+' · '+v.date)
      button.onclick=()=>setTriggerValue('choose',{page:data.page,index,action:kind})
    }
    action(v.action,'open')
    if(v.steps) action('Steps','steps')
  })
}
"""

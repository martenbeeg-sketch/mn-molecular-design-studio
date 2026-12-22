"""Preview local defaults without writing jobs or changing scheduler capacity."""

import streamlit as st

from . import calculation_defaults as defaults
from .engine.workflow_engine.core.scheduler import configured_cpu_slots
from .quality_tools import uses_parallel_cpu
from .settings_ui import open_workstations, pending, scope

_KEYS = {"parallel_cpu_workers": "settings-parallel-cpu-workers",
         **{k: "settings-default-" + k for k in defaults.PIPELINE_FIELDS}}


def _fill(values):
    for name, key in _KEYS.items():
        st.session_state[key] = values[name]


def _reload(values):
    st.session_state["calc-base"] = values
    _fill(values)


def _supported_tools():
    from .tool_presets_ui import _inventory

    for tile in _inventory()[0].values():
        modes = [m["label"] for m in tile["registered_modes"] if uses_parallel_cpu(m["workflow"])]
        if modes:
            yield tile["display_title"] + (" · " + ", ".join(modes) if len(modes) < len(tile["registered_modes"]) else "")


def _parallel_jobs(proposal, slots):
    with st.container(border=True):
        st.markdown("**Parallel tools**")
        request, effect = st.columns(2, vertical_alignment="center")
        workers = request.number_input("Default CPU workers per parallel job", 1, 256,
                                       key=_KEYS["parallel_cpu_workers"])
        proposal["parallel_cpu_workers"] = workers
        if slots is not None:
            effect.markdown(f"**{min(workers, slots)} workers per job** · {slots} local CPU slots")
            if workers > slots:
                effect.caption("Limited by this computer’s configured capacity.")
        else:
            effect.caption("Local CPU capacity unavailable. Check the worker configuration.")
        with st.expander("Which tools use this default?"):
            st.caption("Applies when no CPU count is specified. A tool can impose its own limit. "
                       "BinderScope uses up to 64 workers. Pipeline batches can also supply their own CPU count.")
            st.text("  ·  ".join(sorted(_supported_tools(), key=str.casefold)))


def _pipelines(proposal, slots):
    with st.container(border=True):
        st.markdown("**New pipelines**")
        st.caption("Starting requests for New pipeline, including guided setup. Specific step and template settings take priority.")
        cpu, gpu = st.columns(2)
        proposal["cpu_cores"] = cpu.number_input("CPU cores per job", 1, 256, key=_KEYS["cpu_cores"])
        proposal["min_vram_gb"] = gpu.number_input("Minimum free VRAM (GiB)", min_value=0.,
                                                  key=_KEYS["min_vram_gb"])
        if slots is not None and proposal["cpu_cores"] > slots:
            st.warning("This request exceeds local CPU capacity. A job may wait for a larger eligible computer.")
        st.caption("The scheduler selects available GPUs for each step. CPU-only steps do not need a GPU.")
        st.markdown("**When a step uses scheduler batches**")
        concurrency, ram, retries = st.columns(3)
        proposal["max_in_flight"] = concurrency.number_input(
            "Batches in flight", 1, 32, key=_KEYS["max_in_flight"],
            help="Counts queued and running batches for the step. The scheduler still enforces resource limits.")
        proposal["ram_gb"] = ram.number_input("RAM per job (GiB)", min_value=0.,
                                              key=_KEYS["ram_gb"], help="Zero adds no extra RAM request.")
        proposal["retries"] = retries.number_input("Retries per failed batch", 0, 5, key=_KEYS["retries"])
        st.caption("Choose whether to split inputs and how many to include per batch in Pipeline settings.")


def render(actor, home):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    title, queues = st.columns([2, 1], vertical_alignment="center")
    title.subheader("Calculation defaults")
    scope("This computer", "Saved pipelines and submitted jobs keep their settings.")
    if st.session_state.pop("calc-saved", False):
        st.success("Calculation defaults saved on this computer.")
    try:
        current = defaults.load(home)
    except (OSError, ValueError, OverflowError) as exc:
        st.error(f"Cannot read calculation defaults. Check the local settings file. {exc}")
        return
    if _KEYS["parallel_cpu_workers"] not in st.session_state:
        st.session_state["calc-base"] = current
    saved = st.session_state.setdefault("calc-base", current)
    stale = saved != current
    if stale:
        st.warning("Another administrator changed these defaults. Reload to discard your edits and see the new values.")
    try:
        slots = configured_cpu_slots()
    except (ValueError, OSError):
        slots = None
    proposal = {}
    for name, key in _KEYS.items():
        st.session_state.setdefault(key, saved[name])
    _parallel_jobs(proposal, slots)
    _pipelines(proposal, slots)
    dirty = saved != proposal
    pending(dirty)
    queues.button("Scheduler queues", icon=":material/monitoring:", width="stretch", on_click=open_workstations,
                  args=("Queues",), disabled=dirty, key="settings-open-queues")
    save, discard, reset = st.columns([1.5, 1, 1.2])
    if save.button("Save calculation defaults", type="primary", width="stretch",
                   key="settings-save-calculation", disabled=stale or not dirty):
        try:
            defaults.save(home, saved, proposal)
        except (OSError, ValueError, OverflowError) as exc:
            st.error(f"Could not save calculation defaults. {exc}")
        else:
            st.session_state["calc-base"] = proposal
            st.session_state["calc-saved"] = True
            st.rerun()
    discard.button("Reload defaults" if stale else "Discard edits", on_click=_reload, args=(current,), width="stretch",
                   disabled=not dirty and not stale, key="settings-discard-calculation")
    reset.button("Use Studio defaults", on_click=_fill, args=(defaults.factory(),), width="stretch",
                 disabled=stale or proposal == defaults.factory(), key="settings-reset-calculation")

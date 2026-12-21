"""Browse saved MD studies and compare coverage before opening individual reports."""
from __future__ import annotations

import streamlit as st

from .browser_home_ui import _plain
from .ensemble_scope import filtered, reconcile, studies
from .md_browser import experiment_production, study_observations
from . import md_browser_ui

_PAGE = 8
_LIMIT = 4
_STATE = "data-browser-ensemble"
_STYLE = """
<style>
.st-key-ensemble-navigation [data-testid="stButtonGroup"] > div:has(> button) {
    flex-wrap:wrap; overflow:visible; mask-image:none
}
.st-key-ensemble-report-picker [data-testid="stElementContainer"]:first-child {
    min-width:min(100%, 14rem)
}
.st-key-ensemble-comparison {container-type:inline-size}
@container (max-width: 840px) {
    .st-key-ensemble-comparison [data-testid="stHorizontalBlock"] {flex-wrap:wrap}
    .st-key-ensemble-comparison [data-testid="stColumn"] {flex:1 1 calc(50% - 1rem)}
}
@container (max-width: 420px) {
    .st-key-ensemble-comparison [data-testid="stColumn"] {flex-basis:100%}
}
.st-key-ensemble-list [class*="st-key-ensemble-open-"] button {
    justify-content: flex-start; text-align:left; height:auto; padding:.3rem .1rem;
}
[class*="st-key-ensemble-open-"] button>div, [class*="st-key-ensemble-detail-"] button>div {
    justify-content:flex-start; text-align:left
}
[class*="st-key-ensemble-open-"] button :is([data-testid="stMarkdownContainer"],p),
[class*="st-key-ensemble-detail-"] button :is([data-testid="stMarkdownContainer"],p) {
    white-space:normal;overflow-wrap:anywhere;font-weight:600;line-height:1.35
}
.st-key-ensemble-list [class*="st-key-ensemble-line-"] {
    border-top: 1px solid color-mix(in srgb,currentColor 13%,transparent); padding-block:.24rem
}
.st-key-ensemble-list [class*="st-key-ensemble-shortcut-"] button {
    font-size:.82rem; padding:.15rem .5rem; min-height:1.9rem; height:auto
}
.es-stats {font-size:.9rem; display:flex; flex-wrap:wrap; gap:.3rem 1.4rem; margin:.1rem 0 .45rem}
.es-stats b {font-size:1.04rem; color:var(--text-color)}
.es-coverage {display:flex;flex-wrap:wrap;gap:.25rem}
.es-chip {padding:.16rem .45rem; border-radius:.35rem; font-size:.8rem;
 background:color-mix(in srgb,#5188d3 14%,transparent); white-space:nowrap}
.es-chip.energy {background:color-mix(in srgb,#229575 14%,transparent)}
.es-chip.partial {background:color-mix(in srgb,#dd9931 18%,transparent)}
.es-track {display:grid;grid-template-columns:minmax(5rem,auto) 1fr minmax(5rem,auto);
 align-items:center; gap: .75rem; font-size:.86rem; padding:.16rem 0}
.es-track>span:last-child {text-align:right;font-variant-numeric:tabular-nums}
.es-rail {height:.64rem;background:color-mix(in srgb,currentColor 9%,transparent);border-radius:.3rem}
.es-rail i {display:block; height:100%;border-radius:.3rem;background:#4789b8}
</style>"""


def _show(key):
    st.session_state[_STATE]["focus"] = key


def _toggle(key):
    checked = st.session_state[_STATE]["checked"]
    if key in checked:
        checked.remove(key)
    elif len(checked) < _LIMIT:
        checked.append(key)


def _clear():
    st.session_state[_STATE]["checked"] = []


def _reset_filters():
    for field in ("query", "target", "engine", "coverage"):
        st.session_state[_STATE][field] = ""
        st.session_state["ensemble-" + ("search" if field == "query" else field)] = ""
    _change_page(0)


def _change_page(page):
    st.session_state[_STATE]["page"] = page


def _mode(mode):
    st.session_state[_STATE][mode] = True


def _options(label, values, field, state):
    options = ["", *sorted(set(values))]
    selected = state.get(field)
    return st.selectbox(label, options, index=options.index(selected) if selected in options else 0,
                        format_func=lambda value: value or label, label_visibility="collapsed",
                        key="ensemble-" + field)


def _reports(study):
    badges = "".join(f'<span class="es-chip {"" if title == "Analysis" else "energy"}">{title}</span>'
                     for title in study.reports)
    if badges:
        st.html(f'<div class="es-coverage">{badges}</div>')
    else:
        st.caption("No linked analyses")


def _shortcut(identifier, section):
    st.session_state["md-browser-" + identifier + "-section"] = section
    _show(identifier)


def _shortcuts(study):
    with st.container(horizontal=True, vertical_alignment="center", gap="xsmall"):
        if study.segments and "Analysis" in study.reports:
            st.button("Reports", key="ensemble-shortcut-report-" + study.id, icon=":material/show_chart:",
                      help="Explore curves, interactions and residue fluctuations across replicas.",
                      on_click=_shortcut, args=(study.id, "Overview · all replicas"))
        elif not study.segments or not study.reports:
            st.button("Measurements", key="ensemble-shortcut-values-" + study.id,
                      on_click=_shortcut, args=(study.id, "SQL summary"))
        methods = [title for title in study.reports if title != "Analysis"]
        if methods:
            st.button("Energy", key="ensemble-shortcut-energy-" + study.id, icon=":material/scatter_plot:",
                      help=" · ".join(methods), on_click=_shortcut, args=(study.id, "Endpoint energy"))


def _list(state, available):
    all_studies = list(available.values())
    recorded = [s for s in all_studies if s.segments]
    only = sum(s.coverage == "Analysis only" for s in all_studies)
    st.html(f'<div class="es-stats"><span><b>{len(all_studies)}</b> MD studies</span>'
            f'<span><b>{len(recorded)}</b> with production</span>'
            f'<span><b>{only}</b> analysis only</span></div>')
    search, targets, engines, reports = st.columns([1.95, 1.35, 1.25, 1.4], gap="small")
    with search:
        query = st.text_input("Find a study", value=state.get("query", ""), icon=":material/search:",
                              placeholder="Compound, PDB ID, pose or run…", label_visibility="collapsed",
                              key="ensemble-search")
    with targets:
        target = _options("All targets", (s.target for s in all_studies), "target", state)
    with engines:
        engine = _options("All engines", (s.engine for s in all_studies), "engine", state)
    with reports:
        coverage = _options("All records", [v for s in all_studies for v in (s.coverage, *s.reports)],
                            "coverage", state)
    filters = dict(query=query, target=target, engine=engine, coverage=coverage)
    if any(v != state.get(k) for k, v in filters.items()):
        state["page"] = 0
    state.update(filters)
    matches = filtered(all_studies, **filters)
    checked = state["checked"]
    page = state["page"] = min(state.get("page", 0), max(0, (len(matches) - 1) // _PAGE))
    start = page * _PAGE
    with st.container(horizontal=True, vertical_alignment="center", gap="small"):
        count = f"{start+1}–{min(start+_PAGE, len(matches))} of {len(matches)}" if matches else "0 studies"
        st.caption(f"{count}  ·  Open a study or check 2–{_LIMIT} to compare", width="stretch")
        if len(matches) > _PAGE:
            st.button("Previous", key="ensemble-prev", on_click=_change_page, args=(page-1,), disabled=page == 0)
            st.button("Next", key="ensemble-next", on_click=_change_page, args=(page+1,),
                      disabled=start + _PAGE >= len(matches))
        if any(filters.values()):
            st.button("Reset filters", key="ensemble-reset", on_click=_reset_filters)
        if checked:
            from . import browser_shortlist, browser_shortlist_ui

            browser_shortlist_ui.add_checked(st, [browser_shortlist.result(key) for key in checked])
            st.button("Uncheck all", key="ensemble-clear", on_click=_clear, help="Clear checked studies")
        st.button(f"Compare ({len(checked)})", key="ensemble-compare", icon=":material/compare_arrows:",
                  type="primary", on_click=_mode, args=("compare",), disabled=len(checked) < 2)
    if set(checked) - {s.id for s in matches[start:start+_PAGE]}:
        st.caption("Checked across pages and filters · " + " / ".join(_plain(available[k].name) for k in checked))
    if not matches:
        st.info("No studies match. Clear the search or broaden the filters.")
    with st.container(key="ensemble-list", gap="xsmall"):
        for study in matches[start:start+_PAGE]:
            with st.container(key="ensemble-line-" + study.id):
                check, title, production, analyses = st.columns([.32, 4.7, 2.05, 2.64], gap="small",
                                                               vertical_alignment="center")
                key = "ensemble-check-" + study.id
                st.session_state[key] = study.id in checked
                check.checkbox("Compare " + _plain(study.name), key=key, label_visibility="collapsed",
                               disabled=len(checked) >= _LIMIT and study.id not in checked,
                               on_change=_toggle, args=(study.id,))
                title.button(_plain(study.name), type="tertiary", width="stretch", icon=":material/chevron_right:",
                             key="ensemble-open-" + study.id, on_click=_show, args=(study.id,))
                with production:
                    if study.segments:
                        replicas = (f"{study.replicas} replica" + ("s" if study.replicas != 1 else "")
                                    if study.replicas else "Replica unknown")
                        st.caption(f"{replicas} · {study.segments} segment" + ("s" if study.segments != 1 else ""))
                    else:
                        st.html(f'<span class="es-chip partial">{study.coverage}</span>')
                with analyses:
                    _shortcuts(study)
    st.caption("Reports show saved replica plots and interactions. Energy opens recorded endpoint calculations. "
               "Raw trajectories stay on their workstation.")


def _compare(database, user, index, state, available, outcomes):
    from . import ensemble_comparison_ui

    checked = tuple(state["checked"])
    if state.get("comparison_ids") != checked:
        state["comparison_ids"] = checked
        state["comparison_mode"] = "Duration"
        md_browser_ui._remember("ensemble-position", "")
    mode = st.segmented_control("Compare studies", ["Duration", "Dynamics", "Interactions", "Energy"], required=True,
                                default=state["comparison_mode"], key="ensemble-compare-mode",
                                label_visibility="collapsed")
    state["comparison_mode"] = mode
    if mode == "Energy":
        from . import ensemble_energy_ui

        ensemble_energy_ui.compare(database, user, state, [available[k] for k in checked], outcomes)
        return
    if mode in {"Interactions", "Dynamics"}:
        with st.container(key="ensemble-comparison"), st.spinner("Checking saved reports and sources…"):
            ensemble_comparison_ui.render(database, user, index, state, [available[k] for k in checked], outcomes)
        return
    st.markdown("#### Recorded duration by replica")
    st.caption("Each bar shows one production chain on the same scale. Only explicit continuations are linked. "
               "Missing or unverified durations stay unknown.")
    selected = []
    for key in state["checked"]:
        evidence = study_observations(database, user, outcomes[key])
        if not evidence:
            st.warning("A checked study is no longer available. Return to the list and refresh your selection.")
            return
        selected.append((available[key], experiment_production(evidence)))
    maximum = max((row["duration_ns"] or 0 for _, chains in selected for row in chains), default=0)
    for study, chains in selected:
        with st.container(border=True):
            info, plot = st.columns([1, 1.2], vertical_alignment="center")
            with info:
                st.button(_plain(study.name), icon=":material/chevron_right:", type="tertiary",
                          on_click=_show, args=(study.id,), key="ensemble-detail-" + study.id)
                extra = [s for s in (study.target, study.method, study.engine) if s and s not in study.name]
                status = (f"Production · {study.status}" if study.segments else study.coverage)
                st.caption(" · ".join(_plain(s) for s in [*extra, status]))
                _reports(study)
            with plot:
                md_browser_ui.duration_bars(chains, maximum)


def switch_layout():
    state = st.session_state[_STATE]
    state["folders"] = not state.get("folders")
    if state["folders"]:
        # A table request should not fetch a snapshot for the first row.
        st.session_state["data-browser-layout"] = "Table"


def back():
    state = st.session_state.get(_STATE, {})
    if state.get("from_shortlist") and not state.get("focus"):
        return False
    if state.get("from_connections") and state.get("focus") == state["from_connections"]:
        return False
    for field in ("focus", "compare", "folders"):
        if state.pop(field, None):
            return True
    return False


def render(database, user, index, inventory, toolbar):
    st.html(_STYLE)
    state = st.session_state.setdefault(_STATE, {})
    outcomes = {r["id"]: r for r in inventory}
    if state.get("focus") in outcomes:
        from .browser_connections_ui import result_button

        result_button(toolbar, state["focus"])
    available = studies(inventory)
    bioemu = [r for r in inventory if r["outcome_kind"] == "BioEmu ensemble"]
    if bioemu and not state.get("compare"):
        from . import bioemu_ensemble_ui

        selected = state.get("focus")
        if not selected or selected not in outcomes:
            if selected:
                state.pop("focus")
                st.info("The selected system is no longer available.")
            if available:
                state["ensemble_type"] = st.segmented_control(
                    "Ensemble type", ["MD studies", "BioEmu"], default=state.get("ensemble_type", "MD studies"),
                    key="ensemble-type", required=True, label_visibility="collapsed")
            if not available or state.get("ensemble_type") == "BioEmu":
                bioemu_ensemble_ui.list_systems(bioemu, _show)
                return
        elif outcomes[selected]["outcome_kind"] == "BioEmu ensemble":
            bioemu_ensemble_ui.detail(database, user, index, outcomes[selected])
            return
    if reconcile(state, available):
        if state.get("from_shortlist"):
            state.pop("compare", None)
            st.warning("The selected studies changed. Return to your shortlist to choose the studies again.")
            return
        st.info("A study is no longer available in this view. The selection has been updated.")
    if not available:
        st.info("No saved studies in this project. Choose another project on Home or register a saved analysis from Results.")
        return
    if key := state.get("focus"):
        outcome = outcomes[key]
        entry = {"outcome": outcome, "result": outcome["primary"], "id": key}
        state["structure"] = toolbar.toggle("Show structure", key="ensemble-structure",
                                           value=state.get("structure", False))
        detail, viewer = st.columns([1.45, 1]) if state["structure"] else (st.container(), None)
        with detail.container(gap="xsmall"):
            context = md_browser_ui.render_md_study(database, user, index, entry, {}, show_structure=viewer is not None,
                                                    ensemble_name=available[key].name)
        if viewer is not None and context is not None:
            with viewer:
                md_browser_ui.render_md_structure(database, user, entry, context)
    elif state.get("compare"):
        _compare(database, user, index, state, available, outcomes)
    else:
        _list(state, available)

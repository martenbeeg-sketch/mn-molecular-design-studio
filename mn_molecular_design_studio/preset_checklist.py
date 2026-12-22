"""Compact, keyboard-accessible visibility editor for the preset settings page."""
from __future__ import annotations

from collections import Counter
from functools import lru_cache

import streamlit as st
from streamlit.components.v2.get_bidi_component_manager import get_bidi_component_manager

from mn_molecular_design_studio.cluster.tool_presets import HIDDEN, LEVELS

from mn_molecular_design_studio.tool_levels import VIEWS, view_name

_ORDER = (*LEVELS, HIDDEN)


def _column(level):
    return 2 if level == HIDDEN else 0 if level == VIEWS[0] else 1


def _storage_edits(edits):
    # Map the two visible checkbox columns back onto shared preset identifiers.
    indices = [_ORDER.index(level) for level in (*VIEWS, HIDDEN)]
    if not isinstance(edits, dict):
        return {}
    return {k: indices[i] for k, i in edits.items() if type(i) is int and 0 <= i < len(indices)}



def _apply_ticks(options, selected, edits, decisions=False):
    """Merge local rows only. Missing rows can belong to a different workstation."""
    chosen = dict(selected)
    if isinstance(edits, dict):
        for key, index in edits.items():
            if key not in options or type(index) is not int or not 0 <= index < len(_ORDER):
                continue
            if _ORDER[index] == HIDDEN and not decisions:
                chosen.pop(key, None)
            else:
                chosen[key] = _ORDER[index]
    return chosen


def checklist(label, options, selected, key, *, decisions=False, links=None, required=None):
    """Keep row order stable during editing, even when a row changes level."""
    counts = Counter(name for name, _ in options.values())
    keys = list(options)
    required = required or {}
    if not decisions:
        keys.sort(key=lambda k: (min(_column(selected.get(k, HIDDEN)), _column(required.get(k, HIDDEN))),
                                 *reversed(options[k]), k))
    rows = []
    for k in keys:
        title, category = options[k]
        rows.append([k, title if counts[title] == 1 else f"{title} ({k})", category,
                     _column(selected.get(k, HIDDEN)), (links or {}).get(k, "")])
    state = st.session_state.get(key, {})
    matrix = _register(get_bidi_component_manager())
    data = {"scope": key, "label": label, "rows": rows, "levels": [view_name(level) for level in VIEWS],
            "decisions": decisions, "edits": state.get("edits", {}),
            "required": {k: _column(v) for k, v in required.items()}}
    result = matrix(key=key, data=data, default={"edits": {}}, on_edits_change=lambda: None)
    if missing := selected.keys() - options.keys():
        st.caption(f"{len(missing)} unavailable here, kept for other computers.")
    chosen = _apply_ticks(options, selected, _storage_edits(result.edits), decisions)
    if decisions and result.edits:
        # Keep dependent controls at or after Report, even for an old middle tier.
        return {key: (*VIEWS, HIDDEN)[_column(level)] for key, level in chosen.items()}
    return chosen


def student_selection(label, options, selected, key):
    """One checkbox per tool. Keep unavailable peer tools on the stored menu."""
    rows = [[k, title, category, 0 if k in selected else 1, detail]
            for k, (title, category, detail) in options.items()]
    rows.sort(key=lambda row: (row[3], row[2], row[1], row[0]))
    matrix = _register(get_bidi_component_manager())
    state = st.session_state.get(key, {})
    data = {"scope": key, "label": label, "levels": ["Include"], "rows": rows, "edits": state.get("edits", {})}
    result = matrix(key=key, data=data, default={"edits": {}}, on_edits_change=lambda: None)
    return {row[0] for row in rows if result.edits.get(row[0], row[3]) == 0}


def category_selection(rows, key):
    """Reuse the searchable tick list for moving whole linked groups."""
    matrix = _register(get_bidi_component_manager())
    state = st.session_state.get(key, {})
    data = {"scope": key, "label": "Tiles and nodes", "groups": True,
            "rows": rows, "levels": ["Move"], "edits": state.get("edits", {})}
    result = matrix(key=key, data=data, default={"edits": {}}, on_edits_change=lambda: None)
    return {row[0] for row in rows if result.edits.get(row[0]) == 0}


@lru_cache(maxsize=1)
def _register(_manager):
    # Register once per Streamlit runtime, including when imported before startup.
    return st.components.v2.component("studio_preset_checklist", html=_HTML, css=_CSS, js=_JS)


_HTML = """
<div class="editor">
  <div class="filters">
    <input type="search" placeholder="Search by name or category">
    <select aria-label="Filter by category"></select>
    <label><input type="checkbox"> Selected only</label>
  </div>
  <div class="actions" hidden>
    <select aria-label="Change filtered rows">
      <option value="">Change filtered rows…</option>
      <option value="0">Compact and Full</option>
      <option value="1">Full only</option>
      <option value="2">Hide</option>
    </select>
    <button class="apply" type="button" disabled>Apply</button>
    <span class="locked"></span>
    <button class="clear" type="button">Clear filters</button>
  </div>
  <div class="scroll">
    <table><thead><tr></tr></thead><tbody></tbody></table>
    <p role="status" hidden>No matches. Try another search or clear the filter.</p>
  </div>
</div>
"""

_CSS = """
.editor { font-size: .9rem; --line: var(--st-border-color, #d6dbe0);
    --accent: var(--st-primary-color, #19775d); container-type: inline-size; }
.actions:not([hidden]), .filters:not([hidden]) { display: flex; flex-wrap: wrap; align-items: center;
    gap: .6rem 1rem; margin-bottom: .6rem; }
button { font:inherit; border:1px solid var(--line); padding:.42rem .65rem;
    color:var(--accent); background:transparent; border-radius:.45rem; cursor:pointer; }
button:disabled { opacity:.5; cursor:default; }
button:enabled:hover { border-color:var(--accent); }
.actions .clear { margin-left:auto; }
.actions .locked { font-size:.8rem; }
input[type=search] { flex: 1; min-width: 10rem; }
select { width: min(16rem, 100%); }
select option { background: var(--st-background-color, white); }
select, input[type=search] { font: inherit; color: inherit;
    background: transparent; padding: .5rem .7rem; border: 1px solid var(--line); border-radius: .5rem; }
input[type=checkbox] { width: 1.12rem; height: 1.12rem; margin: 0;
    cursor: pointer; accent-color: var(--accent); }
label { display: flex; align-items: center; justify-content: center; gap: .4rem; cursor: pointer; }
.scroll { overflow: auto; max-height: 23rem; scroll-padding-top: 3.2rem;
    border: 1px solid var(--line); border-radius: .5rem; }
table { border-spacing: 0; width: 100%; }
thead { position: sticky; top: 0; background: var(--st-secondary-background-color, #f1f4f7); }
th, td { padding: 0; border-bottom: 1px solid var(--line); }
th { text-align: left; padding: .45rem .75rem; overflow-wrap: anywhere; }
thead th { font-size: .85rem; font-weight: 600; }
thead th:not(:first-child) { width: 17%; text-align: center; min-width: 6rem; }
thead small { display: inline-block; font-size: .79rem; min-width: 1.4rem; border-radius: 1rem;
    padding: .07rem .3rem; background: color-mix(in srgb, var(--accent) 12%, transparent); }
tbody th { font-weight: 500; }
small { margin-left: .55rem; }
tbody small { opacity: .73; font-weight: 400; }
td label { min-height: 2.45rem; }
td label:has(:disabled), input:disabled { cursor: default; }
input:disabled:checked { appearance: none; display: grid; place-content: center;
    border-radius: .2rem; background: color-mix(in srgb, var(--accent) 15%, transparent);
    border: 1px solid var(--accent); }
input:disabled:checked::before { content: ""; width: .3rem; height: .58rem;
    border: solid var(--accent); border-width: 0 .14rem .14rem 0; transform: translateY(-.05rem) rotate(45deg); }
.related { display: block; font-size: .79rem; font-weight: normal; opacity: .8; margin-top: .13rem; }
.group-category { padding: .3rem .6rem; width: 28%; overflow-wrap: anywhere; }
thead th.group-category { text-align: left; width: 28%; }
@container (max-width: 30rem) {
    .related { font-size: .71rem; }
    select { width: 100%; }
    input[type=search] { flex-basis: 100%; }
    thead th.group-category { min-width: 4rem; }
}
tr:hover, tr:focus-within { background: color-mix(in srgb, var(--accent) 5%, transparent); }
td label:hover { background: color-mix(in srgb, var(--accent) 9%, transparent); }
p { padding: .5rem .75rem; }
@container (max-width: 44rem) {
    small { display: block; margin: .1rem 0 0; }
    thead th small { display: block; width: fit-content; margin-inline: auto; }
    th { padding: .35rem; }
    thead th:not(:first-child) { min-width: 4.7rem; }
    thead th { font-size: .76rem; }
}
@container (max-width: 30rem) {
    thead th:not(:first-child) { min-width: 2.65rem; }
    thead th span { display: none; }
    thead th::before { content: attr(data-short); }
    tbody th small { display: none; }
}
"""

_JS = """
export default function({data, parentElement, setStateValue}) {
    const editor = parentElement.querySelector('.editor');
    // Keep focus, scroll and pending clicks across Streamlit reruns.
    editor.required = new Map(Object.entries(data.required || {}));
    if (editor.dataset.scope === data.scope) {
        editor.update(data.rows);
        return;
    }
    editor.dataset.scope = data.scope;
    const head = editor.querySelector('thead tr');
    const body = editor.querySelector('tbody');
    head.replaceChildren();
    body.replaceChildren();
    const search = editor.querySelector('[type=search]');
    const selected = editor.querySelector('.filters [type=checkbox]');
    const filter = editor.querySelector('.filters select');
    const actions = editor.querySelector('.actions');
    const change = actions.querySelector('select');
    const apply = actions.querySelector('.apply');
    const bulk = data.levels.length === 2 && !data.decisions;
    change.hidden = apply.hidden = !bulk;
    change.value = '';
    filter.replaceChildren(new Option('All categories', ''));
    const categories = [...new Set(data.rows.map(row => row[2]).filter(Boolean))];
    categories.sort((a, b) => a.localeCompare(b)).forEach(name => filter.add(new Option(name, name)));
    const empty = editor.querySelector('[role=status]');
    editor.querySelector('.filters').hidden = Boolean(data.decisions);
    search.value = '';
    selected.checked = false;
    search.setAttribute('aria-label', 'Search ' + data.label.toLowerCase());
    editor.querySelector('table').setAttribute('aria-label', data.label);
    const add = (parent, tag, text = '') => {
        const child = document.createElement(tag);
        child.textContent = text;
        parent.append(child);
        return child;
    };
    const total = add(head, 'th', data.label);
    if (data.groups) add(head, 'th', 'Category').className = 'group-category';
    const counts = data.levels.map(level => {
        const th = add(head, 'th');
        th.dataset.short = data.groups ? level : level.slice(0, 3);
        th.title = data.groups ? 'Total groups selected' : 'Total selected at ' + level + ' across the entire preset';
        add(th, 'span', level);
        return add(th, 'small');
    });
    const compact = text => text.toLowerCase().replace(/[-_ .]/g, '');
    const edits = new Map(Object.entries(data.edits));
    const rows = data.rows.map(([id, title, category, initial, related]) => {
        const tr = add(body, 'tr');
        const name = add(tr, 'th', title);
        name.scope = 'row';
        if (data.groups) add(tr, 'td', category).className = 'group-category';
        else if (category) add(name, 'small', category);
        const detail = related ? add(name, 'span', related) : null;
        if (detail) detail.className = 'related';
        const boxes = data.levels.map((level, i) => {
            const box = add(add(add(tr, 'td'), 'label'), 'input');
            box.type = 'checkbox';
            box.setAttribute('aria-label', title + ' · ' + level);
            box.onchange = () => {
                const minimum = box.checked ? i : i + 1;
                const forced = editor.required.get(id) ?? counts.length;
                edits.set(id, minimum >= forced ? counts.length : minimum);
                // Branch controls depend on Report at the same or an earlier level.
                if (data.decisions) {
                    for (const row of rows) {
                        if (id === 'report' && row.minimum() < minimum) edits.set(row.id, minimum);
                        if (row.id === 'report' && row.minimum() > minimum) edits.set('report', minimum);
                    }
                }
                refresh();
                setStateValue('edits', Object.fromEntries(edits));
            };
            return box;
        });
        return {id, tr, boxes, category, detail, text: compact([title, category, related, id].join(' ')),
                minimum: () => Math.min(edits.get(id) ?? initial, editor.required.get(id) ?? counts.length)};
    });
    // Never edit linked rows in bulk. Their independent fallbacks must survive a later tile removal.
    const editable = () => rows.filter(row => !row.tr.hidden && !editor.required.has(row.id));
    function refresh() {
        const query = compact(search.value.trim());
        const totals = counts.map(() => 0);
        let visible = 0;
        for (const row of rows) {
            const minimum = row.minimum();
            row.tr.hidden = !row.text.includes(query) || (filter.value && filter.value !== row.category)
                            || (selected.checked && minimum >= counts.length);
            if (!row.tr.hidden) visible++;
            row.boxes.forEach((box, i) => {
                box.checked = i >= minimum;
                box.disabled = i >= (editor.required.get(row.id) ?? counts.length);
                box.parentElement.title = box.disabled ? 'Included by a selected tile. Change the tile first.' : '';
                if (box.checked) totals[i]++;
            });
        }
        empty.hidden = visible > 0;
        actions.hidden = data.decisions || !(query || filter.value || selected.checked);
        if (bulk && !actions.hidden) {
            const count = editable().length;
            actions.querySelector('.locked').textContent = count < visible ?
                (visible - count) + ' linked rows unchanged' : '';
            apply.disabled = !change.value || !count;
            apply.textContent = 'Apply to ' + count;
        }
        total.textContent = data.label;
        if (!data.decisions) add(total, 'small', visible === rows.length ? visible : visible + ' of ' + rows.length);
        counts.forEach((cell, i) => {
            cell.textContent = totals[i];
            cell.parentElement.setAttribute('aria-label', data.levels[i] + ', ' + totals[i] + ' selected');
        });
    }
    const index = new Map(rows.map(row => [row.id, row]));
    editor.update = updates => {
        for (const [id, title, category, , related] of updates) {
            const row = index.get(id);
            if (row?.detail && row.detail.textContent !== related) {
                row.detail.textContent = related;
                row.text = compact([title, category, related, id].join(' '));
            }
        }
        refresh();
    };
    change.onchange = refresh;
    apply.onclick = () => {
        if (!bulk || actions.hidden || !change.value) return;
        for (const row of editable()) edits.set(row.id, Number(change.value));
        change.value = '';
        refresh();
        setStateValue('edits', Object.fromEntries(edits));
    };
    actions.querySelector('.clear').onclick = () => {
        search.value = filter.value = '';
        selected.checked = false;
        search.focus();
        refresh();
    };
    search.oninput = selected.onchange = filter.onchange = () => {
        change.value = '';
        refresh();
    };
    refresh();
}
"""

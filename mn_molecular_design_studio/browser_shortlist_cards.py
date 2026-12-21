"""Small, read-only previews for the visible shortlist page."""
from __future__ import annotations

import base64
import hashlib
from html import escape
import json
from pathlib import Path
import sqlite3

import streamlit as st

from . import browser_shortlist as lists
from .protein_scope import native_scores


@st.cache_data(show_spinner=False, max_entries=128)
def _trace(data, fmt):
    """Project the first model's observed C-alpha trace, breaking at gaps."""
    import gemmi

    if fmt in ("cif", "mmcif"):
        model = gemmi.make_structure_from_block(gemmi.cif.read_string(data).sole_block())[0]
    else:
        model = gemmi.read_pdb_string(data)[0]
    chains = [[r.get_ca().pos for r in chain if r.get_ca()] for chain in model]
    points = [p for chain in chains for p in chain]
    if len(points) < 2 or len(points) > 4000:
        return None, []
    left, top = min(p.x for p in points), min(p.y for p in points)
    w, h = max(p.x for p in points) - left, max(p.y for p in points) - top
    scale = min(94 / max(w, 1), 66 / max(h, 1))
    paths = []
    for i, chain in enumerate(chains):
        color = ("#227361", "#5469ad", "#b57533", "#9666a8")[i % 4]
        path = []
        previous = None
        for p in chain:
            move = previous is None or previous.dist(p) > 4.5
            x, y = 52 + (p.x-left-w/2)*scale, 38 - (p.y-top-h/2)*scale
            path.append(f'{"M" if move else "L"}{x:.1f} {y:.1f}')
            previous = p
        if path:
            paths.append(f'<path d="{" ".join(path)}" stroke="{color}" />')
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 104 76" fill="none" '
           'stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">' + "".join(paths) + "</svg>")
    count = len(paths)
    return "data:image/svg+xml;base64," + base64.b64encode(svg.encode()).decode(), [
        f"{count} chain" + ("s" if count != 1 else ""), f"{len(points):,} Cα"]


def _model(database, user, conn, pick):
    _, sid, mid, group, _, oid, digest = pick.ref
    image, facts = None, []
    if sid and digest:
        row = database.selection_structures(conn, user, [sid])[sid]
        path = Path(row["path"])
        if (row["molecule_id"] == mid and row["format"] in ("cif", "mmcif", "pdb")
                and path.is_absolute() and path.is_file() and path.stat().st_size <= 4_000_000):
            data = database._verified_structure_content(row, path)
            if hashlib.sha256(data).hexdigest() == digest:
                image, facts = _trace(data, row["format"])
    if oid:
        row = conn.execute("""SELECT metrics FROM molecule_observations
            WHERE id=? AND molecule_id=? AND group_id=? AND
            (?='' OR json_extract(context, '$.representation_id')=?)""", (oid, mid, group, sid or "", sid)).fetchone()
        if row:
            metrics = json.loads(row["metrics"])
            for key, label, value in native_scores(metrics):
                prefix = "Oracle " if key.startswith("oracle_ppi.") else ""
                facts.append(f"{prefix}{label} {value:.3g}")
    return image, facts[:4]


def _pose(row):
    from .small_molecule_scope_ui import _thumbnail

    facts = []
    if row.get("Score") is not None:
        facts.append(f'{row["Score"]:.4g} {row.get("unit") or "score"}')
    for key in ("PoseBusters", "Interactions", "H-bonds", "Pharmit (%)"):
        if (v := row.get(key)) is not None:
            facts.append(f"{key} {v:g}" if isinstance(v, float) else f"{key} {v}")
    return _thumbnail(row["identity"][1]), facts[:4]


def previews(picks, database, user, filters, groups, items):
    """The caller supplies only current, authorized rows. Never fetch remote files here."""
    result = {}
    try:
        poses = lists.resolve_poses(picks, groups, database, user, filters, measurements=True)
        for pick, row in poses.items():
            result[pick] = _pose(row)
        models = [p for p in picks if p.kind == "model"]
        if models:
            allowed = set(database._visible_ids(user, collection="all", **filters))
            with database.connection() as conn:
                for pick in models:
                    if pick.ref[3] in allowed:
                        try:
                            result[pick] = _model(database, user, conn, pick)
                        except (OSError, ValueError, RuntimeError, IndexError, KeyError, ImportError):
                            continue
    except (OSError, ValueError, sqlite3.Error, ImportError):
        pass
    for p in picks:
        if p.key in items and p not in result:
            e = items[p.key].evidence
            runs = [f"{len(e.runs)} recorded run" + ("s" if len(e.runs) != 1 else "")] if e.runs else []
            result[p] = None, [*e.reports, *runs]
    return result


def card(row, preview, badge=""):
    image, facts = preview or (None, [])
    alt = "Compound drawing" if row.scope == "small" else "Observed Cα trace"
    thumb = f'<img src="{image}" alt="{alt}" />' if image else ""
    chips = "".join(f'<span>{escape(f)}</span>' for f in facts)
    return (f'<div class="shortlist-info {row.scope}{" preview" if image else ""}">{thumb}<div>'
            f'<strong>{escape(row.label)}</strong><div class="detail">{escape(row.detail)}</div>'
            f'<div class="facts">{badge}{chips}</div></div></div>')

"""Add interaction-type visibility controls to PandaMap's HTML reports."""
from __future__ import annotations

import re

_LEGEND_START = "var legend = document.createElement('div');"
_LEGEND_END = "document.getElementById('container').appendChild(legend);"
_CONTACT_START = re.compile(r"(?m)^[ \t]*viewer\.addCylinder\(")
_CONTACT_ID = re.compile(r"\bselectInteraction\((\d+)\);")

_FILTERS = r"""
    const studioInteractionShapes = new Map();
    const studioInteractionTypes = new Map(interactionList.map(contact => [
        contact.id, contact.label.replace(/\s+\d+(?:\.\d+)?\s+Å$/, '')
    ]));

    function registerStudioInteraction(id, draw) {
        const type = studioInteractionTypes.get(id);
        const shapes = studioInteractionShapes.get(type) || [];
        function addShape(method, spec) {
            shapes.push({shape: viewer[method](spec), clickable: Boolean(spec.clickable)});
        }
        draw(spec => addShape('addCylinder', spec), spec => addShape('addSphere', spec));
        studioInteractionShapes.set(type, shapes);
    }

    function addStudioInteractionFilters(legend) {
        legend.style.maxHeight = 'calc(100% - 85px)';
        legend.style.overflowY = 'auto';
        for (const row of legend.querySelectorAll(':scope > div')) {
            const type = row.textContent.trim();
            const shapes = studioInteractionShapes.get(type) || [];
            const checkbox = document.createElement('input');
            checkbox.type = 'checkbox';
            checkbox.checked = shapes.length > 0;
            checkbox.disabled = shapes.length === 0;
            checkbox.style.marginRight = '6px';
            checkbox.addEventListener('change', () => {
                for (const {shape, clickable} of shapes) {
                    shape.updateStyle({hidden: !checkbox.checked, clickable: checkbox.checked && clickable});
                }
                clearSelection();
            });

            const label = document.createElement('label');
            label.style.cssText = row.style.cssText;
            label.style.cursor = checkbox.disabled ? 'default' : 'pointer';
            if (checkbox.disabled) {
                label.style.opacity = '0.55';
                label.title = 'No contacts of this type in this frame';
            }
            label.append(checkbox, ...row.childNodes);
            row.replaceWith(label);
        }
    }
"""


def with_interaction_filters(report: str) -> str:
    """Make the legend interactive while preserving PandaMap's contact geometry."""
    legend_start = report.find(_LEGEND_START)
    if "function addStudioInteractionFilters(" in report or legend_start < 0:
        return report
    legend_end = report.find(_LEGEND_END, legend_start)
    if legend_end < 0 or "var interactionList = [" not in report[:legend_start]:
        return report
    legend_end += len(_LEGEND_END)

    # PandaMap emits one cylinder and its visible/clickable spheres per
    # interaction. Its selection callback identifies the contact even when
    # two different contact types use the same color.
    before_legend = report[:legend_start]
    starts = [match.start() for match in _CONTACT_START.finditer(before_legend)] + [legend_start]
    groups = []
    for start, stop in zip(starts, starts[1:]):
        contact = before_legend[start:stop]
        identifiers = _CONTACT_ID.findall(contact)
        if len(identifiers) != 1:
            return report
        draw = contact.replace("viewer.addCylinder(", "addCylinder(").replace("viewer.addSphere(", "addSphere(")
        groups.append(f"\n    registerStudioInteraction({identifiers[0]}, (addCylinder, addSphere) => {{\n{draw}    }});\n")

    return (
        report[:starts[0]] + _FILTERS + "".join(groups) + report[legend_start:legend_end]
        + "\n    addStudioInteractionFilters(legend);" + report[legend_end:]
    )

"""Names shared by Run setup, submitted steps, Results and recovery."""
from collections import Counter


def step_labels(graph, catalog=None):
    """Number repeated labels in canvas order, independent of execution and output order."""
    labels = {}
    for node in graph.get("nodes") or []:
        if not isinstance(node, dict) or not isinstance(node.get("id"), str):
            continue
        data = node.get("data") or {}
        label = data.get("label") or (catalog or {}).get(data.get("kind"), {}).get("label")
        if label:
            labels[node["id"]] = label
    counts = Counter(labels.values())
    seen = Counter()
    for key, label in labels.items():
        if counts[label] > 1:
            seen[label] += 1
            labels[key] = f"{label} · {seen[label]}"
    return labels


def prediction_label(task):
    """Only use explicit display names, never substitute molecular data or file paths."""
    if not isinstance(task, dict):
        return ""
    label = task.get("name")
    compound = task.get("compound_name")
    if not isinstance(label, str) or not label or any(char in label for char in "/\\\r\n"):
        return ""
    if isinstance(compound, str) and compound:
        if label.endswith(f"_{compound}"):
            return f"{label.removesuffix(f'_{compound}')} + {compound}"
        if label == "cofold_task" and not any(char in compound for char in "/\\\r\n"):
            return compound
    return "Configured molecules" if label == "cofold_task" else label


def recorded_predictions(state, sources):
    """Use the submitted tasks, even if the draft or original dataset has changed."""
    params = (state.get("execution_specification") or {}).get("effective_parameters") or {}
    tasks = params.get("tasks")
    if not isinstance(tasks, list) or not tasks:
        return [], ""
    paired = any((source.get("molecule_task") or {}).get("compound_set_file") for source in sources)
    return tasks, "sequence–compound pair" if paired else "input"

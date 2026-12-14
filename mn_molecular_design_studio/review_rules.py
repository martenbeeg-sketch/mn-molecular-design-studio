"""Ordered, data-only review rules. No code execution, job callbacks or access to tool parameters."""
from __future__ import annotations

import fcntl
import hashlib
import json
import uuid
from dataclasses import asdict, dataclass

from mn_molecular_design_studio.cluster.config import atomic_json
from mn_molecular_design_studio.runtime import app_home

FIELDS = ("Status", "Name", "ID", "Issues", "Decision")
TESTS = ("is", "is not", "contains", "starts with", "is blank", "has extra spaces", "at least", "below")
ACTIONS = ("Continue", "Review", "Ready", "Skip", "Trim name", "Reduce spaces", "Strip prefix")
MAX_STEPS = 20
MAX_REPEAT = 16


@dataclass(frozen=True)
class Rule:
    order: int
    mode: str
    field: str
    test: str
    value: str = ""
    then: str = "Review"
    otherwise: str = "Continue"
    limit: int = 8

    def validate(self):
        if type(self.order) is not int or not 1 <= self.order <= 999:
            raise ValueError("Give each rule an order from 1 to 999.")
        if self.mode not in ("If", "While") or self.field not in FIELDS or self.test not in TESTS:
            raise ValueError("Choose a rule type, field and comparison.")
        if self.then not in ACTIONS or self.otherwise not in ACTIONS:
            raise ValueError("Choose an action for each branch.")
        if type(self.limit) is not int or not 1 <= self.limit <= MAX_REPEAT:
            raise ValueError(f"Choose a loop limit between 1 and {MAX_REPEAT}.")
        if not isinstance(self.value, str) or len(self.value) > 100:
            raise ValueError("Use up to 100 characters for the comparison value.")
        if self.test in ("is blank", "has extra spaces"):
            if self.value:
                raise ValueError("Clear Value for this comparison.")
        elif not self.value.strip():
            raise ValueError("Enter a comparison value.")
        if self.field == "Issues":
            if self.test not in ("is", "is not", "at least", "below") or not self.value.isascii() or not self.value.isdigit():
                raise ValueError("Compare Issues to a whole number using is, is not, at least or below.")
        elif self.test in ("at least", "below"):
            raise ValueError("Numeric comparisons require the Issues field.")
        if self.otherwise == "Strip prefix" or (self.then == "Strip prefix" and
                (self.field, self.test) != ("Name", "starts with")):
            raise ValueError("Use Strip prefix in Then with Name starts with.")
        if self.mode == "While" and (self.otherwise != "Continue" or self.then not in ("Trim name", "Reduce spaces", "Strip prefix")):
            raise ValueError("While needs a name cleanup action and Else set to Continue.")

    def matches(self, record):
        current = record[self.field]
        if self.field == "Issues":
            number = int(self.value)
            return {"is": current == number, "is not": current != number,
                    "at least": current >= number, "below": current < number}[self.test]
        if self.test == "is blank":
            return not current.strip()
        if self.test == "has extra spaces":
            return "  " in current
        if self.test == "starts with":
            return current.startswith(self.value)
        if self.test == "contains":
            return self.value in current
        return (current == self.value) == (self.test == "is")


def compile_rules(rows):
    if not isinstance(rows, list) or not 1 <= len(rows) <= MAX_STEPS:
        raise ValueError(f"Use 1 to {MAX_STEPS} rules.")
    rules = {}
    for index, row in enumerate(rows, 1):
        try:
            rule = Rule(**row)
            rule.validate()
            if rule.order in rules:
                raise ValueError("Each rule needs a different order.")
        except TypeError as exc:
            raise ValueError(f"Row {index} has missing or unknown fields.") from exc
        except ValueError as exc:
            raise ValueError(f"Row {index} · {exc}") from exc
        rules[rule.order] = rule
    return tuple(rules[key] for key in sorted(rules))


def _act(record, action, value):
    if action == "Trim name":
        record["Name"] = record["Name"].strip()
    elif action == "Reduce spaces":
        record["Name"] = record["Name"].replace("  ", " ")
    elif action == "Strip prefix":
        record["Name"] = record["Name"].removeprefix(value)
    elif action != "Continue":
        record["Decision"] = action


def review(rules, *, name, identifier, status, issues):
    record = {"Name": str(name or ""), "ID": str(identifier if identifier is not None else ""),
              "Status": str(status or ""), "Issues": issues, "Decision": "Unmarked"}
    trace = []
    for rule in rules:
        if rule.mode == "If":
            matched = rule.matches(record)
            action = rule.then if matched else rule.otherwise
            _act(record, action, rule.value)
            trace.append(f"{rule.order} {'then' if matched else 'else'} · {action}")
            continue
        count = 0
        while rule.matches(record):
            before = record["Name"]
            if count == rule.limit:
                trace.append(f"{rule.order} stopped at limit {count}")
                break
            _act(record, rule.then, rule.value)
            count += 1
            if len(record["Name"]) >= len(before):
                trace.append(f"{rule.order} stopped without progress")
                break
        else:
            trace.append(f"{rule.order} repeated {count}")
            continue
        # A later Ready action must never mask an unfinished loop.
        record["Decision"] = "Review"
        break
    return {**record, "Original name": str(name or ""), "Trace": " → ".join(trace)}


def _folder(owner):
    if not isinstance(owner, str) or not owner.strip():
        raise ValueError("Sign in to save review rules.")
    return app_home() / "review-rules" / hashlib.sha256(owner.encode()).hexdigest()


def _rule_path(owner, name):
    if not isinstance(name, str) or not name.strip() or len(name) > 80:
        raise ValueError("Give the rules a name of up to 80 characters.")
    digest = hashlib.sha256(name.strip().casefold().encode()).hexdigest()
    return _folder(owner) / (digest + ".json")


def load_programs(owner):
    programs = {}
    for path in _folder(owner).glob("*.json"):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if (data["schema"] != 1 or _rule_path(owner, data["name"]) != path
                    or not isinstance(data["revision"], str) or not data["revision"]):
                continue
            compile_rules(data["rules"])
            programs[data["name"]] = data
        except (ValueError, KeyError, TypeError, RecursionError):
            continue
    return programs


def save_program(owner, name, rows, expected_revision=None):
    path = _rule_path(owner, name)
    rules = compile_rules(rows)
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    with path.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            current = json.loads(path.read_text(encoding="utf-8"))
        except FileNotFoundError:
            revision = None
        else:
            if not isinstance(current, dict) or not current.get("revision") or current.get("schema") != 1:
                raise ValueError("The saved rules are unreadable. Use a new name.")
            revision = current["revision"]
        if revision != expected_revision:
            raise ValueError("These rules already exist or changed in another tab. Reload or save under a new name.")
        program = {"schema": 1, "name": name.strip(), "revision": uuid.uuid4().hex,
                   "rules": [asdict(rule) for rule in rules]}
        atomic_json(path, program)
        return program

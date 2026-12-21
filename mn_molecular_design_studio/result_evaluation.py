"""Personal criteria applied only to an already authorized result projection."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
import operator


def number(value):
    if isinstance(value, bool):
        return None
    try:
        result = float(value)
    except (ValueError, TypeError, OverflowError):
        return None
    return result if isfinite(result) else None


NUMERIC = {"≥": operator.ge, "≤": operator.le, ">": operator.gt, "<": operator.lt, "=": operator.eq}
TEXT = ("contains", "is", "does not contain")
PRESENCE = ("is missing", "is present")


def missing(value, numeric):
    if numeric:
        return number(value) is None
    return value is None or str(value).strip().casefold() in {"", "—", "nan", "n/a", "none"}


@dataclass(frozen=True)
class Criterion:
    field: str
    test: str
    value: float | str | None = None

    def matches(self, value, numeric):
        absent = missing(value, numeric)
        if self.test in PRESENCE:
            return absent == (self.test == "is missing")
        if absent:
            return False
        if numeric:
            return NUMERIC[self.test](number(value), self.value)
        term = self.value.strip().casefold()
        text = str(value).strip().casefold()
        if self.test == "is":
            return term == text
        return (term in text) == (self.test == "contains")

    def validate(self, fields, numeric):
        if self.field not in fields:
            raise ValueError("This measurement is unavailable in this result.")
        if self.test in PRESENCE:
            return
        if self.field in numeric:
            if self.test not in NUMERIC or not isinstance(self.value, (float, int)) or number(self.value) is None:
                raise ValueError("Enter a finite threshold for the selected measurement.")
        elif self.test not in TEXT or not isinstance(self.value, str) or not self.value.strip():
            raise ValueError("Enter the text to match.")


@dataclass(frozen=True)
class Outcome:
    matches: list[int]
    counts: list[int]
    missing: list[int]


def evaluate(rows, rules, numeric, *, match_any=False):
    """Select original positions. Count each criterion independently of the others."""
    if not rules:
        return Outcome(list(range(len(rows))), [], [])
    fields = {k for row in rows for k in row}
    for rule in rules:
        rule.validate(fields, numeric)
    counts, gaps = [0] * len(rules), [0] * len(rules)
    matches = []
    for index, row in enumerate(rows):
        votes = 0
        for n, rule in enumerate(rules):
            value = row.get(rule.field)
            is_number = rule.field in numeric
            gaps[n] += missing(value, is_number)
            hit = rule.matches(value, is_number)
            counts[n] += hit
            votes += hit
        if votes and (match_any or votes == len(rules)):
            matches.append(index)
    return Outcome(matches, counts, gaps)

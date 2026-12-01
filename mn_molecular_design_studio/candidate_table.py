"""Page normalized candidate collections without loading structures or full evidence."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import sys
from contextlib import closing
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from mn_molecular_design_studio.engine.workflow_engine.core.candidates import candidates_jsonl_path, normalize_stage


class TableQuery(BaseModel):
    model_config = ConfigDict(extra="forbid")
    offset: int = Field(default=0, ge=0, le=2**63 - 1)
    limit: int = Field(default=50, ge=1, le=200)
    query: str = Field(default="", max_length=200)
    stage: str | None = Field(default=None, max_length=120)
    tool: str | None = Field(default=None, max_length=120)
    sort_by: str = Field(default="recorded", max_length=200)
    direction: Literal["asc", "desc"] = "asc"
    metric: str | None = Field(default=None, max_length=193)
    minimum: float | None = Field(default=None, allow_inf_nan=False)
    maximum: float | None = Field(default=None, allow_inf_nan=False)
    revision: str | None = Field(default=None, pattern=r"^[a-f0-9]{24}$")

    @model_validator(mode="after")
    def check_range(self):
        if (self.minimum is not None or self.maximum is not None) and not self.metric:
            raise ValueError("Choose a metric for the score range.")
        if self.minimum is not None and self.maximum is not None and self.minimum > self.maximum:
            raise ValueError("The minimum score must be at most the maximum.")
        if self.sort_by not in SORT_COLUMNS and not (self.sort_by.startswith("metric.") and self.sort_by[7:]):
            raise ValueError("Choose a candidate column or a metric to sort.")
        return self


SORT_COLUMNS = {"recorded": "position", "candidate": "candidate_id COLLATE NOCASE",
                "stage": "stage", "tool": "tool COLLATE NOCASE", "length": "length"}


class CollectionChanged(ValueError):
    """The selected page was based on a different revision of the collection."""


def source_file(run_dir: Path) -> Path:
    root = Path(run_dir).resolve()
    path = candidates_jsonl_path(root).resolve()
    if not path.is_relative_to(root) or not path.is_file():
        raise FileNotFoundError("This job has no available normalized candidate collection.")
    return path


def _stamp(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _objects(stream):
    while True:
        position = stream.tell()
        line = stream.readline()
        if not line:
            return
        try:
            row = json.loads(line.decode("utf-8", errors="ignore"))
        except (ValueError, RecursionError):
            continue
        if isinstance(row, dict):
            yield position, row


def _scores(row):
    metrics = row.get("metrics")
    if not isinstance(metrics, dict):
        return {}
    largest = sys.float_info.max
    return {name: value for name, value in metrics.items()
            if type(value) in (float, int) and -largest <= value <= largest}


def _row_values(row):
    raw = row.get("raw_metadata")
    raw = raw if isinstance(raw, dict) else {}
    length = row.get("binder_length")
    return {
        "candidate_id": str(row.get("candidate_id") or ""),
        "name": str(raw.get("name") or raw.get("ligand_name") or raw.get("compound_id") or ""),
        "stage": normalize_stage(row.get("stage")),
        "tool": str(row.get("source_tool") or row.get("tool") or ""),
        "length": length if type(length) is int and 0 <= length < 2**63 else None,
        "sequence": str(row.get("binder_sequence") or row.get("sequence") or ""),
    }


@lru_cache(maxsize=4)
def _index(path, stamp):
    """Keep only four compact indexes in private temporary storage per process."""
    directory = TemporaryDirectory(prefix="studio-candidate-table-")
    stages, tools, metrics = set(), set(), set()
    total = 0

    def records(stream):
        nonlocal total
        for position, row in _objects(stream):
            values = _row_values(row)
            scores = _scores(row)
            stages.add(values["stage"])
            tools.add(values["tool"])
            metrics.update(scores)
            total += 1
            searchable = " ".join(values[key] for key in ("candidate_id", "name", "stage", "tool", "sequence"))
            yield (position, values["candidate_id"], values["stage"], values["tool"],
                   values["length"], searchable.casefold(), json.dumps(scores, separators=(",", ":")))

    with closing(sqlite3.connect(Path(directory.name) / "rows.sqlite3")) as db, path.open("rb") as stream:
        db.execute("""CREATE TABLE rows (position INTEGER PRIMARY KEY, candidate_id TEXT, stage TEXT, tool TEXT,
                                          length INTEGER, search TEXT, scores TEXT)""")
        db.executemany("INSERT INTO rows VALUES (?,?,?,?,?,?,?)", records(stream))
        db.commit()
    if _stamp(path) != stamp:
        raise CollectionChanged("The candidate collection changed. Refresh the table.")
    return directory, total, sorted(stages - {""}), sorted(tools - {""}), sorted(metrics)


def _page(index, query):
    directory, total, _, _, metrics = index
    where, params = [], []
    if query.query.strip():
        where.append("instr(search, ?) > 0")
        params.append(query.query.strip().casefold())
    for column, value in (("stage", query.stage), ("tool", query.tool)):
        if value is not None:
            where.append(f"{column} = ?")
            params.append(value)
    for symbol, value in ((">=", query.minimum), ("<=", query.maximum)):
        if value is not None:
            where.append(f"(SELECT value FROM json_each(scores) WHERE key = ?) {symbol} ?")
            params.extend((query.metric, value))
    where_clause = " WHERE " + " AND ".join(where) if where else ""
    if query.sort_by.startswith("metric."):
        sort_expression = "(SELECT value FROM json_each(scores) WHERE key = ?)"
        sort_values = (query.sort_by[7:],)
    else:
        sort_expression = SORT_COLUMNS[query.sort_by]
        sort_values = ()
    if (query.metric and query.metric not in metrics) or (sort_values and sort_values[0] not in metrics):
        raise ValueError("That score is unavailable in this collection.")
    sql = f"SELECT position FROM rows{where_clause} ORDER BY {sort_expression} {query.direction} NULLS LAST, position ASC LIMIT ? OFFSET ?"
    with closing(sqlite3.connect(Path(directory.name) / "rows.sqlite3")) as db:
        matched = db.execute("SELECT COUNT(*) FROM rows" + where_clause, params).fetchone()[0] if where else total
        positions = [row[0] for row in db.execute(sql, [*params, *sort_values, query.limit, query.offset])]
    return matched, positions


def read_page(run_dir: Path, query: TableQuery):
    """All filters and ordering apply to the collection before selecting rows."""
    path = source_file(run_dir)
    stamp = _stamp(path)
    revision = hashlib.sha256(repr((str(path), stamp)).encode()).hexdigest()[:24]
    if query.revision is not None and query.revision != revision:
        raise CollectionChanged("The candidate collection changed. Refresh the table.")
    try:
        index = _index(path, stamp)
        _, total, stages, tools, metrics = index
        matched, positions = _page(index, query)
    except sqlite3.Error as exc:
        raise OSError("The workstation could not prepare the candidate table.") from exc
    items = []
    with path.open("rb") as stream:
        for position in positions:
            stream.seek(position)
            try:
                row = json.loads(stream.readline().decode("utf-8", errors="ignore"))
            except ValueError as exc:
                raise CollectionChanged("The candidate collection changed. Refresh the table.") from exc
            if not isinstance(row, dict):
                raise CollectionChanged("The candidate collection changed. Refresh the table.")
            items.append({**_row_values(row), "metrics": _scores(row)})
    if _stamp(path) != stamp:
        raise CollectionChanged("The candidate collection changed. Refresh the table.")
    end = query.offset + len(items)
    return {
        "items": items, "total": total, "matched": matched, "offset": query.offset, "limit": query.limit,
        "next_offset": end if end < matched else None, "revision": revision,
        "stages": stages, "tools": tools, "metric_fields": metrics,
    }

"""Read-only, per-application counts from the shared scheduler's public API."""

from __future__ import annotations

import time
from collections import Counter
from typing import Any

# The jobs endpoint returns at most one page. Campaign status can require
# scanning the scheduler's entire history, so bound the work of a manual check.
_PAGE_SIZE = 1000
_MAX_CAMPAIGNS = 16
_CHECK_SECONDS = 5.0


def _campaign_id(job: dict) -> str:
    # Older submissions carry the campaign only in the payload.
    payload = job.get("payload")
    payload = payload if isinstance(payload, dict) else {}
    request = payload.get("request")
    inputs = request.get("inputs") if isinstance(request, dict) else None
    for source in (job, payload, inputs):
        if isinstance(source, dict):
            value = str(source.get("campaign_id") or "").strip()
            if value:
                return value
    return ""


def _campaign_status(client, app_id: str, campaign_id: str) -> dict | None:
    try:
        control = client.campaign_status(app_id=app_id, campaign_id=campaign_id)
    except (AttributeError, OSError, RuntimeError, ValueError):
        return None
    if (isinstance(control, dict) and control.get("app_id") == app_id
            and control.get("campaign_id") == campaign_id and type(control.get("paused")) is bool):
        return control
    return None


def _jobs(client, status: str, app_id: str = "") -> list:
    try:
        jobs = client.list_jobs(status=status, app_id=app_id, limit=_PAGE_SIZE)
    except (AttributeError, OSError, RuntimeError, ValueError):
        return []
    return jobs if isinstance(jobs, list) else []


def read_queue(client, job_counts: dict | None, *, preferred_app_id: str = "") -> list[dict[str, Any]] | None:
    """Return only aggregates. None means unavailable, [] means verified empty."""
    if not isinstance(job_counts, dict):
        return None
    deadline = time.monotonic() + _CHECK_SECONDS
    apps: dict[str, Counter] = {}
    campaigns: Counter = Counter()
    seen = set()
    unlisted = 0
    for status in ("running", "queued"):
        expected = job_counts.get(status, 0)
        if type(expected) is not int or expected < 0:
            return None
        if not expected:
            continue
        jobs = _jobs(client, status)
        # One large campaign can crowd Studio off the shared page. Reconcile
        # both pages by job ID, including jobs moving between states.
        if expected > _PAGE_SIZE and preferred_app_id and time.monotonic() < deadline:
            jobs = jobs + _jobs(client, status, preferred_app_id)
        matched = 0
        for job in jobs:
            if not isinstance(job, dict) or job.get("status") != status:
                continue
            job_id = str(job.get("job_id") or "").strip()
            app = str(job.get("app_id") or "").strip()
            if not app or not job_id or job_id in seen:
                continue
            seen.add(job_id)
            matched += 1
            counts = apps.setdefault(app, Counter())
            if status == "running":
                counts["running"] += 1
            elif campaign := _campaign_id(job):
                campaigns[app, campaign] += 1
            else:
                counts["waiting"] += 1
        if matched < expected:
            if status == "running":
                apps.setdefault("", Counter())["running"] += expected - matched
            else:
                unlisted = expected - matched

    for index, ((app, campaign), size) in enumerate(campaigns.most_common()):
        control = None
        if index < _MAX_CAMPAIGNS and time.monotonic() < deadline:
            control = _campaign_status(client, app, campaign)
        if control is None:
            apps[app]["unverified"] += size
            continue
        # The campaign endpoint counts the whole campaign, even if the jobs
        # page was truncated. Only fill the gap within the reported queue.
        totals = control.get("job_counts")
        queued = totals.get("queued") if isinstance(totals, dict) else None
        if unlisted and type(queued) is int and size < queued <= size + unlisted:
            unlisted -= queued - size
            size = queued
        if control["paused"]:
            apps[app]["paused"] += size
            apps[app]["paused_campaigns"] += 1
        else:
            apps[app]["waiting"] += size

    if unlisted:
        apps.setdefault("", Counter())["unverified"] += unlisted
    fields = ("waiting", "paused", "running", "paused_campaigns", "unverified")
    return [{"app_id": app, **{key: counts[key] for key in fields}}
            for app, counts in sorted(apps.items())]

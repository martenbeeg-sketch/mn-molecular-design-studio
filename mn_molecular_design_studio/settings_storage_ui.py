"""Administrator storage, replication and recovery evidence."""

import sqlite3
from pathlib import Path

import streamlit as st

from . import job_catalog, settings_storage as storage
from .cluster import config
from .settings_ui import open_workstations, pending, scope, workstation_reports


def _locations(home, settings, current):
    volumes = storage.volume_report(home, Path(settings["results_directory"]))
    st.markdown("**Free space on this computer**")
    for column, volume in zip(st.columns(len(volumes)), volumes):
        names = " + ".join(volume["locations"])
        column.metric(names, storage.free_space(volume["free"]))
        if volume.get("low"):
            column.warning(f"Low space · {volume['available_percent']}% free")
        elif volume.get("free") is not None:
            column.caption(f"{volume['available_percent']}% free")
    st.caption("Locations on the same volume share free space. A warning appears at 5% free or less, "
               "or below 20 GiB. Free space excludes reserved blocks.")
    if any(v.get("low") for v in volumes):
        st.warning("Check the affected volume before starting large work. Review old recovery copies and caches "
                   "with an administrator. Verify a separate backup before removing anything.")
    for title, path, detail in (
        ("Results", Path(settings["results_directory"]), "Original runs, large trajectories and ensemble files stay with their owning workstation."),
        ("Datasets and Data Browser", home / "database", "The local molecular library and portable files are separate from Results."),
        ("Model references", Path(settings["reference_directory"]), "Model weights and reference files can use a shared read-only volume."),
    ):
        with st.container(border=True, gap="small"):
            label, size = st.columns([1.5, 1], vertical_alignment="center")
            label.markdown(f"**{title}**")
            try:
                parent, free, total = storage.disk(path)
                if parent == path:
                    size.caption(f"{free / 2**30:,.1f} GiB free of {total / 2**30:,.1f} GiB")
                else:
                    size.warning("Folder missing")
            except (OSError, ValueError):
                size.caption("Storage unavailable")
            st.text(str(path))
            st.caption(detail)
    st.caption("Free space is per volume. Several folders can share the same space.")
    if current["mode"] == "peer":
        st.badge("Database sharing on" if current["share_molecular_database"] else "Database sharing off",
                 color="green" if current["share_molecular_database"] else "gray")
    st.button("Open workstation connections", icon=":material/devices:",
              on_click=open_workstations, args=("Connection",))


def _sync(current, api_url):
    st.markdown("**What travels between computers**")
    if current["mode"] != "peer":
        st.info("This computer is not in independent workstation mode. Peer comparisons are unavailable.")
        return
    st.caption("Trusted peers exchange account permissions, projects, tool presets and Results records. "
               "When both sides share the molecular database, they can also exchange datasets, private shortlists, "
               "portable structures and supported analysis files. Access rules still apply.")
    st.caption("Original run folders and trajectories remain on their source computer. Replication also propagates "
               "changes and removals. Keep independent backups.")
    if not current["share_molecular_database"]:
        st.warning("Molecular database sharing is off on this computer.")
    if not current["peers"]:
        st.info("No trusted peers configured.")
    with st.container(horizontal=True):
        refresh = st.button("Refresh reports", key="storage-refresh", icon=":material/refresh:")
        st.button("Open workstation connections", key="sync-connections", on_click=open_workstations, args=("Connection",))
    reports, _, checked_at = workstation_reports(current, api_url, refresh=refresh)
    st.caption(f"Checked at {checked_at:%H:%M:%S %Z}")
    rows = []
    for report in reports:
        def count(key):
            return report[key] if type(report.get(key)) is int else None

        rows.append({"Computer": report["name"], "Sharing": {True: "On", False: "Off"}.get(report.get("sharing"), "Unknown"),
                     "Results": count("jobs"), "Collections": count("collections"), "Structures": count("structures"),
                     "Conflicts": count("conflicts")})
    st.dataframe(rows, hide_index=True, width="stretch")
    if any(not r.get("code_revision") for r in reports):
        st.warning("Some peers did not respond. Check Workstations and refresh before comparing totals.")
    if any(r["Conflicts"] for r in rows):
        st.warning("Unresolved metadata conflicts. Review the affected computer’s Connection tab before changing data.")
    if any(None in r.values() for r in rows):
        st.caption("A blank count means that check was unavailable.")
    if any(len({r[k] for r in rows if r[k] is not None}) > 1 for k in ("Results", "Collections", "Structures")):
        st.warning("Counts differ. Check sharing on both computers, allow time for sync and refresh before investigating missing files.")
    st.caption("Counts describe each local copy. Matching totals do not verify individual files or prove sync is complete.")


def _library(actor, home):
    from . import database_health
    from .import_size import size

    st.markdown("**Datasets and Data Browser**")
    st.caption("Verify the local copy of structures, uploads, campaign indexes and analysis archives. "
               "This reads the files and may take a few minutes. It leaves them unchanged.")
    if not st.button("Check database files", key="check-library", icon=":material/fact_check:"):
        return
    progress = st.progress(0)
    try:
        report = database_health.scan(actor, home / "database", config.home(),
            progress=lambda fraction, label: progress.progress(fraction, text=label))
    finally:
        progress.empty()
    totals = report.counts
    if report.issues:
        st.warning("Some files need attention. Check workstation sync and the original source before reimporting.")
        st.dataframe([{"Finding": key, "Count": n} for key, n in report.issues.items()],
                     hide_index=True, width="stretch")
        with st.expander("Affected references · first 20"):
            st.dataframe(report.examples, hide_index=True, width="stretch")
    else:
        st.success("All checked local file references and checksums passed.")
    st.write(f"**{totals['records']:,} structure records** · {totals['structures']:,} verified files "
             f"({size(totals['structure_bytes'])}) · {totals['shared']:,} references reuse a file")
    st.write(f"**{totals['archives']:,} analysis archives** ({size(totals['archive_bytes'])}) · "
             f"{totals['screens']:,} screening indexes · {totals['uploads']:,} original uploads")
    if totals["copies"] or totals["duplicates"]:
        st.info(f"{totals['copies']:,} archive entries match stored structures "
                f"({size(totals['copy_bytes'])} compressed). {totals['duplicates']:,} separate structure files "
                "have identical content. Existing archives can contain original analysis evidence.")
    if totals["unlinked"]:
        st.caption(f"{totals['unlinked']:,} files ({size(totals['unlinked_bytes'])}) have no current "
                   f"structure record. {totals['observation_matches']:,} match checksums in observations. "
                   "Other references or older revisions may still need these files.")
    if totals["conflicts"] or totals["partial"]:
        st.warning(f"{totals['conflicts']:,} sync conflicts · {totals['partial']:,} partial transfers. "
                   "Allow active transfers to finish, then check Sync.")
    st.caption("Use Sync to compare workstations. This check covers the local copy only. "
               "MD trajectories and BioEmu ensembles stay in My Results.")


def _catalog(settings, current):
    st.markdown("**Local Results index**")
    path = job_catalog.catalog_path()
    root = Path(settings["results_directory"]).expanduser().resolve()
    st.text(str(path))
    try:
        roots = storage.catalog_roots(path)
    except sqlite3.Error:
        st.info("The local index is missing or unreadable. Check the Results location and service access.")
        roots = {}
    if roots:
        st.dataframe([{"Location": "Active" if p == str(root) else "Previous", "Results folder": p,
                       "Runs": info["records"], "No owner ID": info["unassigned"], "Last scan": info["last"] or "—"}
                      for p, info in roots.items()], hide_index=True, width="stretch")
        if any(info["unassigned"] for info in roots.values()):
            st.caption("Some catalog entries lack an owner ID. Check their original project and ownership before reassignment.")
    if not (total := roots.get(str(root), {}).get("records", 0)):
        st.caption("No indexed runs for the active folder.")
    else:
        if roots[str(root)]["busy"]:
            shared = current["mode"] in ("peer", "coordinator")
            with st.expander("Local records without a final status"):
                st.caption("The local index still lists these records as unfinished in the active Results folder. "
                           "Check the scheduler for live work.")
                rows = storage.local_activity(path, root, cluster=config.home() if shared else None)
                st.dataframe(rows, hide_index=True, width="stretch")
                if shared:
                    st.caption("Found means the same workstation and run reference appear in shared history. "
                               "Count that job only once. Unchecked means the comparison was unavailable.")
        st.caption("Check up to 200 indexed paths at a time for run folders and metadata. No reindexing or file changes.")
        offset = 0
        if total > 200:
            offset = st.selectbox("Indexed runs to check", range(0, total, 200),
                                  format_func=lambda i: f"{i+1:,} – {min(i+200, total):,}")
        if st.button("Check run folders", key="storage-check-runs"):
            count, issues = storage.check_runs(path, root, offset)
            if issues:
                st.warning(f"{len(issues)} of {count} paths need review. Check the mount and original runs before making changes.")
                st.dataframe(issues, hide_index=True, width="stretch")
            elif count:
                st.success(f"Checked {count} indexed runs. All folders and metadata files were found.")
            else:
                st.info("The index changed. Refresh the catalog report.")
    if current["mode"] not in ("peer", "coordinator"):
        return
    st.markdown("**Shared Results history**")
    try:
        activity = storage.recorded_activity(config.home() / "coordinator.sqlite3")
        records, indexed, counts = storage.history_counts(config.home() / "coordinator.sqlite3",
                                                           config.home() / "replication.sqlite3")
    except sqlite3.Error:
        st.warning("The shared catalog could not be read. Check the workstation services.")
        return
    st.caption(f"{records:,} records · {indexed:,} indexed for search. Includes hidden jobs and historical entries.")
    if activity:
        with st.expander("Recorded job statuses"):
            st.caption("These are saved statuses. Check the shared scheduler in Workstations for the live queue. "
                       "My Results → History → Unconfirmed shows old statuses after a recent idle report.")
            st.dataframe(activity, hide_index=True, width="stretch")
            st.caption("Hidden records are included in these counts. Check the original folder and owner "
                       "before retiring a record. A missing folder alone does not establish a cancellation.")
    if records != indexed:
        st.warning("The search index is incomplete. Check the owning workstation before rebuilding it.")
    with st.container(horizontal=True):
        for label in dict.fromkeys(["Migrated", "Retired", "Test", "Unavailable", *counts]):
            if "Labels unavailable" in counts and label in ("Retired", "Test", "Unavailable"):
                continue
            st.badge(f"{label} · {counts[label]:,}", color="orange" if counts[label] and label in (
                "Unavailable", "Other missing", "Labels unavailable") else "gray")
    st.caption("These are entries whose original folder was reported missing. My Results links migrated entries to "
               "known replacements. Review unavailable entries on their owning computer before removing anything.")


def _backups(home, current):
    st.markdown("**Database snapshots**")
    directory = home / "backups"
    st.text(str(directory))
    st.caption("Lists local SQLite copies with a shared filename prefix. Dates are file modification times. "
               "A database copy does not cover original runs, portable files, trajectories or service configuration.")
    sets = storage.backup_sets(directory)
    expected = ["job_catalog", "molecular_library", "user_access"]
    if current["mode"] in ("coordinator", "peer"):
        expected.append("coordinator")
    if current["mode"] == "peer":
        expected.append("replication")
    if not sets:
        st.info("No recognised database snapshots here. Check your workstation’s recovery location or external backups.")
    else:
        selected = st.selectbox("Snapshot set", list(sets), format_func=lambda k: f"{k} · {len(sets[k])} files")
        files = sets[selected]
        st.caption("A quick check opens each selected database read-only and checks its schema and SQLite integrity. "
                   "It cannot establish that a restore will succeed.")
        run = st.button("Check database snapshots", key="storage-check-snapshots")
        rows = []
        with st.spinner("Checking snapshots…"):
            for key in dict.fromkeys([*expected, *files]):
                path = files.get(key)
                status = "Not in this set" if path is None else "Unchecked"
                if path and run:
                    status = storage.check_backup(path, key)
                rows.append({"Database": storage.DATABASES[key][0], "Modified": storage.modified(path) if path else "—",
                             "MiB": round(path.stat().st_size / 2**20, 2) if path else None, "Status": status})
        st.dataframe(rows, hide_index=True, width="stretch")
        if any(k not in files for k in expected):
            st.warning("This set covers only part of the local databases. Check for separate copies.")
        if run:
            if all(row["Status"] == "Quick check passed" for row in rows):
                st.success("All listed databases passed the quick check.")
            else:
                st.warning("Review missing or unchecked databases before relying on this set.")
    with st.expander("What else needs a backup?"):
        st.write("Include Results on each owning workstation, the Studio workspace with scientific files and project "
                 "definitions, and the cluster settings. Keep copies separate from live data and rehearse a restore in isolation.")
        st.caption("Other archives, recovery folders and off-site copies are outside this check. Nothing is copied or restored here.")


def _discard(saved):
    st.session_state["storage-original"] = saved
    for key, value in saved.items():
        st.session_state["storage-edit-" + key] = value


def _edit(home, settings):
    current = {key: settings[key] for key in storage.FOLDERS}
    if "storage-edit-results_directory" not in st.session_state or st.session_state.get("storage-saved"):
        _discard(current)
    saved = st.session_state["storage-original"]
    st.markdown("**Change local folders**")
    st.caption("Switching Results changes where Studio looks for runs. Existing files are never moved. "
               "Finish running and queued work before switching.")
    if st.session_state.pop("storage-saved", False):
        st.success("Storage settings saved. Check the API and worker locations before submitting new work.")
    proposed = {}
    for key, label in storage.FOLDERS.items():
        widget = "storage-edit-" + key
        st.session_state.setdefault(widget, saved[key])
        proposed[key] = st.text_input(label + " folder", key=widget)
    stale = saved != current
    dirty = proposed != saved
    pending(dirty)
    if stale:
        st.warning("Another administrator changed the folder settings. Reload to review them.")
    if st.button("Reload paths" if stale else "Discard edits", disabled=not stale and not dirty,
                 on_click=_discard, args=(current,)):
        return
    if stale or not dirty:
        return
    reviewed = storage.review_folders(home, saved, proposed)
    changes, notices = reviewed
    if not changes:
        st.info("These paths resolve to the current locations.")
        return
    st.markdown("**Review before saving**")
    st.dataframe([{"Folder": storage.FOLDERS[k], "Current location": saved[k], "New location": str(v)}
                  for k, v in changes.items()], hide_index=True, width="stretch")
    for notice in notices:
        st.warning(notice)
    previous = st.session_state.get("storage-reviewed")
    st.session_state["storage-reviewed"] = reviewed
    if st.button("Save storage settings", key="settings-save-storage", type="primary"):
        storage.save_folders(home, saved, proposed, previous)
        st.session_state["storage-saved"] = True
        st.rerun()


def render(actor, home, settings, api_url):
    if actor.get("role") != "admin" or actor.get("disabled") or actor.get("mcp_session"):
        return
    st.subheader("Storage & synchronisation")
    current = config.load()
    scope("This computer", config.display_name(current["name"]))
    view = st.segmented_control("Storage view", ["Locations", "Sync", "Database", "Catalog", "Backups", "Change folders"],
                                key="storage-view", default="Locations", required=True, wrap=True,
                                label_visibility="collapsed")
    try:
        with st.container(key="storage-" + view):
            if view == "Locations":
                _locations(home, settings, current)
            elif view == "Sync":
                _sync(current, api_url)
            elif view == "Database":
                _library(actor, home)
            elif view == "Catalog":
                _catalog(settings, current)
            elif view == "Backups":
                _backups(home, current)
            elif view == "Change folders":
                _edit(home, settings)
    except (OSError, RuntimeError, ValueError, sqlite3.Error) as exc:
        st.error(f"Could not complete the storage check. {exc}")

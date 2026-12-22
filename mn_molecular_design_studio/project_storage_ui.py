"""Separate reversible archiving, storage checks and audit of local backups."""

import json

import streamlit as st

from . import project_storage
from .result_workspace_ui import format_bytes


def _when(value):
    return value.replace("T", " ")[:16] + " UTC"


def recovery(user, coordinator, *, pid=None):
    if user.get("role") != "admin" or coordinator is None or user.get("disabled"):
        return
    node = coordinator.node
    summaries, unreadable = project_storage.receipts(node, user, pid)
    if unreadable:
        st.warning("Some local cleanup records could not be read.")
    if not summaries:
        st.info("No recovery receipts from your cleanups on this workstation.")
        return
    token = pid or "directory"
    by_id = {row["id"]: row for row in summaries}
    def label(key):
        row = by_id[key]
        return f"{row['name']} · {_when(row['when'])} · {key[:8]}"

    key = st.selectbox("Local recovery receipt", list(by_id), key="project-recovery-" + token, format_func=label)
    row = by_id[key]
    st.text(f"{row['runs']} run folders · {row['structures']} structures · {row['databases']} databases")
    st.caption("Local cleanup status · " + row["status"].replace("_", " "))
    st.caption("Each workstation keeps its own recovery files. Verification reads the files and checks recorded "
               "checksums. Large backups can take time.")
    if row["status"] in {"completed", "data_removed"}:
        if st.button("Verify local files", icon=":material/verified:", key="project-verify-" + token + key):
            try:
                with st.spinner("Checking recorded recovery files…"):
                    result = project_storage.verify(node, user, row["pid"], key)
                st.success(f"{result['files']:,} files verified · {format_bytes(result['size'])} · {_when(result['verified'])}")
            except (OSError, ValueError, KeyError, TypeError, RuntimeError) as exc:
                st.error(f"Verification failed. Keep the recovery folder intact for review. {exc}")
    else:
        st.warning("This cleanup has not finished. Review its status before using these files.")
    st.download_button("Download recovery summary", json.dumps(row, indent=2),
                       file_name=f"project-recovery-{key}.json", mime="application/json",
                       key="project-receipt-download-" + token + key)
    with st.expander("How to recover data"):
        st.write("Restore an archived project under Storage & archive. For removed data, give the administrator "
                 "the summary from each workstation. Verify the files and inspect a separate copy before recovering "
                 "individual runs or records. A database snapshot can include other projects.")
        st.code(str(node.runs.parent / ".project-recovery" / key), language=None)


def directory(user, coordinator, read_only):
    if (read_only or coordinator is None or user.get("role") != "admin" or
            not (coordinator.node.root / "nodes").is_dir()):
        return
    if st.toggle("Recovery receipts", key="projects-directory-recovery",
                 help="Includes your completed local cleanups for deleted projects."):
        recovery(user, coordinator)


def storage(user, item, coordinator, *, on_archive, on_results, read_only):
    from .project_lifecycle_ui import render_archive

    pid = item["project"]["id"]
    with st.container(border=True):
        render_archive(user, item["project"], on_archive=on_archive, read_only=read_only)
    with st.container(border=True):
        st.subheader("Result storage", anchor=False)
        st.caption("Includes hidden and historical jobs. Local sizes count regular files in verified run folders. "
                   "Shared files can be counted more than once. Linked files, databases and recovery copies are excluded.")
        st.write(f"{len(item['finished']):,} finished jobs · {len(item['blocked']):,} active or unresolved · "
                 f"{len(item['protected']):,} project-owned imported or saved collections")
        st.caption("Datasets linked by reference keep their own storage and sharing settings.")
        with st.container(horizontal=True):
            if coordinator is not None and not read_only:
                if st.button("Measure local storage", icon=":material/hard_drive:", key="projects-measure-" + pid):
                    with st.spinner("Measuring local run folders…"):
                        snapshot = project_storage.measure(coordinator.node, item)
                        st.session_state["project-local-storage"] = (user["id"], pid, snapshot)
            if st.button("Review runs in My Results", key="projects-cleanup-results"):
                st.session_state["project-origin"] = (user["id"], pid)
                on_results(pid)
        record = st.session_state.get("project-local-storage")
        if record and record[:2] == (user["id"], pid) and not read_only:
            snapshot = record[2]
            sizes = snapshot["sizes"]
            size = sum(row["size"] for row in sizes)
            if sizes:
                st.metric("Local files · " + _when(snapshot["measured"]), format_bytes(size))
                st.caption(f"{len(sizes):,} folders measured · largest first")
                st.dataframe([{"Job": row["code"], "Run": row["label"], "Size": format_bytes(row["size"])}
                              for row in sizes[:25]], hide_index=True, width="stretch", height=min(286, 40 + len(sizes) * 36))
                if len(sizes) > 25:
                    st.caption("Showing the 25 largest local folders.")
            else:
                st.info("No verified folders on this workstation.")
            if snapshot["skipped"]:
                st.caption("Excluded · " + " · ".join(f"{key} ({n})" for key, n in snapshot["skipped"].items()))

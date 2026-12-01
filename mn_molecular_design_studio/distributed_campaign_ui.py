"""Render saved evidence for distributed campaigns in Studio Results."""

from __future__ import annotations

from typing import Any


def render_campaign_context(st: Any, context: dict[str, Any] | None) -> None:
    """Render the campaign projection in local or remotely inspected Results."""
    if not context:
        return
    with st.expander("Distributed campaign evidence", expanded=True):
        kind = str(context.get("campaign_kind") or "Campaign")
        st.markdown(f"**{kind}** · Campaign `{context.get('campaign_id') or 'unknown'}` · Status: {str(context.get('status') or 'unknown').replace('_', ' ').title()}")
        if kind == "Validation-only follow-up":
            sources = ", ".join(f"`{value}`" for value in context.get("source_campaign_ids", [])) or "the retained source campaign"
            st.info(f"This run validated retained candidates from {sources}; it did not generate new candidates. Its measurements are separate from the original campaign evidence, which remains unchanged.")

        dispatch = context.get("controller_dispatch_capacity")
        batch = context.get("controller_batch_size")
        batches = context.get("max_concurrent_batches")
        dispatch_text = f"{dispatch} max in flight ({batch} × {batches})" if dispatch is not None else "Not recorded"
        generation_text = "No generation in this run" if kind == "Validation-only follow-up" else dispatch_text
        native_batch = context.get("native_inference_batch_size")
        native_text = str(native_batch) if native_batch is not None else "Not recorded"
        concurrency_columns = st.columns(3)
        concurrency_columns[0].metric("Controller dispatch batch size", str(batch) if batch is not None else "Not recorded")
        concurrency_columns[1].metric("Generation concurrency", generation_text)
        concurrency_columns[2].metric("Downstream validation concurrency", str(context.get("max_concurrent_validations") or "Not recorded"))
        st.caption(f"Controller attempt dispatch capacity: {dispatch_text}. This ceiling is distinct from downstream validation concurrency.")
        st.caption(f"Native generator inference batch_size: {native_text} (source run {context.get('native_inference_source_run_id') or 'not recorded'}). Controller dispatch size and native inference batch size are separate settings.")

        accepted_target = context.get("accepted_target")
        attempt_budget = context.get("attempt_budget")
        if context.get("objective_type") == "time":
            timing = context.get("campaign_objective") or {}
            remaining = timing.get("remaining_seconds")
            st.caption(f"Timed campaign · {context.get('objective_count', 0)} generated · "
                       + (f"{remaining / 60:.1f} minutes until dispatch stops" if remaining is not None else "time unavailable"))
        if isinstance(accepted_target, int) and accepted_target > 0:
            accepted = int(context.get("objective_count", context.get("accepted_count")) or 0)
            attempt_text = ""
            if isinstance(attempt_budget, int) and attempt_budget > 0:
                attempt_text = (
                    f" · {context.get('attempts_completed', 0)}/{attempt_budget} attempts completed"
                    f" · {context.get('active_attempts', 0)} active"
                )
            objective_label = "generation" if context.get("objective_type") == "generated" else "acceptance"
            label = f"Global {objective_label} progress: {accepted}/{accepted_target}{attempt_text}"
            if kind == "Validation-only follow-up":
                label = "Validation-only · retained candidates · " + label
            st.caption(label)
            st.progress(min(1.0, accepted / accepted_target))

        summary_columns = st.columns(4)
        summary_columns[0].metric("Candidates", str(context.get("candidate_count", 0)))
        summary_columns[1].metric("Accepted at campaign level", str(context.get("accepted_count", 0)))
        summary_columns[2].metric("Valid prediction measurements", str(context.get("valid_measurement_count", 0)))
        summary_columns[3].metric("Unresolved index/lineage", str(context.get("unresolved_count", 0)))

        candidate_rows = []
        for candidate in context.get("candidates", []):
            stage_values = candidate.get("validation_stages") or []
            metrics = []
            measurement_status = "No current campaign measurements"
            for stage in stage_values:
                metric_text = ", ".join(f"{key}={value:g}" for key, value in stage.get("metrics", {}).items())
                if metric_text:
                    metrics.append(metric_text)
                if stage.get("measurement_status") == "Valid measurements":
                    measurement_status = "Valid measurements"
            interpretation = candidate.get("acceptance_label") or "Unknown"
            if candidate.get("lineage_error"):
                interpretation = "Unresolved · candidate-index/lineage metadata (not a scientific rejection)"
            source = candidate.get("source_campaign_id")
            if source:
                source = f"{source} · {candidate.get('source_candidate_id') or candidate.get('candidate_id')}"
            candidate_rows.append({
                "Candidate ID": candidate.get("candidate_id"),
                "Normalized candidate index": candidate.get("candidate_index_status"),
                "Prediction measurements": measurement_status + (" · " + "; ".join(metrics) if metrics else ""),
                f"Recorded global {context.get('acceptance_level', 'validated')} acceptance": str(candidate.get("acceptance_status") or "unknown").replace("_", " ").title(),
                "Acceptance interpretation": interpretation,
                "Source campaign · candidate": source or "Original campaign candidate",
                "Worker · run": f"{candidate.get('worker') or '—'} · {candidate.get('worker_run_id') or '—'}",
                "Generation GPU": candidate.get("gpu_devices") or "—",
        })
        if candidate_rows:
            st.dataframe(candidate_rows, hide_index=True, width="stretch")
        deferred = context.get("deferred_candidates") or []
        deferred_batches = context.get("deferred_batches") or []
        if deferred_batches:
            st.info(
                f"{context.get('deferred_candidate_count', 0):,} generated design(s) remain on their source workstations. "
                "Only batch counts and source-job references were synchronized. Structures move to the shared Database only after explicit acceptance."
            )
            st.dataframe([{
                "Design count": row.get("candidate_count"),
                "Native filter counts": row.get("native_filter_counts") or {},
                "Acceptance counts": row.get("acceptance_counts") or {},
                "Worker · run": f"{row.get('worker_node_id') or '—'} · {row.get('worker_run_id') or '—'}",
                "Source job": row.get("source_job") or "—",
            } for row in deferred_batches], hide_index=True, width="stretch")
        elif deferred:
            st.info(
                f"{len(deferred):,} candidate structure(s) remain on their source workstations. "
                "This older campaign recorded a compact candidate index; no structures were transferred."
            )
            st.dataframe([{
                "Candidate ID": row.get("candidate_id"),
                "Source-native filter": row.get("native_filter_status") or "unavailable",
                "Worker": row.get("worker_node_id") or "—",
                "Source run": row.get("worker_run_id") or "—",
                "Source job": row.get("source_job") or "—",
                "Candidate file": row.get("artifact_path") or "—",
                "SHA-256": row.get("artifact_sha256") or "—",
                "Storage": row.get("storage_status") or "deferred",
            } for row in deferred], hide_index=True, width="stretch")
        elif context.get("remote_artifact_policy") == "defer_generated" and int(context.get("deferred_candidate_count") or 0):
            st.warning(
                f"{context['deferred_candidate_count']} candidate(s) are retained remotely, but their compact identity index is unavailable. "
                "They are not counted as scientifically accepted."
            )
        if not context.get("index_file_present"):
            st.warning("The normalized candidate index file is missing. This is a candidate identity/lineage metadata gap, not a scientific candidate rejection.")

        if context.get("validation_stages"):
            st.markdown("**Validation jobs and measurements**")
            st.dataframe(context["validation_stages"], hide_index=True, width="stretch")
        if context.get("attempts"):
            with st.expander("Generation attempts and worker provenance"):
                st.dataframe(context["attempts"], hide_index=True, width="stretch")

"""Safe pause, resume and cancellation controls for local campaign jobs."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable


_ACTIVE = {"queued", "pending", "starting", "preparing", "running", "cancelling", "cancel_requested", "scheduled", "waiting", "waiting_for_workstation"}
_PAUSED = {"paused", "stopped"}


def render_campaign_lifecycle_controls(
    st: Any,
    *,
    reference: str,
    run_dir: str | Path,
    status: str,
    context: dict[str, Any] | None,
    cancel: Callable[[str], Any],
    user_id: str | None = None,
    owner_id: str | None = None,
) -> None:
    """Expose campaign-specific controls while respecting resumable job states."""
    if not context:
        return
    folder = Path(run_dir)
    resumable = (folder / "worker_request.json").is_file()
    normalized = str(status or "").casefold()
    finalization_recoverable = False
    generation_recoverable = False
    if normalized in {"failed", "completed"} and resumable:
        try:
            from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import (
                can_resume_campaign_finalization,
                can_resume_rfd4_campaign_generation,
            )
            finalization_recoverable = can_resume_campaign_finalization(folder)
            generation_recoverable = can_resume_rfd4_campaign_generation(folder)
        except (OSError, RuntimeError, ValueError, KeyError, TypeError):
            finalization_recoverable = False
            generation_recoverable = False
    if normalized in _ACTIVE:
        columns = st.columns(2 if resumable else 1)
        if resumable and columns[0].button("Pause campaign controller", key="campaign-pause-" + reference):
            try:
                from mn_molecular_design_studio.engine.workflow_engine.core.jobs import pause_job

                pause_job(folder, reason="Campaign controller paused from Results")
            except (OSError, RuntimeError, ValueError) as exc:
                st.error(f"Could not pause the campaign controller: {exc}")
            else:
                st.success("Campaign controller paused. Active attempts may finish and will be reconciled when resumed.")
                st.rerun()
        cancel_column = columns[1] if resumable else columns[0]
        if cancel_column.button("Cancel campaign", key="campaign-cancel-" + reference):
            try:
                cancel(reference)
            except (OSError, RuntimeError, ValueError) as exc:
                st.error(f"Could not cancel the campaign: {exc}")
            else:
                st.success("Campaign cancellation requested. Active attempt and validation jobs are being stopped.")
                st.rerun()
        if resumable:
            st.caption("Pausing stops the controller from authorizing attempts; cancel terminates the campaign and cannot be resumed.")
    elif normalized in _PAUSED or finalization_recoverable or generation_recoverable:
        resume_label = (
            "Resume campaign" if normalized in _PAUSED else
            "Resume unfinished design batches" if generation_recoverable else
            "Repair campaign Results" if normalized == "completed" else
            "Retry campaign finalization"
        )
        if resumable and st.button(resume_label, key="campaign-resume-" + reference):
            try:
                from mn_molecular_design_studio.cluster.workstation_access import require_local
                require_local(user_id)
                if owner_id and owner_id != user_id:
                    require_local(owner_id)
                if generation_recoverable:
                    from mn_molecular_design_studio.engine.workflow_engine.workflows.distributed_campaign import (
                        resume_rfd4_campaign_generation,
                    )
                    resume_rfd4_campaign_generation(folder)
                else:
                    from mn_molecular_design_studio.engine.workflow_engine.core.jobs import resume_job
                    resume_job(folder)
            except (FileNotFoundError, OSError, RuntimeError, ValueError) as exc:
                st.error(f"Could not resume the campaign: {exc}")
            else:
                st.success(
                    "Campaign resumed: confirmed pre-launch failures were retried, and new batches remain bounded by the original design budget."
                    if generation_recoverable else
                    "Campaign Results repair started from already collected accepted outputs."
                    if normalized == "completed" else
                    "Campaign controller resumed from its saved ledger and worker receipts."
                )
                st.rerun()
        elif not resumable:
            st.info("This campaign has no saved worker request and cannot be resumed in place.")

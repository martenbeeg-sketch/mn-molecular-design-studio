# Scheduler worker paths and recovery

The MN Compute Scheduler is a separate, shared service. Studio's worker bridge
claims Studio jobs. Studio starts it on demand when a job is submitted if a
boot-managed worker is unavailable. Leave the shared scheduler running when
repairing a Studio worker path.

## Start the scheduler and Studio workers at boot

On an installed workstation with `studio-api.service` running, run from a
checkout of this repository:

```bash
python3 scripts/studio_scheduler_boot.py install
```

The installer keeps an existing scheduler unit and enables two user services
for Studio calculations and pipeline controllers. The workers use the Python,
release directory and workspace of the running Studio API. They wait for
Studio's Results volume and Docker before claiming jobs. With user lingering
enabled, these services start at system boot before anyone signs in. Docker
and the Studio API and agent should also be enabled at boot.

Use `install --enable-only` on a live workstation to stage the services before
handing off an existing detached Studio bridge. Wait for active Studio jobs to
finish before signalling the verified bridge PID with `SIGTERM`. Once it has
released its worker lock, start and check the boot-managed services:

```bash
systemctl --user start studio-scheduler-worker@jobs.service studio-scheduler-worker@controllers.service
systemctl --user status mn-compute-scheduler.service studio-scheduler-worker@jobs.service studio-scheduler-worker@controllers.service
curl -fsS 'http://127.0.0.1:8765/v1/workers?app_id=mn-molecular-design-studio'
```

The scheduler can pick up eligible queued jobs after boot. Recovery of a job
interrupted during execution depends on its retry policy and checkpoints.

## Isolated development previews

Use the existing local worker mode for a preview that must never register with
or claim work from the shared scheduler:

```bash
export MN_MOLECULAR_DESIGN_STUDIO_HOME=/absolute/path/to/isolated-preview
export MN_MOLECULAR_DESIGN_STUDIO_APP_HOME="$MN_MOLECULAR_DESIGN_STUDIO_HOME"
export MN_MOLECULAR_DESIGN_STUDIO_SCHEDULER_MODE=local
export MDS_CLUSTER_HOME="$MN_MOLECULAR_DESIGN_STUDIO_HOME/cluster"
export MN_COMPUTE_SCHEDULER_STATE_DIR="$MN_MOLECULAR_DESIGN_STUDIO_HOME/scheduler-local"
```

Set the preview's saved `results_directory` to its own Results directory. Its
cluster configuration must use `mode: disabled`, `accept_jobs: false`,
`share_molecular_database: false`, and an empty peer list. This configuration
belongs only to the preview; retain the enrolled production configuration.

Both central bridge startup paths refuse to start in local mode, including a
direct `central_scheduler_worker --service` invocation. Local execution still
uses the existing local worker; this setting is not a separate scheduler.
Persist these variables in the preview's own launcher so a restart retains
isolation. Do not run costly fixture verification on production GPUs.

Before changing a running preview, verify its exact PID/home, no active local
jobs, no bridge claims and no scientific child workers. Stop only that preview
API gracefully, then start it with the isolated configuration. Keep its Results
and original configuration backup. Production Studio services and the shared
MN Compute Scheduler do not need restarting.

## Which path setting controls a job?

Use **Settings → Storage & synchronisation → Change folders** in Molecular Design Studio. The saved
value is `results_directory` in:

```text
~/.local/share/mn-molecular-design-studio/settings.json
```

If `MN_MOLECULAR_DESIGN_STUDIO_HOME` is set, substitute that workspace for
`~/.local/share/mn-molecular-design-studio`. Both the Streamlit app and API
must use the same `MN_MOLECULAR_DESIGN_STUDIO_HOME` value. At runtime Studio
loads the saved Results directory into `MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR`;
the API and worker bridge use that effective path. Let Studio set this variable
from Settings rather than exporting a different value in one shell.

The worker's singleton lock and log live under the stable Studio workspace,
not under Results, so changing Results does not create a second bridge or leave
the active lock behind in the old Results directory. The bridge reloads saved
workspace paths at startup and before each new scheduler claim.

## Check the shared queue

As an administrator, open **Settings → Workstations → Queues → Check queues** for a
snapshot by workstation and app. In independent workstation mode, this also
checks configured peers. Only the app IDs and counts travel between workstations.
Use **Settings → Workstations → Queues → Check scheduler connection** to check this computer
alone and see how many Studio workers are online.

The scheduler includes paused work in its raw queued count. Studio separates it
into **Waiting to run** and **Paused jobs**. Waiting jobs may still need a
compatible worker or free resources. A campaign pause prevents new claims, so
jobs already running stay under **Running**. The paused campaign count includes
campaigns with jobs on hold. The separate workstation activity table counts
active Studio jobs and shows GPU pauses independently.

Check again for a fresh snapshot. Each check reads up to 1,000 jobs per state
in the shared queue. For larger queues it also checks a Studio-only page and
uses campaign totals to cover large batches where possible. It checks the
largest campaigns first, starting at most 16 lookups within five seconds per
workstation. Entries that cannot be classified appear under **Unverified**.
Missing reports, including from older peers, are flagged and excluded from totals.

## Read-only diagnosis

Open **Settings → Advanced → Diagnostics** to compare the Studio interface,
local workflow API and enrolled peer builds. Each computer checks online Studio
worker registrations against its own workspace and Results folder. Incomplete
labels and an unavailable scheduler are shown separately. A recent heartbeat
means that the local agent has reported within 45 seconds. It does not confirm
that data has reached every peer.

Check Studio jobs and scheduler jobs before taking recovery action:

```bash
curl -fsS 'http://127.0.0.1:8766/api/v1/jobs?statuses=running&limit=100'
curl -fsS 'http://127.0.0.1:8765/v1/jobs?app_id=mn-molecular-design-studio&status=running&limit=100'
curl -fsS 'http://127.0.0.1:8765/v1/workers?app_id=mn-molecular-design-studio'
```

Compare the worker's `labels.results_root` with the Results directory shown in
Studio Settings. New worker registrations include both `app_home` and
`results_root`; older registrations may only show `app_home`. For an older
bridge, inspect its process environment for
`MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR` and compare it with the saved setting.

## Safe recovery for an old, misconfigured bridge

If an old bridge still points at a different Results directory:

1. Wait for Studio jobs already running on that bridge to finish. Confirm there
   are no Studio jobs in `running` state in either read-only query above.
2. Verify the PID belongs to
   `mn_molecular_design_studio.engine.workflow_engine.core.central_scheduler_worker
   --service` and that its environment has the stale Results path.
3. Send `SIGTERM` to that worker bridge PID only. Its handler stops new claims;
   it does not stop or restart MN Compute Scheduler. Do not use broad `pkill`
   patterns or signal the scheduler API process.
4. Submit the next Studio job normally. Studio starts the worker bridge with
   the saved Results directory and records the new root on the worker.

If a Studio job is still running, leave the bridge alone and wait. Never force
stop the scheduler or delete the worker lock while a Studio run is active.

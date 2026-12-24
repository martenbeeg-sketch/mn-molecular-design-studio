# MN Molecular Design Studio

New to Studio? Follow the [student quick start](docs/student-quick-start.md)
or open **Studio guide** in the sidebar.

Use the [manual workflow guide](docs/manual-workflows.md) to review an
import, build and check a draft, investigate a run, or filter saved measurements.

For authenticated REST access, external library/results queries, file exports
and the optional MCP adapter, see [REST and MCP integration](docs/api-and-mcp.md).

Molecular Design Studio is a separate project with its own code, workspace,
job catalog, Results folder, database, and organization data. Workflow modules
needed by Studio are kept inside this repository; the previous app is a
reference only and its job results are not imported.

The [LocalFold integration](docs/localfold.md) adds the current sokrypton JAX
fork with 19 model choices, including Mol-1 and BioEmu2. Its model files and
shared caches live under the configured `reference_files/localfold` directory.

The Results folder starts empty, defaults to the same data volume as the
previous app, and can be changed in Settings. The Database includes only
molecule sets imported or created through Molecular Design Studio.

### Datasets: reusable inputs

**Datasets** is the home for small-molecule libraries, sequence collections and
reference structures. Use **Import** to upload files, paste data, fetch an
identifier or select saved results. [Inspect the data and review any issues](docs/manual-workflows.md#import-data)
before choosing where to save.
New datasets belong to their owner. You can reference the same dataset from
several projects. A Projects shortcut preselects a project reference.

Search the library by dataset or molecule name, PDB ID, compound ID, sequence
or SMILES. Select rows to save, reuse or export molecules, including those
without coordinates. Input previews and exports stay scoped to the dataset.
Open **Details** for properties, project references and linked results in
Data browser. **Manage** contains dataset creation, membership and column
settings. See the [browsing guide](docs/manual-workflows.md#browse-datasets).
Existing project-shared datasets keep their access rules. Project references
never grant access, transfer ownership or duplicate scientific identities.
Deleting a source project is blocked if its older project-bound dataset has
additional project references. New independent datasets are not owned by any
referenced project's cleanup scope.

Importing inputs never asserts a design pass or a completed calculation. A
collection made from selected results reuses molecular identity membership;
original calculations and models remain in Data browser, rather than silently
copying every evaluation. Import reference structure files to register stored
input coordinates. Normal run-result registration and design admission stay
separate from input imports.

### Data browser: connected results

**Data browser** opens the scientific folder tree, result table and linked
structure/analysis viewer. The old **Database** session route redirects here;
the legacy screen is not a separate destination. **Workspace** can expand the
table or structure pane, with folders pinned beside it or available as an overlay.
There is no separate Complex Analysis sidebar entry. Analysis tools, pipeline
steps, saved attached analyses and compatibility handoffs remain available.
Input-only library rows are not presented as scientific outcomes. Dataset and
member links connect to their accessible saved results using the same SQL IDs.

Select table rows and choose **Data actions** to collect, export, compare or reuse
molecules. Contextual **Properties** handles descriptive editing;
**Table columns & CSV export** exports matching scientific results across every
page. Project/run cleanup remains on **Projects**.

The default view remains the curated library. **Include historical indexed data**
is an explicit advanced inspection option, not admission or evidence of passing.
Existing project, run, import and collection links open the new tree, reset stale
refinements and retain exact authorized source collections and molecular focus.
An inaccessible destination is reported rather than silently substituted.

Links use accessible exact contents, explicit target IDs, or an unambiguous
origin-qualified run's recorded target input. Ambiguous or conflicting legacy
relationships are not guessed from names. Session-local metadata caching checks
fresh collection access and all SQLite commits, including peer edits and deletion;
the first load after new data can still take several seconds. Browsing does not
merge, rename or delete original records.

Project and target/ligand names now have [canonical SQL labels](docs/canonical-entity-names.md),
contextual Properties dialogs, searchable previous names and stale-edit protection.
Scientific IDs, structures and filesystem paths are unchanged. Shared label
editing stays on its source workstation; all peers need the naming-capable
release for consistent target labels.

The folder tree provides several starting points over the same SQL data:

- **Projects** is the default: project → target or compound → activity → experiment.
  Single-activity levels are omitted. Imported libraries open into their compounds;
  reusable reference libraries expose their targets directly, not as storage folders.
  **Start at** also offers targets, compounds and deliberate libraries/datasets as
  shortcuts to the same SQL records. Automatic per-job registration batches are
  not datasets in the navigation tree.
- Select an activity or experiment to list its saved outcomes or individual
  structures. Search and optional refinements apply to the selected level;
  pagination covers every matching row. Project paths retain project context;
  a molecule opened from a collection can show its other accessible calculations.
- Experiments group only recorded logical/campaign lineage within the same owner
  and project, never matching names alone. **Source jobs & provenance** retains
  execution batches and workstation identities. Results without a verified subject
  remain accessible under **Unassigned results** rather than being assigned a target.
- Docking exposes the recorded engine (for example Vina, GNINA or Uni-Dock Pro),
  with separate experiments underneath when several exist. Engine selections keep
  only that engine's evaluations and poses, even when a saved outcome spans tools.
- Unambiguous exact sequence crops can be browsed under their registered reference
  family in the same owner/project context. This is navigation only: exact target
  IDs, constructs and evaluations remain separate; **Target construct** refines the
  family listing. Ambiguous containment and different PDB contexts are not folded.
- The right pane keeps original measurements, parameters, provenance and attached
  post-analysis together. Design-internal refolding is not another design row.
  Missing analysis is reported as missing, never as a zero or an inferred pass.
  Protein–ligand complexes use protein cartoons without side-chain sticks and keep
  native mmCIF atom names, coordinates and connectivity. Missing legacy pose links
  are distinguished from score-only results. Recovery requires a unique exact file
  checksum with matching source context; conflicting references are never guessed.
  Historical MN-Ligand docking links can also be reconciled with
  `scripts/reconcile_legacy_docking.py`: `plan` compares the original attempt,
  engine, compound, replicate, numeric scores, pose path and exact receptor frame;
  `apply` requires that unchanged plan, an administrator and a new SQLite recovery
  backup. It stores portable copies of the verified coordinates and an audit of
  the replaced links, without importing molecules, modifying scores or deleting
  historical representations. Apply on the owning workstation, not a peer copy;
  normal replication distributes the corrected source records. Source conflicts
  and concurrent SQL edits fail closed. Rehearse against a separate database first.
  Molecular-entry replication snapshots allow up to 8 MiB for accumulated
  scientific evidence; other metadata remains limited to 2 MiB. Synchronization
  pages are byte-bounded to 16 MiB and retain their continuation cursor.
- **Molecular dynamics** opens a study → replica tree, with saved RMSD, RMSF,
  gyration, contact and thermodynamic plots in the middle pane and the exact
  source pose / recorded topology snapshot on the right. Endpoint energies and
  trajectory analyses remain separate, source-qualified calculations. See
  [MD browser semantics and limits](docs/md-data-browser.md).
- Recorded PDB references have separate target folders, with exact protein
  constructs underneath when several exist. An identical sequence does not
  merge different PDB studies or their receptor preparations. Method folders
  select that method's own saved evaluations and coordinates. Nesso affinity-only
  calculations appear under **Binding affinity**, not as invented structures.
  Calculations without an explicit PDB reference remain accessible under a
  **PDB unspecified** target context instead of being guessed into a PDB study.
- Native result ingestion and later Results selections use the same exact-target
  registration contract. Target accessions come from explicit input metadata,
  an accessible selected/byte-identical SQL representation, or the coordinate
  file's accession field, never from a display name or a sequence-only guess.
  `studio.target-reference.v1` preserves recorded, unspecified and conflicting
  references separately from canonical molecule identity. Conflicts withhold the
  PDB assignment without merging studies. Missing reference metadata is not a pass.
  Original structures, scores and attached analysis carry the same reference;
  post-analysis inherits the exact selected source rather than its output name.
  Registered artifact-contract workflow IDs also supply purpose when a native
  adapter does not repeat its workflow ID in the job's input or metadata.
  Successful coordinate-free affinity calculations are recorded calculations,
  not passed designs. Unreviewed screening inputs remain outside saved outcomes.
  Database-bound OpenMM/GROMACS submissions retain owner-qualified pose lineage;
  ingestion checks the saved pose, receptor frame and staged input-complex digest
  before attaching MD measurements to the existing ligand. Changed/missing source
  inputs are withheld, not promoted as another molecule. These contracts apply to
  new registrations; existing data is not bulk-reingested by opening the browser.
- **Folder properties** and **Result / molecule properties** open shared, typed
  editors for project, dataset, compound/target, saved outcome and explicit dataset
  membership annotations. The left tree stays navigation-only. Dialogs identify
  the affected scope; Save is explicit and Cancel/Close discard drafts. Project
  properties use the same editor on the Projects page. Scientific fields remain
  read-only; project moves, cleanup and access management stay separate actions.
- The page opens SQLite read-only, including when derived Evaluation indexes are
  missing. It never indexes workdir jobs, runs an analysis or admits candidates
  merely because somebody browses them.
  Explicit metadata saves use a separate writable transaction, not this reader.

Automatically named designs use `Design_<generating-computer>_<creation-time-UTC>`.
The time comes from the individual native output, never the run start, SQL
registration, import or transfer time. RFD4 retains its embedded CIF creation
stamp; original native structure-write times are explicitly distinguished when
an engine did not record a separate sequence-generation timestamp. Missing
creation evidence is not replaced by a fabricated time. Short stable collision
suffixes are used only when needed. There is no distributed counter or
score-dependent renumbering. Target, engine, run, replicate and native names remain in
`metadata.studio_naming` and searchable aliases; molecular fingerprints,
candidate IDs and Evaluation IDs do not depend on display names. Meaningful
user-supplied names are retained. Unresolved target names are not guessed.

Target folders in both browser pages use the shared SQL-backed component name
resolver. It prefers a descriptive registered target name, then an accessible
named input/reference with the exact same molecular contents. Designed-binder
names and whole-complex/compound names are not used as protein-target names.
Existing aliases stay searchable. If SQL has no descriptive name, the browser
retains an explicit recorded label or shows a type/length fallback rather than
guessing a biological identity. No target-specific naming rules or online lookup
are needed while browsing.

`scripts/curate_library_names.py` provides a separate administrator-only
plan/apply workflow for historical naming and exact-target registration. It
edits only source-owned collections, requires a new integrity-checked SQLite
backup, rejects stale reviewed rows atomically, and preserves original target
references alongside canonical links. Optional reviewed reference constructs
can name an exact target or uniquely matching crop; names alone never link data.
Apply on owning workstations and synchronize through normal metadata replication.
`scripts/reconcile_legacy_targets.py` separately plans and backs up missing
MN-Ligand target links. Docking uses the actual copied receptor, not a reused
artifact ID or an unverified reference checksum. Cofolding/affinity uses the
literal protein chains in the exact compound's preserved model input. The plan
retains source-file hashes and original target references, rejects conflicts,
checks source snapshots again before applying, and never imports more candidates
or changes scores, coordinates or admission decisions. Browsing does not run this
maintenance operation. Historical repairs must run on their owning workstation;
mixed-version readers need the new browser code to expose all activity folders.
The [creation-time follow-up](docs/design-creation-naming.md) explains source
evidence, retention during downstream processing, and the backed-up recovery tool.

Studio also supports an optional [workstation cluster](docs/workstation-cluster.md):
shared job visibility, machine availability, remote submission through local
schedulers, and analysis on the workstation that owns its input data. Enable it
in Settings → Workstations or with the `cluster` CLI commands. It is disabled by
default and does not move existing results or scheduler jobs.

## Tool presets and experience levels

Choose **Tool preset** and **Experience level** on Projects, All tools, or
Pipelines. Beginner shows a smaller selection. Intermediate includes Beginner,
and Advanced includes everything available in that preset. Students can change
levels freely. Studio remembers a separate level per account and preset on
this computer. Changing the account assignment resets the starting choices.
Switching views clears discovery filters and keeps the open canvas, existing
steps, connections, decisions and results intact.

### Assign different menus to students

1. Open **Users & access → Student presets & levels** and select an account.
   You can copy another student's settings as a starting point.
2. Tick the presets for this student. Changing one tick switches to a fixed
   list. **Include all current and future public presets** restores the public
   menu and clears private selections. **Clear all** starts an empty list.
   Saving an empty list offers no new tools or nodes.
3. Choose a starting preset and level. Optionally select different starting
   levels by preset. Click **Save student presets** before switching students.

Unassigned accounts start with the public presets at Beginner. Administrators
start at Advanced. A student's **All tools** view combines only their available
presets at the selected level. Administrators can use **All tools → Advanced**
for the entire catalog, guided setup and capability matrix.

### Edit preset contents

In **Settings → Tool presets**, edit a preset or choose **New preset** and
select an existing view or an empty list. New custom presets start with
**Assignment only** enabled. Assign them explicitly to students or switch
that option off to publish to the public menu. Turning off **Visible** hides
the preset for everyone without removing assignments.

Open **Tool tiles**, **Pipeline nodes** or **Decision controls**. Tick a level
to include that item there and at all higher levels. Untick **Intermediate**
to keep only **Advanced**. Untick **Advanced** to remove the item entirely.
Search by name or category, or tick **Selected only** to review the current
list. Filters leave all other selections intact. If / Else and While require
Report, so their ticks update together when necessary. Check the preview and
click **Save preset** before changing presets.

Each tile lists its registered pipeline nodes. Ticking the tile includes
all of them at the same levels. In **Pipeline nodes**, light ticks show
which choices a tile requires. A shared node follows the earliest selected
tile. Unticking a tile keeps any other tile's requirements and any ticks
you made independently. Older presets keep their explicit node choices.
You can include a standalone node without adding a tile.

Built-in levels use catalog headings, form size and repeated variants as
display heuristics. They do not measure scientific difficulty or run quality.
Saved pre-level menus retain their selections across all three levels until
edited. Restoring a built-in returns it to the current catalog defaults.

### Move categories and inspect links

Administrators can open **Settings → Categories & links** and search by
tile, node or category. Each row moves as a group. If two tiles share a
node, both tiles appear in one row. Selecting one tile in a preset still
leaves the other tile independent. Standalone nodes have their own rows.

Tick the rows to move. **Selected only** shows your choices across filters.
Choose an existing category or type a new one and click **Move selected**.
Use **Restore categories** on selected rows to return to catalog defaults.
The default for a linked group is its primary tile's heading. Changes apply
to the shared catalog across presets and workstations. They leave the
original function tags, preset membership and pipeline behavior unchanged.

**All tools** shows the category and node names on each tile. In the pipeline
library, search by tile name to see its nodes. The library and step inspector
list the matching tiles available in the current view.

These settings organize discovery. They do not grant or revoke project access,
control execution permissions or hide existing user work. Edited presets store
stable IDs. Entries unavailable on a workstation stay saved for other computers.
Connected peers exchange assignments and preset definitions on the regular
heartbeat. Open pages update on the next interaction. Stale edits require a
reload. Concurrent changes made offline use the higher version of the shared
settings document, with workstation ID as the tie breaker.

## Create and activate the environment

From this directory:

```bash
conda env create -f environment.yml
conda activate mn-molecular-design-studio
```

The environment installs Molecular Design Studio, the sibling
`mn-compute-scheduler` client package, and CUDA-enabled PyTorch for active-
learning training and inference on NVIDIA GPUs. The same PyTorch build also
supports `pydssp`. It does not install or edit the previous protein design app.
The scheduler API is a separate service and must already be running before
submitted Studio jobs can be claimed.

The scheduler checkout is expected next to this repository at
`../mn-compute-scheduler`. For a pip-only setup, install the optional scheduler
extra with `pip install -e '.[scheduler]'` instead. The scheduler client reads
`MN_COMPUTE_SCHEDULER_API_URL` (default `http://127.0.0.1:8765`) and the optional
`MN_COMPUTE_SCHEDULER_API_TOKEN` from the environment. Set
`MN_MOLECULAR_DESIGN_STUDIO_SCHEDULER_MODE=local` only to explicitly use the
Studio's local worker queue.

## Start the local API

```bash
mn-molecular-design-studio api
```

Authentication defaults to production mode. For local development and UI
testing, both the API and Streamlit process can be run with authentication
disabled and a synthetic local admin account. Set this in each terminal before
starting that process:

```bash
export MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE=development
mn-molecular-design-studio api
```

In a second terminal, export the same setting before running Streamlit. The
development identity is not stored as a real user, and account creation and
password management are disabled in this mode. Keep development mode bound to
localhost. Unset the variable or set it to `production` before testing real
user accounts; changing modes requires restarting the API and Streamlit.

```bash
export MN_MOLECULAR_DESIGN_STUDIO_AUTH_MODE=development
streamlit run mn_molecular_design_studio/run_app.py
```

The API binds to `127.0.0.1:8766`. Interactive API documentation is available
at `http://127.0.0.1:8766/docs` while the server is running. Admin API requests
can use absolute paths or managed `app:///`, `reference:///`, and `runs:///`
paths; relative paths resolve from the server's working directory, or an admin
may pass `?base_dir=/path/to/inputs`. Regular users are limited to their private
uploads, shared reference files, and files inside jobs they can access; they
cannot choose a server-side `base_dir`.

Initial endpoints cover workflow discovery and schemas, individual workflow
and campaign validation/submission, and job listing, inspection, result
retrieval, artifact listing, and cancellation. `GET /api/v1/jobs` accepts
search, status, workflow, and task-group filters plus `limit`, `offset`, or a
cursor, and returns `items`, the filtered `total`, and `next_cursor`. Job facets
are available from `/api/v1/jobs/facets`.

## Start the Streamlit catalog

```bash
streamlit run mn_molecular_design_studio/run_app.py
```

The Streamlit app includes the workflow catalog, job results, molecule
database/import, and multi-engine pipelines.

## Run tests

Install the test extra in the Studio environment, then run the full offline
suite:

```bash
pip install -e '.[test]'
python -m pytest
```

The tests cover Boltz and BoltzGen input contracts, BindCraft and BindCraft 2
settings and target validation, workflow validation, job metadata, and the
scheduler submission boundary using a fake scheduler client. They do not start
containers, use GPUs, or submit jobs to the live scheduler.

## Accounts and project access

In production mode, create the first administrator account once, from the
computer running the Studio:

```bash
mn-molecular-design-studio create-admin
```

The command prompts for the admin username and password. Once signed in, use
**Users & access** to create user accounts with temporary passwords and grant
access to selected projects. New users must change their temporary password at
first sign-in. Passwords are stored as scrypt hashes; session tokens are stored
as hashes and expire after 12 hours.

If you forget the admin password, recover it from the Studio host with
`mn-molecular-design-studio reset-admin-password`.

Users can see jobs in their current projects. Removing project membership also
removes access to jobs and artifacts they created in that project. Jobs without
a project remain private to their owner and administrators.
Admins can see all jobs and projects, including existing runs that predate
accounts. Job listing, result details, artifact downloads, cancellation, and
the workflow API all check access on the server. The API is still bound to
`127.0.0.1`; API clients sign in with `POST /api/v1/auth/login` and send the
returned bearer token on later requests.

By default, Molecular Design Studio stores its data in
`~/.local/share/mn-molecular-design-studio`. Set
`MN_MOLECULAR_DESIGN_STUDIO_HOME` before starting the API and Streamlit app to
choose another workspace. Both processes must use the same value.

Administrators can use **Settings → Storage & synchronisation** to check local
capacity, compare peer counts and inspect the Results catalog without rebuilding
it. **Change folders** switches the active location and leaves existing files in
place. Finish active work first. Use an empty folder or a previous location
recognised by this Studio catalog. **Backups** groups database snapshots in
`<workspace>/backups` by their shared filename prefix and offers a read-only
SQLite quick check. Coverage of original runs, portable scientific files and
service configuration must be checked separately.

In **Settings → Advanced → Workflow API**, test a trusted address before
saving it. The interface checks the Studio build again on save. An address
set with `MDS_API_BASE_URL` takes precedence and is read-only here. Changing
the request destination leaves service listeners and workstation placement
unchanged. **Diagnostics** compares versions and worker folders and offers
a report without account names, workstation names, paths or credentials.

The Settings page stores the Results directory as `results_directory` in the
workspace's `settings.json`. Studio loads that value into
`MN_MOLECULAR_DESIGN_STUDIO_RUN_DIR` for API requests and scheduler workers. Do
not set that variable to a different path in only one terminal when the app is
using its saved Settings value. See [the scheduler worker runbook](docs/scheduler-worker.md)
for path checks and safe recovery steps.

Job records are indexed in SQLite at
`<workspace>/database/job_catalog.sqlite3`; the catalog stores searchable
metadata and relative links to the files under the configured results folder.
Inputs, results, logs, structures, and other run artifacts remain in their
per-job folders. The catalog is rebuilt from those folders when needed, so it
does not become the only copy of job data.

Projects are created in the Studio-owned organization and are required when
launching a tool, pipeline, or molecule import. The local API rejects job
submissions without a valid project. Rosetta and ipSAE show completed complex
results from the selected project only, and save each analysis job to that same
project. Their project selectors can also create a project in place. Existing
jobs without a project can be assigned one from the job details page.

Each job keeps its files in the Results folder and stores its project link in
the Studio marker and SQLite job catalog, so Results can search and filter runs
from different tools together.

New workflow submissions are registered with `mn-compute-scheduler` under the
`mn-molecular-design-studio` app ID. The Studio worker bridge starts only after
a user submits a workflow, claims only Studio workflow jobs, heartbeats active
leases, and passes scheduler allocations to the existing app-owned worker.
Scheduler records keep paths to the result and metadata files; structures,
logs, inputs, and result data remain in each run folder. Studio jobs wait for
the central API if it is unavailable; they are not silently sent to the local
queue, which could bypass shared resource accounting.

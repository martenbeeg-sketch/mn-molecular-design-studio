# Data browser tables and CSV

The tree shows scientific methods, recorded dates and stable experiment numbers.
Import history remains in **History** and original collection/run identifiers;
“Imported study” is not used as a navigation label. These presentation changes do
not rename SQL identities, merge studies, or assert a filter pass.

PDB target folders use one activity-based route: target → docking → tool →
experiment, or target → molecular dynamics → study → replica. Protein constructs
are not parallel folders containing the same results. **Refine this level → Target
construct** selects an exact recorded protein target when multiple constructs are
present. The default **All constructs** also retains results whose exact construct
was not recorded; selecting a construct does not guess such a link. Exact target
identifiers remain distinct, with **Target construct** and **Target sequence**
available in the table and CSV. The existing Database page is unchanged.
Construct labels use the calculation's recorded receptor/PDB context, so a shared
sequence named under another PDB does not relabel the selected experiment.

## Compare saved protein models

Open **Compare models** in ProteinScope. Select two to four models. **Side by
side** links cameras and displays saved measurements on their original scales.
**Sequence comparison** shows observed chains in the original coordinate
frames. **Superposition** overlays the models and reports the number of paired
Cα positions and RMSD in Å. Pick the reference and one chain per model. Turn
off **Selected chains only** to show the rest of each structure in the same fit.

Select a letter or pick a residue on a selected chain to highlight its column.
The labels use original chain names and residue numbers. Each sequence is
aligned separately to the reference. Insertions share space between reference
residues. A dash indicates a gap in that alignment. Only observed residues are
shown. Equally scoring alignments are flagged. The display fit uses paired
Cα positions and leaves saved structures and scores unchanged.

## Browse results and individual models

In ProteinScope, **Per result** groups related evaluations. Use the saved
structure menu in the inspector to see a different model and its own scores.
**Per model** gives each saved structure its own row. Switching between them
keeps the open model when its exact structure and evaluation are available.
Changing the grouping clears checks. Use **Back** to return to the previous
grouping and checks.

Repeated names get a method, a candidate identifier or a shortened row ID
where needed. Individual rows include recorded model, replicate or coordinate
role information. These labels help distinguish rows in the table, plots and
comparison. Names and identifiers in the database and CSV stay unchanged.

## Compare saved Foldseek runs in ProteinScope

Open **Lists & Foldseek** next to the method filter. In Structure layout,
open **Results, filters & analysis** first. The dialog counts matches
in the current folder before the other search and measurement filters.

- **Match a list** accepts pasted lines or a UTF-8 file. Use exact structure
  IDs for individual models, full names or molecule and candidate IDs for
  records, or complete protein chain sequences. FASTA records may wrap across
  lines. The Structure ID column of an exported CSV can reopen the same models.
- Choose up to four saved Foldseek runs. Each run has its own clusters and
  **Representatives only** switch. Cluster numbers have meaning within a run.
  Run assignments are joined by saved structure identity, never by cluster
  number or a similar name.
- **Any run** keeps the union of matching models. **Every run** keeps the
  intersection. **First run only** subtracts matches in the other runs from
  the first. A model missing from a run has no recorded match in that run.
  Missing, failed and conflicting records do not establish non-membership.
- After **Apply filters**, each run gets a column showing the cluster, role
  and saved cluster size in parentheses. **Rep** means representative and a
  dash means no linked report. CSV exports keep separate fields per run.
  Use **Compare models** to inspect checked structures side by side.

Only registered, accessible assignments linked to models in this folder are
available. Browsing these records starts no new search. Switching between
result rows and individual models resets checks. Within a listing, checked
rows can remain selected when a filter hides them.

## Select models from a ProteinScope chart

Turn on **Charts** in ProteinScope. The chart follows the folder, search,
list and Foldseek filters across every page. Choose a method and version.
Use **Per model** for one row per structure. **Per result** can group
multiple models into a single row.

- Use **Scatter** to compare two saved measurements or **Distribution** to
  see counts for one. For long menus, choose a source for each axis. **Key
  measurements** offers shortcuts. The full sets remain under **Native
  results**, the named analysis or **Admission evidence**. A fraction next
  to a measurement shows how many rows have that value.
- The final distribution interval includes the maximum. A row missing
  either required measurement stays in the table until you select points or
  apply a filter. **Filter values** includes missing values, inclusive limits
  on each axis and sorting by the first measurement.
- Click a point or bar to narrow the table. Shift-click to add more, or
  choose the box or lasso tool and drag. Return to the pan tool for single
  clicks. **Clear plot selection** restores all matches for the current
  filters. The table and **Current listing** CSV use the same matches.
- When the chart matches two to four distinct models, its **Compare** button
  opens those models directly. **Check rows** adds the matches to existing
  checks. **Compare checked** uses the table checks across all pages.
  **Save selection** saves only the current
  matches to a personal selection, independently of other checks. Review the
  molecule and structure counts before saving. Several selected models of a
  molecule stay together in the selection.

## Explore measurements across pages

Select a folder and turn on **Explore measurements across pages**. Choose a
method and version when several are available, then a measurement. The chart,
minimum, median and maximum describe all matching pages for that method before
you apply a numeric range. The last interval includes its upper limit.

Use **Show** to find missing or nonnumeric entries, require a recorded value,
or set an inclusive range. Either limit may be blank. Zero is a recorded
value. **Order** sorts all matching rows and puts missing values last. The
selected measurement stays visible in the table. Row details, selection and
CSV export follow the filtered list. Turning exploration off restores the
folder listing.

The first request reads up to 250 results per batch. A session retains one
set of numeric columns with at most one million finite values. Narrow the
folder or search if it exceeds this limit. Only recorded values are used.
The controls leave stored results, scores and admission decisions unchanged.

## Navigation performance

For large libraries, Home reads the saved results in batches. ProteinScope can
reuse the protein rows from that pass within the same session, access scope
and database revision. If the rows exceed the cache limit or the data changes,
ProteinScope reads the current folder again.

Project/root outlines are precreated from the current accessible metadata, without
reading result inventories. Their arrows expand/collapse in the browser without a
server rerun. Result inventories are prepared on first selection and reused when
returning to a folder; activity/tool branches and counts are also reused for the
same snapshot. The session-local inventory cache holds at most eight scopes and
32,000 raw evidence rows. Oversized folders still open but are not retained there.

Every server interaction still checks fresh group access and the SQLite data version.
Local/peer edits, deletion, permission changes, database replacement and reopening
the database watch invalidate cached views. Nothing is shared between users or
persisted as a second scientific catalog. Very large folders and the first index
load can still take time; **Refresh SQL view** discards the session cache explicitly.
PDB-specific observation queries exclude other receptor contexts in SQL before
decoding rows, while keeping structure/source evidence needed for legacy links.

## Flexible workspace

**Workspace → Split** retains the original folders/table/details layout.
**Table** hides the details pane and gives the table the available width;
**Structure** hides the table and expands the structure/details pane, with a
taller 3D viewer. Focus modes automatically unpin folders. **Pin folders** can
keep the tree beside either focused pane, or unpin it in Split to widen both
remaining panes. When unpinned, **Folders** opens the same navigation and
refinements as an overlay, without leaving the current workspace.

Folder, search, page, table row selection and chosen structure are retained
across layout changes. Structure focus offers **Result on this page** to inspect
another result without restoring the table. Batch checkboxes remain a separate
selection for analysis; inspecting another result does not add it to that batch.
Search, column choices and CSV controls remain in **Results, filters & analysis**
in focused workspaces. A compact toolbar above the table shows the result count,
analysis scope and **Analyze · BinderScope**. Open the result-count control for
**Rows shown** and paging. MD studies retain their analysis/production selectors
under **MD analysis & snapshot selection**. Hidden details are not rendered in
Table mode. These are session-local presentation choices, not SQL changes.

The middle table always offers project, method and linked target, even when all
rows share those values. **Table columns & CSV export** adds native result fields,
recorded scientific input parameters, replicas, attempts and source identifiers.
Sequence/SMILES, linked target identifiers and recorded PDB references are also
available as columns and in the CSV.

### Whole-view tables and batch analysis

**Result count → Rows shown → All** displays the complete matching view without paging for up to
1,000 entries and is the initial choice for folders within that limit. The grid
scrolls rather than creating a separate structure viewer for each row. Switch to
50, 100, 250 or 500 rows to restore paging. Larger folders retain paging to limit
transfer and memory.

**Open** in the Preview column inspects a result independently from the checkboxes.
**Select page** adds the visible rows to the selection. Search, refinements,
paging and workspace changes keep checks within the current folder and listing.
Open the selected count to review checked rows, including hidden ones. **Clear
selection** removes all checks. **Back** restores the previous folder or listing,
filters, page, checked rows and inspected version. The browser verifies retained
identities against the accessible catalogue and drops removed or replaced rows.

**Analyze · BinderScope** starts with checked protein designs with an exact model.
For a result with several models, choose a saved structure or check the exact row
in **All saved structures**. Use **Choose designs → All matching designs** to
explicitly include eligible designs across all matching pages. Clearing the
selection leaves analysis disabled until a scope is chosen. Opening
a saved report uses the row's **View BinderScope** action and needs no checkbox.
The dialog checks
exact complexes and settings and lists exclusions before submission. Only eligible
protein-design complexes are analyzed; docking ligands and MD records are not
silently included. Opening the dialog does not launch jobs. Read-only development
preview allows inspection but keeps final submission disabled.

In that dialog, **Analyze** checkboxes are the final queue selection. Designs with
completed, verified BinderScope reports for the exact saved complex and chain
selection in the same project start unchecked. Failed/incomplete assessments,
other models or component selections, and missing/conflicting report digests do
not suppress a new assessment. This is not automatic protocol/version reuse.
Individually tick an assessed design, choose **Include all**, or restore
**Unassessed only**; none of these actions queues work until **Queue BinderScope**
is confirmed. Existing results and original admission decisions stay unchanged.

The settings column is labelled **Binder format**, not topology: **Protein**,
**Linear peptide**, **Cyclic peptide (head-to-tail)**, or **Not recorded**.
Linear refers to backbone connectivity, not an unfolded or
disordered conformation. Disulfide/side-chain loops do not imply head-to-tail
cyclization. Historical parameter values remain unchanged for compatibility;
renaming these UI labels does not reclassify molecules or rewrite prior results.

The table sends only chosen columns to the browser. Hidden provenance/report JSON
remains server-side until requested through a column choice, inspection or full
CSV export. SQL summaries are batched and cached for the displayed window; cached
metadata is still invalidated by current access and database changes. Initial SQL
index/folder preparation and analysis-input validation are distinct from the cost
of displaying or scrolling 500 table rows.

Automatic column presets follow the selected activities: designs prioritize
admission and generator confidence; docking prioritizes native affinity/pose
scores; prediction/cofolding prioritizes confidence; binding-affinity calculations
show native affinity outputs; MD prioritizes recorded duration and RMSD summaries.
The preset can be overridden, including **Compact** and **All columns**, without
changing the tree or workspace layout. Missing values remain blank; zero
and false are preserved. Metrics absent from SQL are not calculated from files.

An MD study is labelled by its recorded simulation engine, not the namespace of
an arbitrary analysis observation. Production is the representative when present;
MM/GBSA, MM/PBSA and MD-analysis records remain attached to the same study. The MD
table shows whether production is recorded, replica and distinct production-segment
counts, and saved analysis types. A displayed segment duration is not a cumulative
study duration: continuation segments are not summed without verified lineage.
Endpoint-only imports explicitly say **Production: Not recorded**. The expanded
evaluation CSV retains each calculation's own method and original observation ID.

Each table row uses its displayed original Evaluation. Scores from other models,
tools are not merged or ranked into it. Native scales are
not automatically converted between tools. Actual recorded per-row seeds take
precedence for display, with a differing configured seed retained as
`Input · requested_seed`. Admission-only measurements are separately labelled
**Admission evidence**, never reconstructed as a new Evaluation.

## Attached analysis

Post-analysis is loaded in one batched, accessible molecular-cohort query for the
visible page, using the same design/target relationship contract as the details
pane. Each tool has its own status and native score columns. Numeric cells require
one completed evaluation on the selected structure, with no conflicting target or
declared component selection. Analysis on another model, a derived structure,
sequence-only evidence, unknown status and unresolved links is labelled but does
not supply a same-structure numeric score. Multiple completed evaluations are not
collapsed, even if their scores agree. Design-internal refolding and filter
decisions are not presented as post-analysis.

MD analysis additionally requires an exact recorded production-segment link,
replica and study in the same accessible owner, project and workstation.
Starting complex and pose identifiers must agree. The table labels the
relationship **Recorded MD segment**. Different analysis windows remain
separate evaluations. Search by compound ID, PDB ID, study or starting pose.

Within a study, **SQL summary** shows the selected replica and production
segment, including endpoint calculations that explicitly span that segment.
The browser labels analysis-only studies when the production record is missing.
A duration mentioned by an analysis never creates a production segment.

**View molecule results** from a result-backed dataset follows the saved
structure ID when available. If there is no unique visible match, choose a row
to inspect. The viewer keeps the requested version separate from other models.

The absence label is **Not recorded**, not “not analysed” or “passed.” Every linked
evaluation, its version, parameters, source reference, relationship and original
metrics remain in the per-tool JSON **Records** CSV column. A dedicated scored
evaluation identifier identifies the source of each populated numeric column.
Reference/input library rows say **Not applicable** rather than borrowing the
post-analysis of a design or pose elsewhere in the same molecular cohort.

### BinderScope from the table

Click **View BinderScope** directly beside a design's name in the table. The
name and viewer column stay visible while scrolling horizontally. No checkbox
selection is required, and inspection does not change the analysis batch.
Rows with multiple assessments offer **Choose assessment (N)**; rows without a
verifiable saved report have no action. The same popup opens in Split or the
full-width Table workspace without a separate toolbar or details pane. Structure
workspace retains its focused-result shortcut. These are UI actions, not extra
scientific columns in the prepared CSV export.
Batch selection for **Analyze · BinderScope** remains a separate action.
Opening a saved assessment never queues a calculation or changes
admission. Multiple completed same-model assessments require an explicit choice;
neither the newest nor the best is silently selected. Access, current completion
and exact model relationship are checked again when opening.

Automatic/activity presets include BinderScope status, buried interface area
(Å²), H-bonds, salt bridges, buried unpaired polar atoms and contacted/requested
hotspots when recorded. **Table columns & CSV export → Show optional BinderScope
details** adds assessed model, analysis version, mean binder pLDDT, N/C tag
accessibility, terminal pLDDT/confidence and target-reference Cα RMSD. Individual
columns can still be chosen manually. Compact remains compact; All columns and
CSV include all available details regardless of the toggle.

These are separate post-analysis columns, never substitutes for generator
confidence or filter evidence. Missing assessments say **Not assessed**; missing
numbers remain blank, while zero contacts and zero unpaired atoms remain zero.
Unspecified/unavailable hotspots are labelled, not converted to 0/0. Confidence
requires an explicit recorded pLDDT interpretation; no B-factor guessing occurs.
Tag accessibility retains family-specific differences; “free” is a geometric
prediction, not an experimental verdict. Cyclic termini are not applicable.

The page reads a small batched summary from saved SQL reports, without loading
coordinates or full reports per row. A conflicting report/SQL checksum does not
supply scored cells or an inspector shortcut. Legacy recorded metrics without a
complete report remain visible but cannot open a guessed report. No schema or
production-data migration is needed. Full report/coordinates are read only on
explicit inspection and retain the existing access and checksum checks.

Use **Prepare CSV**, then **Download CSV**:

- **Current listing** exports every matching row across all pages, including all
  available columns, regardless of which columns are displayed.
- **All original evaluations** expands those same selected results into separate
  original evaluation rows for their recorded models/replicates. It does not add
  post-analysis entries or unrelated calculations outside the selected folder.

CSV uses UTF-8 with a BOM, native field names and unrounded numeric values.
Arrays/objects occupy JSON-valued cells. Strings that could execute spreadsheet
formulas receive a leading apostrophe; negative numeric measurements remain
numbers. The complete CSV is prepared only on request. Normal navigation batches
SQL reads for the visible page rather than hydrating the whole database.

## Small Molecule Scope and final redocking

Choose **Small Molecule Scope** on Home to compare final redocking results.
Use **Library results** for the curated collection. Search by compound ID,
name or a SMILES fragment. Each comparison keeps the recorded engine,
target, score units, assessment status and original pose reference. The
pose viewer checks access and verifies the original bytes on demand.

**Earlier interaction analysis** shows saved scores, contacts and
residue-specific observations on the original poses. The earlier ranked
and paired analysis tables are indexed separately. Only observations
matching the selected compound ID and exact SMILES from the same owner
and project appear here. A verified upstream reference also requires a
matching run and original pose ID. A match alone cannot establish why a
compound was selected or what a new pose does.

To register an existing comparison, open a final redocking run in **Results**
on its owning workstation. Under **Add to Data Browser**, select any other
receptors and the earlier analyses you want to connect. Choose **Register
selected results**, then **Open in Small Molecule Scope**. Only the owner
or an administrator can register a run. Sibling redocking runs must use the
same saved compound set. Earlier analyses are checked against the entire
original export, but only matching compounds are stored and synchronised.
Registering an earlier analysis directly includes the entire analysis.
Linking it later preserves existing registrations.

For new pipelines, the **Results** node offers **Add final docking and
interaction results to Data Browser**. Enable it on every Results node in
a combined export to register on completion. Unregistered older pipelines
without this setting stay in Results. Workspace refresh retries enabled
or previously registered runs, preserving linked subsets. Active-learning
worker batches stay in Results. Registration leaves the curated Library
and the original job files unchanged.

With molecular database sharing enabled, the parent workstation publishes
the registered rows, measurements, contacts and pose references to paired
peers. Each peer checks the transferred data before showing the run and
checks the local job, owner, project and user permissions when reading it.
Open a pose to fetch the original from its owning workstation. This requires
a connection to that workstation and access to the originating job. The
viewer verifies the file against the saved SHA-256 digest. The indexes
under `database/screening` can be rebuilt from Results using the same
selection of runs.

If a run needs attention, expand the notice on Home to see its ID. On a
writable workstation, an administrator can select **Retry indexing** for
the displayed runs.

On each workstation, an administrator can check existing screening runs
using the Studio runtime environment. The first command reports pending
indexes and exits with status 1 if any need attention. The second builds
only missing or stale enabled indexes and repairs existing registrations.
The third explicitly registers a historical comparison. Supply all selected
run IDs in the same command to limit the earlier analyses to the final set.
All three leave the source runs unchanged.

```sh
python -m mn_molecular_design_studio.screening_index
python -m mn_molecular_design_studio.screening_index --apply
python -m mn_molecular_design_studio.screening_index --run "$FINAL_ID" --run "$EARLIER_ID" --apply
```

If a run stays pending, check its ownership, final Results node counts,
saved compound set, normalized candidates and assessment or shortlist CSV.
An unmatched candidate, conflicting pose reference or conflicting displayed
measurement prevents publication of the incomplete index. Rows without a
measurement remain visible when the source explicitly includes them.

### Previously indexed active-learning jobs

Removing old automatic inputs is a separate administrator operation.
Back up the molecular and replication databases on each owner first.
Use `bulk_screening_maintenance.remove_automatic_bulk_records` with explicit
local worker references, owner, project, `training_parent` and the
per-workstation `expected_count`. Review the default dry run. Apply the
same arguments with `dry_run=False` only after confirming the selection.
A changed original score row, reused identity, additional linked record
or mismatched campaign stops removal. Check the deletion records on
peers after normal synchronisation. Shared receptors and the original
worker files remain in place.

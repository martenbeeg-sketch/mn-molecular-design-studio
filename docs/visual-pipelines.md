# Visual pipelines

Open **Pipelines** and select a draft or choose **New pipeline**. On a blank
canvas, select **Choose input** to browse sources. **Add step** opens the tool library at any time.
The **Inputs** tab limits the list to sources. **Details** shows descriptions
and connection types. To see the current draft, choose **Steps** or press
**Ctrl+F**. Steps with issues appear first.

**Compact** guides connections and shows the main settings. **Full** adds
manual wiring, scheduling controls and advanced settings. In either view,
double-click an existing step to edit it.

Administrators can open **Users & access → Student tools**, choose a student
and turn on **Customize tools for this student**. Start from the Compact
checklist, add or remove tiles and review **Other pipeline nodes** for inputs
and results. **Save student presets** applies those choices in both views.
Turn customization off and save to follow shared presets again. The menu
affects new steps, including copies. Existing work and API permissions stay
unchanged. Try the checklist without saving in **Settings → Tool presets →
Try a student menu**.

Click once to trace a step’s connections. Choose **Connect from…** for a step
already on the canvas or **Add new source** to create and wire a compatible
input. Use **Add next step** or the **+** beside an output to extend a branch.
Choose an activity, then a tool. You can also search by an alias such as
**AF3**, **RF4** or **UniDock**. Expand **Connect an existing step** to
reuse a card. If a match is unavailable, the picker explains which input or
task it needs.

Review the proposed wires on the tool card. A unique matching source is
preselected. Clear its checkbox to leave the input open. If several sources
or sockets match, choose one. For **Predict a complex**, check the task and
sources above the models. Choosing a model marked **Via Molecular inputs**
inserts the assembly step and connects it to the model.

For example, choose **+ → Dock compounds → Compare docking methods** from a
target. Choose a shared compound set or add a new one, select at least two
methods, then choose **Add comparison**. Each method gets its own settings
and sends its output to one new **Results & comparison** step. Configure
each method before running. Prediction models and sequence designers also
offer comparisons when at least two tools can share the input. One Undo
removes all the steps and wires added together.

Cards show selected inputs, key settings, filter rules and known quantities.
Zoom in or click a card to read more. Planned jobs and requested outputs
describe the draft. Actual results depend on execution. The canvas omits
counts it cannot determine from the available inputs.

**Saved-result handoffs** lists tools that read a saved job or manifest. The app,
API and MCP use the same declared compatibility matrix. In MCP, use
`tool_connections` with `view="connections"`, `operation`, `direction` and `port`.
Run validation also checks the graph's inputs and scientific constraints.

**Actions → Edit a copy** opens a new draft with its own ID. The library hides
unreadable or incompatible drafts and keeps unfinished, editable graphs.

**More → Decisions** opens the pipeline’s reporting canvas. **Step outcomes** can
read one step or every step in the recorded run. Route those records through
**If / Else** and bounded **While** nodes into named reports. You can also
select a step and choose **Add If / Else for this outcome** to start with that
step. The decisions are private display settings for a pipeline on this
workstation. A report cannot trigger a workflow. See the
[reporting walkthrough](manual-workflows.md#route-recorded-outcomes-to-reports).

Follow an existing link in the step inspector to visit its other end.
Double-click a card or click its pencil to open the step settings. To
disconnect a wire, click **×** on the wire or beside its link in the
inspector. **Undo** restores the connection.

**Connected inputs** shows each wire, its source and the role of the input.
For example, one structure can supply a sequence in **Molecular inputs** and
serve as a receptor in a docking step. MolView shows available structures,
including matches from a previous run. Change the record in its source step.

**Tool settings** uses the tool's controls. **Execution** shows the effective
batch size and where it comes from when batching is supported. Use **Pipeline
settings** for scheduler batches. Open **Advanced step settings** to rename
the step, replace it with a compatible tool or adjust branch controls.

Click **Choose from datasets** in a source step or standalone structure
input. The Datasets popup keeps the editor open. Browse folders on the
left or search by PDB ID. Select rows in the middle to inspect coordinates,
sequences or chemical structures on the right. You can select members
across folders and pages. **Select page** adds the visible matches.
**Clear all** clears the entire pending selection.

Click **Use selection** to return to the editor. In a pipeline, **Save step**
updates the draft. Cancelling leaves the pipeline unchanged. Import new
records in **Datasets** first. Results saved as datasets are available
here too. A loose Data browser record is excluded.

- **Target Structure** and **Ligand SDF** take one saved structure.
- **Structure collection** and **Sequence collection** accept one or more
  records. A multi-chain protein stays together as one sequence record.
- **Compound set** accepts a whole dataset or individual compounds.
  **Save step** freezes the selection with its names, identifiers and
  properties. Select the dataset again to refresh the snapshot.
- **Database selection** lets you select individual protein records. To
  match targets and designs, choose both dataset folders, then review the
  matches before saving.
- **Molecular inputs** displays its connected sources. For open inputs,
  choose saved records or connect a collection on the canvas.

Existing drafts keep their saved inputs until you replace them.

Shift-click several steps, then choose the group action in the footer or
**More → Group selected steps** to name, collapse or duplicate them. A
collapsed group exposes its boundary sockets. It keeps the original runnable
steps and wires in the draft. **Open group** shows the contents on the canvas.

The **Large-library screen** template preconnects the steps on the standard
canvas. Every step uses the same inputs and outputs as a pipeline assembled by
hand. In a complete screening graph, **More → Screening round** opens an outline of
the stopping decision and next batch. Select a step in the outline to edit its
settings. Run setup checks that the screening connections are complete.

The screening stack shows the selected centroid sample for round one, the
stopping criteria, and how the next batch is built. The selection block uses the
controller's sizing and rounding rules. Its counts assume enough unattempted
entries remain. The model-ranked and uniform random portions exclude previous
attempts from the screening library, and the random portion also excludes the
compounds already selected by the model for that round.

The screen uses two prepared datasets. **Predict** and **Select next docking
batch** refer to the same screening fingerprint library. **Centroid library**
draws the first-round sample from a completed, registered **Create centroids**
output. The centroid dataset may come from a different library with compatible
fingerprint settings. **Prepare library** and **Create centroids** are reusable
tools. The stages managed by the active-learning controller are available within
the complete **Large-library screen** recipe.

Open **Pipelines** and select a project. **New pipeline** offers a guided start or an empty canvas.
Choose an existing draft under **Saved pipelines**, or open a starting graph from
**Templates**. **Large-library screen** opens the complete screening graph.
Other template categories offer guided settings for choosing tools and inputs.
Select a canvas step to inspect its connections or click **Configure step** to
edit its settings. **Runs** lists project runs in the library. Choose **More → Runs** in the editor
to see runs of the current pipeline.

Search the tool library by name or filter by category, modality, function, and
input or output artifact. Cards list the registered connector names. Drag
between named sockets or use the **+** beside an output to browse compatible
next steps for that socket. RosettaLigand can take separate target, compound
set, and optional reference ligand connections. Filter candidates exposes
separate Pass, Fail, and Unresolved outputs.

**Structure preparation → TMol** scores input geometries, minimizes Cartesian
coordinates, or runs fixed-sequence FastRelax. Connect a saved structure
collection or a Ligand SDF node, or upload individual PDB, mmCIF, SDF or MOL2
files in the TMol setup. For protein–ligand complexes, supply interpretable
ligand chemistry in the structure or upload matching `.tmol` parameter files.
Results include per-input status, TMol beta2016 energies, and mmCIF outputs
that can connect to subsequent structure tools. The API/MCP workflow is
`structure.tmol` and runs in the existing CUDA 13 image with TMol 0.2.0.

To build a **Large-library screen** from a blank canvas, use the individual
blocks under **Library screening**. The docking block has separate sockets
for the initial centroid sample, receptor, and next-round batch. The stopping
decision has **Continue** and **Stop** outputs. Connect the selection block's
**Next-round batch** output to the existing docking block to close the round.
Use **Steps** to find missing stages and connections. When the
topology is complete, Run setup validates data and workstations for the
screening controller.
The binder settings offer complete native, comparative and modular workflows.
Specialist recipes, the blank canvas and legacy templates are under **Advanced**.
The MCP `pipeline_templates` tool identifies main starters, variants with their
parent IDs, and advanced starters. Existing template IDs remain callable.

The default binder recipe connects Target → RFdiffusion3 →
initial ProteinMPNN → Boltz-2 → Results. Backbone methods require initial sequence
design; co-design methods retain their sequences. Native BindCraft2, BoltzGen,
Complexa, Genie3 and PXDesign pipelines keep their internal stages and do not
receive redundant external redesign or prediction by default.

**Compare selected methods independently** creates separate branches, including
sequence, prediction, optional selection and Results nodes. Shared attempt counts
are not equal runtime or native acceptance budgets. Successful branches remain
available when another method fails; partial comparisons are labeled explicitly.
Failed measurement rows remain inspectable and do not count as successful branches.
Raw model ranking scores are not calibrated across engines. Workload summaries
report encoded attempt/sample counts, without inventing runtime estimates.

Molecular Structure Prediction has separate monomer, protein-complex, ligand,
DNA, RNA and cyclic-partner modes. Method choices respect molecular capabilities,
ligand notation and target-template requirements. It defaults to one engine;
samples, seeds, comparison and advanced engine settings remain configurable.

Optional SolubleMPNN retains parents alongside redesigned candidates and protects
the mapped interface, fixed motifs, antibody framework and cysteines using the
Phase 4 implementation. It is disabled by default and does not guarantee improved
experimental solubility. Optional evidence-based selection uses the existing
filter and Results infrastructure. Additional validation can run after an explicit
shortlist. See [Phase 5 implementation and validation](testing/task-catalogue-consolidation.md).

## Working on the canvas

Under **Molecular dynamics**, choose **Analyze a saved MD run** or **Prepare a
complex and run OpenMM**. Both starters connect the exact trajectory and
topology to the CPU analysis and Results. The simulation starter includes the
existing complex preparation tool. Connect its
MD measurements output to Results; branch the saved source to compare sampling
windows/settings. Source files stay read-only on the pipeline workstation.
This route calculates RMSD, Cα/ligand RMSF, mass-weighted Rg and geometric
contacts; it does not automatically perform GB/PB endpoint calculations or
chemical hydrogen-bond classification. See [MD analysis contracts and limits](md-data-browser.md#executable-md-analysis-tile-and-pipelines).

- Drag a block to any position. Drag between its sockets to connect steps.
- If cards overlap, choose **Arrange steps** in the footer to lay out the graph by its connections. Undo restores your previous layout.
- Branch an output to compare downstream engines; Results can collect several branches.
- Select a block to inspect it. Double-click to open the form. Main controls and **Optional settings** start with the saved values. **Reset to tool defaults** loads the tool's defaults.
- **Save step** updates the draft and keeps the wires. Use **Run** on the canvas to start the pipeline. **Cancel** keeps the existing values. Undo and redo can restore applied settings within the same editor session.
- Double-click **Target Structure** to choose the shared structure. Double-click **Successful project designs** to choose eligible designs.
- Connected structures and sequences appear in engine forms. In a compatible design step, choose target chains and optional hotspots or coldspots in MolView. Each design step saves its own selections. Saved pipelines can still open and run their older **Interface Constraints** blocks.
- Scroll to zoom, drag the background to pan, or press **F** to fit.
- Press **Ctrl+F** on the canvas to find a step by name, tool, identifier or missing input. Press **Enter** to locate the first match. **Escape** clears the search and a second press closes it.
- Shift-select several blocks. **Ctrl+D** duplicates them. **Ctrl+C** and **Ctrl+V** copy and paste a selection with its internal connections. Repeated pastes move to free space. **Delete** removes selected blocks or wires.
- **Ctrl+Z** undoes an edit. **Ctrl+Shift+Z** redoes it.
- Open **More** to arrange steps, fit the graph, show the map, enter fullscreen or find shortcuts.

The library distinguishes a design engine (generation only) from a complete design pipeline.
Sequence design, prediction, filtering, and collection are explicit downstream steps.
Connections are checked for compatible inputs, structure formats, and cycles.
Not every studio engine has a canvas adapter yet; the library lists the supported steps.

## Legacy RFD4-Proteina starter workflows

The following IDs retain their historical settings for compatibility. New task
recipes start without example-specific atom or motif selectors; supply constraints
for the actual input through task settings or the existing RFD4 node form.

The starter menu includes three RFD4-Proteina paths:

- **Protein binder → Boltz-2 → interface analysis** connects Target directly to RFD4, then passes its co-designed sequence and structure through Boltz-2, ipSAE, and Rosetta metrics.
- **Small-molecule pocket design → Boltz-2** starts from a protein–ligand mmCIF, runs RFD4's small-molecule binder task, then predicts the generated complex independently with Boltz-2. Its ligand restraints are prefilled for the tutorial's 5ENI/5QA example.
- **Enzyme motif scaffolding → Boltz-2** starts from the tutorial's 5ENI/5QA example. Its motif residues, partial atom anchors, ligand chlorine restraints, and hydrogen-bond roles are prefilled; edit them when using another structure.

RFD4 generates sequence and structure together, so these starters do not add ProteinMPNN. The task-specific `options_json` field is multiline. For atom-level ligand constraints, use options such as `ligand_atoms_to_hold`, `ligand_interactions`, `ligand_hbond_donors`, and `ligand_hbond_acceptors`; enzyme motif workflows use `motif_residues`, `motif_atoms`, and `active_site_atoms`. The standalone RFD4 form exposes these controls directly.

The [Python API tutorial](https://github.com/RosettaCommons/RFD4-Proteina/blob/main/docs/examples/python_api_tutorial.ipynb) demonstrates building an annotated CIF with pocket residues, fixed and tip atoms, ligand hydrogen-bond roles, and coordinate variants. Its enzyme starter uses those same example selections and expects the 5ENI/5QA complex; the small-molecule starter uses the ligand atom restraints from the tutorial. Change chain, residue, and atom names if you use another input. You can also pass your own annotated CIFs to the RFD4 node by setting **Input method** to **annotated_cif** and listing their paths in **Input structure files**. The [Hugging Face ZeroGPU Space](https://huggingface.co/spaces/nvidia/rfd4-proteina-zerogpu) uses AtomWorks Studio to edit annotated CIF conditions before calling the native sampler; these starters borrow its edit-to-generate pattern and add Studio's own downstream prediction and analysis.

## Drafts, versions, and results

Saved pipelines are editable setups that autosave within the selected project.
A **saved version** is a snapshot of one setup. A **run** is an execution with
its own snapshot and results.

Pan and zoom stay local until the next edit or explicit save. Use **Ctrl+S**
or **More → Save** to keep the current framing. If autosave reports an error, keep
the tab open. Download the unsaved graph as a backup and retry **Save** when
the service is available. The editor checks the last saved revision on retry.

Use **Actions → Move to Trash** to remove a setup from the library. **Trash**
restores the same pipeline and its saved versions. Previous runs remain available.
Choose **Save as template** to keep a reusable snapshot in the selected project.
**Create from template** opens a separate editable pipeline. Existing built-in
templates remain available under **Templates**.

MCP offers `trash_saved_pipeline`, `save_pipeline_template`,
`list_saved_pipeline_templates` and `use_saved_pipeline_template`.
To find trashed pipelines, use `list_saved_pipelines` with `include_trashed=true`.
Archiving remains available under **More → Versions** and via `archive_pipeline_draft`.

Choose **Settings** to adjust batching and resources. Each supported step
shows its effective batch size. Evaluation steps indicate when they inherit a
parent’s batch size.

### Review a pipeline before running it

Choose **Run** on the canvas to open **Review pipeline**. The first view compares
the main steps by input, batch size and expected work. Switch on **All steps**
to inspect sources, routing, screening rounds and Results.

- Expand a step to trace its connections, page through selected records and
  review its settings and resource requests. Use the edit buttons to change
  the step or its batching before submission.
- **Native** means the tool manages its own input collection. **Inherited**
  identifies a scheduler batch size taken from an upstream step. An **≈** marks
  a conditional estimate. Expand the row to read its assumptions. Prediction
  sample counts describe requested outputs. A single job can produce many samples.
- **Workstations** shows availability for your account. The scheduler checks
  capacity and assigns resources when jobs start. A successful input check
  does not reserve a device.
- **Reuse unchanged completed steps** estimates possible reuse from the 20 most
  recent local pipeline runs in this project. A match needs the same upstream
  inputs and settings and a cache entry for this account. The assigned workstation
  verifies file contents and software before reuse. Layout and label changes
  do not affect matching. Clear the checkbox to request fresh work while keeping
  explicitly selected saved results. Large-library screens start a new campaign.

Use **Show connections** or **Configure** to fix problems. **Check readiness**
validates without queuing. On distributed runs the assigned workstation checks
saved files and runtime before starting. **Run pipeline** checks the current
configuration if needed, freezes a separate snapshot and queues the coordinator
and child jobs through the existing scheduler.

Only successful design jobs with explicit filter-passing designs are offered as existing
design inputs. No surviving candidates skips downstream computation. A failed step blocks
its descendants while independent branches can finish. Canceling a pipeline also cancels
its active owned child jobs. Previous runs remain available in the results section.

The Results block collects candidate structures and metrics for the studio results UI;
it does not run a separate new RMSD calculation by itself.

Selections of compounds, designs, sequences and candidates remain collections at
every connected calculation step. Cofolding Inputs can reference a Database
compound snapshot or a FASTA sequence collection; all selected records are passed
to the engine's native batch runner in one job. See [automatic collection execution](automatic-collections.md).

### Monitor a submitted run

Choose **More → Runs** on the canvas or open **Runs** in the pipeline library.
Choose a submission by its job code. Child pipelines are grouped under their
parent. For a run on another workstation, use **Open results** in **Run history**.

The local monitor shows the submitted graph. While work is active, it reads
progress every five seconds. A progress bar counts processed inputs when the
step reports a total. A step can return several outputs per input. Select a step
to see its inputs, outputs, errors, worker assignments and individual batches.
Use **Inspect first issue** to jump to a problem. Skipped and blocked steps show
a reason when the controller recorded one or the upstream connection explains it.

Choose **Open results** to inspect saved outputs. **View collected outputs**
opens a preview with a CSV download. Use **Compare branches** to show outputs
from one or several recorded steps. The counts and download refer to the
preview. Clear all filters to show every preview row.
**Back to pipeline runs** returns to the
selected submission. **Open saved pipeline** opens the current saved draft in a
separate tab. The draft can differ from the submitted graph.

### Recover failed work

On an eligible failed local run, the owner can choose **Review recovery** from
the monitor or Results. Check the list of failed steps or batches and the count
of steps to keep. **Resume from failed step** or **Retry failed batches** uses
the original settings and the same run. Successful steps and batches stay in
place, even when reuse across separate submissions is off. Blocked steps can
continue once their inputs are ready.

Recovery checks the saved request, previous workers and recorded files before
queuing. It requires the original workstation to accept work. Shared campaigns,
screening loops, grouped runs, remote jobs and uncertain or partial outcomes
require separate review. Start a new run to change settings or inputs.

## Binder and IDR outcomes

Open a completed design or pipeline in **My Results** and expand **Binder design
outcomes**. **Native filter** reads the generator receipt. **Final acceptance**
reads the recorded validation or campaign policy. **Database** checks the
candidate's run lineage, project and stored structure digest. A missing decision
or a different saved representation is shown explicitly. Select a row to see
its recorded decision details and open a matching BinderScope assessment.
The link requires the saved representation, input digest and chain roles to agree.
A saved refold with matching lineage is the default design model in Data Browser.
When its BinderScope assessment is available, Results opens it first as
**Refolded model**. Other matching assessments can be opened on their own models.
A remote job shows this information after loading full Results from its workstation.
BindCraft2's ranked refolded complex is named in the viewer. Historical records
use this label when the producing result identifies the same saved structure,
candidate, run, and checksum as the ranked output.

The local MCP `result_presentation` tool returns the same per-candidate
`binder_outcome` evidence, including the preferred assessment's observation ID.
Follow `next_offset` until it is null. MCP retries with a smaller page when a
response exceeds its size limit.

## Follow-up analysis from My Results

- Choose a saved **Docked pose** and open **Analyze this pose**. The review
  page checks the score row, retained coordinates, receptor, and consumed
  ligand record before offering PLIP, PandaMap, or PoseBusters.
- Choose a completed **Production result** and open **Analyze trajectory**.
  The MD Analysis form opens on that segment and shows the matching
  trajectory and topology. Remote inputs stay on their owning workstation.
- Open **Analyze selected structure** next to a prediction or cofolding
  model, or select a binder in **Binder design outcomes**. The binder
  model picker prefers a verified saved refold. The inspector checks
  compatible analyses and reports when the selected model lacks PAE.

The review page opens before submission. After queueing a pose or MD analysis,
use **Open analysis Results**. A retry from the same review session uses the
original request key.

## Verification

Run \`python scripts/check_pipeline_usability.py\` from the checkout with the
Studio Python environment and npm available. It runs the interaction tests
in a temporary workspace and checks the canvas controls. Simulated jobs
cover failure recovery. The checks do not submit GPU work.

### Repeatable browser walkthrough

Use an isolated preview, a disposable draft and recorded demo runs. Keep the
original demo intact. Start each task on the canvas unless specified.

| Task | What to check |
| --- | --- |
| Open an existing design route | The target appears in MolView. The design, sequence and evaluation steps retain their own settings. |
| Inspect two connected docking branches | Follow each input back to its source. Distinguish shared selections from independent libraries. |
| Inspect a prediction branch | Check the selected structure, the sequence source and which compounds it receives. |
| Review independent batches | The mixed fixture shows 10,000 and 50. The evaluation inherits 50. Native batching is identified separately. |
| Reopen a step with prior results | Check the matching run, step, output port and structure preview. A changed input must invalidate the match. |
| Try an incompatible wire | Check the reason, then use a compatible input and verify the issue clears. |
| Save and reopen a draft | Edit a name, reopen it and confirm the wires, selections and previously saved version survive. |
| Inspect a failed test run | The recovery review distinguishes completed work from the work to retry. Use the simulated retry test for submission. |
| Compare parallel outputs | Open collected outputs, select two branches, clear them and verify that the preview and CSV agree. |
| Start in Compact | Without referring to instructions, choose a dataset, preview a member and reach Run setup. Explain the planned inputs and output counts before submitting. |

For a usability session record time to completion, clicks, scrolls, wrong
turns, requests for help and the participant’s description of what would
run. Record the view and starting screen so comparisons are meaningful.
A passing automated check cannot establish that a first-time user understands
the workflow.

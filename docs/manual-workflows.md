# Manual workflows in Molecular Design Studio

Choose **Datasets** to work on reusable inputs, **Pipelines** to build a draft,
**My results** to investigate an execution, and **Data browser** to compare
measurements saved in the database. A dataset can have several project
references. Those references leave ownership and access unchanged.

## Browse datasets

Open **Datasets → Library** to search imports, project inputs and saved
selections together. **From results** focuses on saved outputs. Search by
dataset name, owner, tag, project, molecule name, PDB ID, compound ID,
sequence or SMILES. A dataset or project match shows all its members
within the current filters. A molecule match narrows the table to matching
rows. Choose **Show full dataset** to see the rest.

Choose **All**, **Personal**, **Project** or **Lab** to browse by visibility.
The counts include only datasets you can access, before search and project
filters. **Owned by me** narrows these counts to your datasets, including
ones you shared. For example, choose **Project** and switch on **Owned by me**
to find your own shared libraries. Folder labels show access and owner.
The same visibility controls appear when choosing inputs in tools and
pipelines. Previously checked members remain selected across picker views.

Use **Filters** to combine **Molecule type**, **Origin** and **Structure files**.
For example, choose **Single proteins** and **Design** to find individual
designed proteins. Switch to **All complexes** to find designs saved with
their partners. Studio uses recorded components and origin information.
Older selections with no recorded method may appear under **Saved result**.

The project menu includes editable references, project shares and the
source projects of saved results you can access. **No project reference**
finds datasets without any of those associations. **Clear filters** keeps
the search text. Sort by name, most recently updated or most members.

**Compact** shows the main columns and keeps folder grouping under **Filters**.
**Full** adds sequences and SMILES to the table and puts grouping next to
the search field. The view is shared with Studio for your current tool preset.
On narrow screens the library folders sit above the table and preview.
Choose **Input type**, **Project references** or **PDB ID** to group folders.
A search or the **Without coordinates** filter temporarily leaves PDB grouping
so you can find members that have no structure file.

### Choose members across pages and searches

Use **Preview member** to inspect a molecule without checking it. Check rows
to collect members. When a molecule has several saved structures, choose the
version you want in its preview. You can search again, change filters or
move to another page in the same dataset. Studio keeps the checked members
and their chosen versions. The count above the table includes hidden rows.
**Select page** adds the visible page. **Clear** removes every check.

Choose **Use selection** to review all checked members, save them, open a
compatible tool or export. Check which structures to retain before downloading
a ZIP. Save your selection before changing datasets, switching between
Library and From results or opening a different PDB folder. A search that
opens a different dataset also starts a fresh selection.

### Organise datasets

- **Pin** keeps a dataset at the top for your account on this workstation.
  Library shows a **Pinned** folder under **Input type**. In **From results**,
  starred selections appear first. **Unpin** restores the usual ordering.
- Choose **Link projects** or the existing project name to edit references.
  A single dataset can appear under several projects without copying its
  members or changing access.
- In Library, open **Manage → Organise datasets** to edit the current dataset
  or find another. Choose **Edit name and tags**, **Edit project references**
  or **Add metadata column**. Expand **Remove members** only when needed.
  **Manage** also contains **New dataset** and **Column widths**.
- Open **Details** beside a library name for linked results. In **From results**,
  use **Edit name and tags** beside the project control and expand **Source
  results** to return to an available source collection.

### Share a dataset

In **Library** or **From results**, select a dataset and open **Sharing** beside
**Pin**. The button shows the current access level. Review the owner and
audience, choose who can use the dataset, then select **Save sharing**.

| Access | Who can use the dataset |
| --- | --- |
| **Personal** | The owner and administrators. New reusable datasets, including saved selections from Results, start here. |
| **Project** | The owner, administrators and current members of the selected projects. An owner can select several of their projects. |
| **Lab** | All active Studio accounts, including future students. Only an administrator can publish to the lab. |

For example, to reuse one prepared structure in two courses, the owner can
choose **Project** and select both course projects. The structure stays in
one dataset. Students can select it in tools and pipelines for their course.
**Link projects** helps organise the library and leaves access unchanged.

Sharing includes the dataset's saved structures, member annotations and
future additions. Readers can use, copy and export the data. Only the owner
and administrators can edit the original. Source jobs have their own access
rules. Sharing leaves original table uploads and rejected rows private.

To withdraw access, remove a project or choose **Personal** and save.
Leaving a project removes access through that project. Deleting a project
preserves the independent dataset and its other shares. Changes reach other
workstations when they synchronise. Existing copies, exports and captured
job inputs remain available to their holders.

If the owner and access appear as text, the current view is read-only or
the collection belongs to a fixed project. Change sharing on the source
workstation. To share part of a collection, save a separate selection first.

### Compare and approve protein preparations

In **Library**, select the structure and expand **Preparation versions**.
Choose **Compare with** and **Compare versions in Mol\*** to inspect related
coordinates side by side. For PDB pairs, select a change to inspect the site
in both views. **Save personal version** saves the selected structure and
its member annotations separately. Use it to start your own preparation
from a read-only dataset.

1. For a structure you own with a recorded preparation history, enter a
   **Version name** and choose **Submit for lab review**. The private snapshot
   includes one structure. Its name includes a short file checksum.
2. An administrator can find submissions under **Filters → Preparation
   review → Awaiting review**. Inspect the history and coordinates, add an
   optional note and choose **Approve for lab** or **Decline**. Approval
   publishes this fixed version, its annotations, history and review note.
   The original dataset keeps its own visibility.
3. Submit changes as another version. The submitter or an administrator can
   **Withdraw from lab** on the source workstation. Other users keep their
   existing copies and captured jobs. An older version stays available until
   it is withdrawn separately.

## Import data

Open **Datasets → Import** and choose a source.

- **Upload files** accepts one spreadsheet, SMILES file or sequence file,
  or several structure files together. For a workbook, choose a worksheet.
- **Paste data** accepts sequences, FASTA, SMILES and tables with headers.
  Check **Read as** when Studio suggests a format. If the text could be
  either SMILES or a sequence, choose the intended format. You can also
  open the drawing editor here.
- **From identifier** recognises PDB IDs and UniProt accessions. Check the
  provider before choosing **Fetch**. If the download fails, correct the
  identifier or retry without leaving the dialog.
- **From Results** opens the [saved output picker](#import-from-results).
  You can also start from **Datasets → From results → Import from Results**.

For the other three sources, use **Inspect data** to check the preview and any suggested column mappings.
For structures, inspect the model and choose which chains and ligands to keep.
**Review issues** shows what will be included. If some entries failed, go
**Back** to edit the input or replace files, or explicitly confirm which
entries will be skipped. **Choose destination** opens the last step. Name a
new dataset or add to a writable dataset for uploaded, pasted or fetched
data. Results always create a new selection. **Cancel** discards the draft.

If a molecule is already available, expand **Where these molecules appear**.
A molecule present in three datasets counts once in the library total.
The destination count shows how many members you would add there. Saving
reuses existing molecular identities while preserving dataset-specific
names and properties. A matching sequence can have different coordinates.
If an existing dataset contains every selected molecule, choose **Open
existing dataset without saving** to discard the import. This also discards
any new coordinates, properties and validation report.

## Inspect and prepare a structure

If another workstation holds the coordinates, Studio requests the selected
version when you open it. If that workstation is offline and no verified
copy is available here, you can still inspect the molecule details. Choose
**Retry loading structure** when the workstation reconnects. Your version
stays selected. Structure preparation becomes available once Studio can
open the file and you have permission to edit the dataset.

**Structure health** appears at import and when you open a saved structure.
Open **Findings and suggested actions** for author residue numbers, evidence
and the limits of each check. A readable file can still have incomplete
coordinates. A numbering jump by itself does not establish a missing sequence.

In **Prepare structure**, the Mol* ribbon and the sequence above it use the
same author sites. Orange marks the observed edges of a deposited gap.
The intervening residues have no 3D positions. Purple marks modified or
nonstandard amino acids. Pink marks incomplete backbone or zero occupancy.
Protein sticks are off. Other components such as bound ligands remain visible
unless removed.

- Click a letter or the ribbon, then choose **Set start** or **Set end**.
  Drag across letters to **Keep selected range** or **Trim selection**.
- Gray residues are excluded. Check the counts and author ranges, or choose
  **Compare before and after trimming**. A finding outside the retained
  range can disappear simply because of the cut. Reset the chain to undo the cut.
- **Keep separate residue ranges** replaces the slider for that chain.
  Author-number boundaries include all insertions at that number.
- **Alternative conformations** appears for positions with alternate atom
  labels. **Keep all** preserves the deposited alternatives when saving a trim.
  Some repair tools can select one implicitly. To control this, choose the
  highest mean occupancy or prefer a label such as B. If the label is absent,
  the highest occupancy wins, with ties broken alphabetically. **Choose
  individual sites** overrides this rule. Shared atoms remain in place.
  Preview, saved variant and job input use the same positions. Review the
  updated findings in case the chosen position lacks an atom.
- **Save prepared variant** records the subset and its history separately.
  Use **Structure version** to return to a linked source or variant. A
  change in composition can also create a separate entry in the same dataset.

Under **Repair findings**, use **Show** to locate a site on the sequence
and ribbon without choosing a repair. Clicking a residue in Mol* also
identifies its row. Check only the changes you want. Changing the trim
resets the checklist. The original stays in Datasets.

- **Missing atoms** uses PDBFixer to check the protein. Only missing heavy
  atoms at checked sites are added to the complex. OpenMM refinement of
  rebuilt positions is optional. **Select all sites** selects all incomplete
  residues in this group, including those with missing side-chain atoms.
  It leaves modification, gap and ligand choices alone.
- **Modified residues** lists the proposed replacement for each site.
  MODELLER changes the selected residues. Check the original modification
  records before accepting a change of identity.
- **Missing segments** highlights the observed edges. A numbering jump
  alone is insufficient evidence. Confirm both edges and the sequence.
  MN-Ligand requires resolution of modified sites before reconstructing
  internal gaps. New coordinates are predictions.
- **Bound ligands** optionally runs MN-Ligand’s HiQBind-style bond order
  and identity checks. Supply a reference SMILES or use the local CCD.
  Without either, Run requests the selected component code from RCSB
  when available. Generic ligands need a supplied reference. The original
  pose stays in the complex. Uncertain matches carry a warning and any
  candidate SDF is labelled for review.

Choose a project or **New project**, then **Run preparation** to submit one
job. Unresolved protein findings or failed geometry checks prevent receptor
publication. A complex marked **for review only** can be saved back to
Datasets for further work. PDBFixer cleans disconnected fragments separately
when a numbering gap also has separated flanks. Author chain IDs are restored
before the final geometry check.

**Run order** shows the selected operations. Trimming happens first. MODELLER
applies requested replacements and inserts confirmed gaps. PDBFixer then
checks missing atoms, followed by optional OpenMM refinement. **Ligands for
OpenMM** starts with the first bound ligand. Choose any combination of sites
or clear the field for protein-only refinement. The selected poses stay fixed
and the other ligands remain in the complex. If a selected pose cannot be
used, the job reports an error. The repair report records the sites used.
HiQBind ligand checks run separately after geometry validation.

**Manual edits** provides whole-protein cleaning, sequence substitutions,
terminal extension and loop modelling as separate operations.

### Compare a repair in Mol*

In **Job details → Results**, select the prepared complex, prepared protein
or review copy. The two ribbons show the exact job input after trimming and
the selected output. Choose **Inspect a change** or click a changed residue
in either sequence or ribbon. Both views focus on that region. A missing
segment has no coordinates on the input side, so its observed edges are
marked. **Show atoms at this site** adds sticks only for the selected region.
Added residues are modelled coordinates. The comparison uses author chain,
number and insertion code, and checks both files against the repair report.

After saving the output to Datasets, **Compare repair in Mol\*** reopens the
comparison while the original local job is accessible. Keep access to the
job and its input to retain this view.

## Review a compound import

1. Open **Datasets → Import**. Use **Upload files** for a table or **Paste
   data** for SMILES. For a list, enter one molecule per line, such as
   `CCO ethanol`. Two columns can also use tabs, commas or semicolons.
   Use a table with headers for additional properties.
2. Choose **Inspect data**. For a list, check **Line order** and
   **First entry is a header** against the preview. A name can come
   before or after the SMILES. Lines starting with `#` are comments.
   For a table, check **Column mapping** for the ID, display
   name and SMILES columns. Use a text column in the source spreadsheet if
   leading zeros carry meaning. Choose **Review issues**.
3. Compare **Source rows** with **Unique structures**, **Duplicates** and
   **Invalid or blank**. Use **Check numeric source columns** to spot missing
   values, unexpected ranges or text in a measurement column.
4. **Rows to correct** opens the first problem. Search for a name, ID, SMILES,
   issue or row such as `#4`. Compare the original with the proposed structure.
   Edit **Manual SMILES** and press Enter, or choose **Draw** and **Use drawing**.
   **Suggestion** appears only for a cleanup that passed validation. A PubChem
   search sends the entered name or CAS number to PubChem.
   Check the structure, formula and duplicate message before accepting. A
   successful RDKit check cannot establish which compound you meant.
   **Keep in report only** skips a row. **Undo** reverses the last decision.
   Use **Reviewed** or **Report only** to revisit earlier decisions. Select
   **All rows** to inspect other structures and **Duplicates** to see matches.
5. Download the validation report. It retains original IDs, replacement
   methods and excluded rows. **Download unique SMILES** exports a CSV with
   one canonical SMILES per unique structure, its name and compound ID. Use **Require a duplicate-free source file** to resolve duplicates
   in the original file first.
6. Confirm any exclusions and click **Choose destination**. Check the counts
   of new and already saved molecules. **Check corrections and exclusions**
   shows the original and accepted values and the outcome for each changed
   row. Then choose **Create dataset** or **Add to dataset**. If no rows are valid, you can still **Save validation report**.

To try the review without using research data, save this example as
`review.csv` and choose a new dataset.

```csv
id;name;SMILES;measurement
001;Initial;CCO;1.4
001;Other;CC;0
001__2;Duplicate;CCO;3.1
009;Check;bad;none
010;Missing;;2.3
```

Expect five source rows, two unique structures, one duplicate, one invalid
row and one blank SMILES. The repeated ID on row 2 becomes `001__3` because
row 3 already uses `001__2`. Row 3 repeats the structure on row 1. Its
measurement remains in the source history. The zero on row 2 is a value.

Search the saved dataset by name, identifier or molecular text. The member
list uses pages of up to 100. **Select page** affects only the displayed
members. Review the selection before changing membership.

### Revisit an earlier import

Choose **Show import history** on a dataset and select a batch. Search the
saved report by name, ID, SMILES, issue or a source row such as `#42`. Use **Show
rows** to focus on duplicates, invalid or blank rows, or reviewed replacements.
The table shows up to 100 matches per page. **Download full validation report**
includes every row in the selected batch, including rows outside the filter.

To finish a review later, choose **Correct excluded rows**. Studio verifies
the upload and reopens only the blank or invalid rows from that batch.
Check the destination before saving. The original dataset is preselected
when available. A new corrections batch preserves the original row numbers
and leaves the previous report unchanged.

Choose **Verify original upload** to compare the saved file with its original
SHA-256 checksum. A match enables **Download original upload**. If the file
has changed or is missing, the validation report remains available.

### Review a page before exporting it

Turn on **Review rules for this page**. The preview keeps the original name,
the edited name and the path taken through each rule. Change **Order** to
move a rule. Lower numbers run first. A rule can read the previous decision.
A loop that stalls or reaches its limit sends the row to review.

**Download review CSV** exports just the visible page. It includes rows marked
**Skip** so you can audit the decisions. The stored import stays unchanged.
**Save rules** keeps the instructions privately on this workstation. To reuse
them, select the name and choose **Load**. The same rules can clean up step
names under **Pipelines → Row cleanup**. Apply approved name changes to a
copy after checking the preview.

## Make a draft and check the inputs

1. Open **Pipelines**, choose a project and select **New pipeline**. Start
   with an empty canvas or choose a template. A saved pipeline can also be
   found by step name or tool identifier.
2. Add **Compound set** and **Results & comparison** for a simple input
   check. Select the results step and open **Connections**. Choose the
   compound output from the input menu. The missing connection should clear.
3. Double-click **Compound set**, choose the imported dataset and select
   **Apply to pipeline**. This saves a snapshot of the dataset for the draft.
4. Save, reopen the draft and select **Run setup → Check readiness**.
   Readiness checks inputs. **Submit run** is a separate action.

Some choices in **Capabilities** need an intermediate result. **Add to a
copy** offers compatible saved drafts and connections. Select distinct outputs
where two inputs are required. The original draft remains unchanged. If no
draft qualifies, the picker explains which connection is missing.

See [Visual pipelines](visual-pipelines.md) for connections, keyboard shortcuts,
autosave recovery and versions.

### Start or resume a small-molecule screen

Open **Pipelines → Templates → Small molecules**. Each **Open canvas**
button creates an editable draft with the connections already in place.
Double-click a node to edit it. Only **Run** submits jobs.

| Main workflow | Where it starts and stops |
|---|---|
| Library preparation and screening | Compound files through fingerprints and centroids to a Uni-Dock Pro Hybrid screen |
| Hit selection and interaction analysis | Saved docking scores through pose assessment to three lists for review |
| Multi-target and multi-engine comparison | A shared compound set through parallel engine branches to a comparison by compound |
| Compound selection for MD | Saved measurements through a ranking filter to a shortlist, without starting MD |
| Complete library-to-MD workflow | Compound files through screening and comparison to OpenMM and trajectory analysis |

In the complete workflow, set the screening receptor, retained-pose budget
and score cutoff. Choose the reference and comparison structures and their
ligands in the redocking branches. The default runs two engines per target.
The first target requires engine agreement. The second reports usable poses.
Edit each collection to change its criterion.

The **Select MD pose** filter requires a PoseBusters pass
and ranks by agreeing engines on the reference target. Keep the limit at one.
The full comparison remains available in Results. If the MD filter selects
nothing, the preparation, simulation and analysis steps are skipped. A missing
or changed file stops that branch. The workflow verifies the selected complex
and matching ligand together, then sends the prepared complex and bound
ligand to OpenMM. Review production duration and replica settings before Run.
The connected analysis uses the recorded production trajectory and topology.

Use **Start at a stage** to find individual steps, or choose **All workflows**
for additional templates. Available templates depend on the tool preset.

| Stages | What to do |
|---|---|
| 1–3 | Prepare a library, choose centroids and screen the compounds. |
| 4–6 | Review scores, assess the selected poses and filter the recorded interactions. |
| 7–9 | Screen an additional target, redock hits or compare saved engine poses. |
| 10 | Rank the shortlist and inspect individual poses in My Results. |
| 11–13 | Choose a complex, prepare it, run a simulation and review the trajectory. |

For a saved step, open **Choose saved step** in setup. Select a completed
pipeline and an output in the current project on the workstation holding
the results. The score distribution and measurement previews sample the
input. The saved source stays unchanged when you run a new filter. Earlier
runs without retained geometry cannot supply a pose comparison.

To keep exactly the compounds selected at a previous step, choose
**Screen a saved shortlist** in stage 7, **Redock a saved shortlist** in
stage 8 or **Saved shortlist** under **Start from** in stage 9. Choose the
filter that made the selection, even if it was in the middle of a pipeline.
Only compounds with a passing decision and recorded chemistry continue.
Choose **Saved measurements** instead if you want to change the filter.

**Compare several targets** under stage 9

1. Expand **Configure target comparison**. Choose an input and 2–10 targets.
   **Compound library** includes preparation, a Hybrid screen, assessment
   and filtering. **Selected compounds** starts at redocking. **Saved engine
   poses** skips the engine jobs. Choose a separate collection for each target.
2. Name each target and choose engines when running new jobs. The reference
   target supplies the representative pose. Choose **Report poses** for
   observation, **Engine agreement** to check agreement within that receptor,
   or **Pass PoseBusters** to check the representative pose.
3. For a contact criterion, use the same site across engines on that target.
   **Require** needs a positive observation. **Avoid** needs a measured
   absence across all engines. An unknown outcome goes to review.
4. Choose **Open comparison canvas**. Check the wired inputs, settings and individual
   batches. Change a criterion on its pose collection or edit the agreement
   threshold on **Compare targets by compound**. The final filter can use
   individual target measurements. Target numbers identify columns in the
   exported assessment table. Review the shortlist before starting MD.

**Other starting points**

| What you have | Template | What you get |
|---|---|---|
| Compound files | **Prepare and screen a library** | Fingerprints, centroids and a Uni-Dock Pro Hybrid screen |
| A registered library and centroids | **Large-library screen** | A screen without repeating preparation |
| Saved scores and a diversity target | **Select diverse docking hits** | Ranked representatives, other compounds and rows that need review |
| Saved scores and two receptors | **From docking results to a receptor pair shortlist** | Primary and counter screening, four engines per receptor and a shortlist for review |
| Saved docking runs | **Counter-screen saved docking hits** | Compounds that pass primary contact and geometry checks and lack a measured counter-site H-bond |
| Selected compounds and one receptor | **Redock with four engines** | Uni-Dock Pro Hybrid, RosettaLigand, AlphaFold 3 and Mol-1 results side by side |
| Selected compounds and two receptors | **Compare two receptors for MD** | Separate lists of shortlisted, rejected and unresolved compounds |
| Compound files and a defined two-receptor study | **Library to MD shortlist** | All stages connected, ending at the same three lists |

If you still need to decide on a score cutoff, start with **Prepare and
screen a library**. Inspect the score distribution in **My Results** before
using **Counter-screen saved docking hits**. To assess saved poses without a
second receptor, use **Docked poses to MD shortlist**.

**Compare poses with a reference ligand**

Choose **Small molecules → Start at a stage**. Both templates use the same
reference input and comparison step. Choose the starting point that matches
the decision you want to make.

- **Filter interactions → Compare hits with a reference ligand** ends with
  representative selection. It ranks eligible poses by interaction similarity
  and breaks ties by lower Rosetta interface energy. Tanimoto starts at 0.60
  with one representative per cluster and up to 25 clusters. Adjust both
  limits before Run. Other qualifying compounds, failed checks and missing
  evidence have separate Results outputs.
- **Compare target and engine results → Reference interactions to a receptor
  pair shortlist** sends every qualifying compound to the counter-screen
  by default. Change the ranking or set a limit in the filter if needed.
  The subsequent redocking and cofolding steps use their own receptor inputs.

1. Open **Choose reference interactions**. Select a saved **Native Ligand
   Interactions** analysis and one completed pose. For a Dataset analysis,
   link its Dataset to the project. Review the contacts and hydrogen bonds,
   then save the step. The pipeline checks the selected report again at Run.
   You can connect this input to several comparisons.
2. Select the docking run and score cutoff. Set the required site in
   **Interaction tools and contact rules**. A contact rule can require a
   bond that the reference ligand itself does not make.
3. **Compare each pose to the reference** measures all assessed poses before
   any chemical diversity selection. Contact coverage is the fraction of
   reference contact residues touched. Interaction similarity is the number
   of shared typed interactions divided by the number in either pose.
   Each distinct combination of residue, backbone or side chain, and
   interaction type counts once. Hydrogen-bond recovery uses reference
   hydrogen bonds as its denominator and stays blank when there are none.
   Pharmit feature matching is a separate optional measurement.
4. Set thresholds in **Require H-bond and valid geometry**. The starters
   require a direct hydrogen bond at a selected site, zero failed PoseBusters
   checks and a measured similarity for ranking. They impose no minimum
   similarity. Fractions use the range 0 to 1. The comparison step saves
   `reference_interactions.csv` with the original measurements and missing
   interactions for each pose.

Comparisons need a shared author numbering map or the same verified receptor
and residue numbering. New native assessments carry their contact profile
with the results. For older saved measurements Studio can recover verified
reports on the local workstation. A missing or incompatible profile leaves
the score blank for review.

**Reuse a receptor pair workflow**

In **Small molecules**, choose **Start at a stage → Compare target and engine
results → From docking results to a receptor pair shortlist**. Edit and save
the connected steps on the canvas. You can change the library, receptors,
sites and engines for each study.

- Open **Set score cutoff and primary contacts** and select a saved run.
  Classic uses the Vina cutoff. The optional presets are **Classic · Vina
  ≤ −10.463** and **Hybrid ≤ −14.154**. Choose a cutoff appropriate to your
  study. The distribution counts the full score table. Run setup estimates
  how many poses have a recorded reference and how many batches that could
  mean. The actual count depends on available files.
- Set the Uni-Dock Pro mode separately in the counter-screen and redocking
  steps. Selecting a saved score cutoff leaves those choices unchanged.
- For optional diversity selection, insert **Tanimoto diversity** between
  **Require H-bond and valid geometry** and **Collect primary hits**. Connect
  **Representatives** to the latter. To start from scores alone, use
  **Select hits by score → Select diverse docking hits**. The first matching
  cluster wins, so check the ranking field and direction.
- In **Compare poses by compound**, choose the contact required for each
  reference vote. This starter uses angle-supported side-chain H-bonds.
  The reported option also accepts distance-only H-bonds. Choose **No
  contact required** for geometry agreement alone. Each engine must pass
  PoseBusters and match the input chemistry. Every pair of agreeing poses
  must be within the RMSD limit in one receptor frame.
- In **Check agreement, geometry and contacts**, the counter rule requires
  a measured absence of H-bonds across the counter engines. Missing evidence
  cannot establish absence. To exclude proximity as well, add the counter
  proximity measurement with a maximum of zero. Review the three outputs
  before using any poses for MD.

For **Library to MD shortlist**, check each stage before submitting.

1. Select the compound files, library name and output folders. Set the
   screening receptor, reference ligand, docking box and available computers.
   The initial sample and retained-pose budget are separate. The starter
   keeps up to 1,000 winning poses, one per unique compound. Increase this
   before launching if you need a larger pool for contact checks. The screen
   uses batches of 10,000 and stops on convergence or after ten rounds.
2. Open **Set score cutoff and primary contacts**. Enter the cutoff and add a
   site under **Interaction tools and contact rules**. The first filter asks
   for a direct H-bond at a chosen site and zero failed PoseBusters checks.
   Review the filter if your study uses a different interaction.
3. Configure the counter-receptor, its reference ligand, residue map and site.
   The counter-screen requires a PoseBusters pass and measured zero H-bonds
   at that site. Missing measurements cannot pass. Both assessment stages
   use batches of 500.
4. Choose the matching primary receptor and ligand for redocking. The
   counter-receptor and ligand are already connected. Set the docking box,
   residue numbering file, Pharmit query and contact for each engine in
   the corresponding receptor frame. Review the AlphaFold 3 terms in its
   steps. Redocking starts at 50 compounds per batch. Adjust individual
   steps under **Pipeline settings**.
5. Review the final filter. The default asks for two engines to agree within
   2 Å on the primary pose, a primary side-chain H-bond, passing geometry and
   no measured counter-site H-bond. Inspect **Review missing evidence**
   separately. **Library to MD shortlist** stops here for review. Choose
   **Complete library-to-MD workflow** to include simulation and analysis.
   Both workflows leave Data Browser publication off by default.

## Route recorded outcomes to reports

1. Open a pipeline in a project. Choose **Decisions** in the editor toolbar.
   The first time, you see a starter branch. Choose **All steps** or a single
   step under **Step outcomes**.
2. In **If / Else**, choose **Needs review**. A failed step or a failed
   worker batch follows **Then**. Other steps follow **Else**. Name the two
   reports so the labels make sense to your class.
3. To split either branch again, choose **+ If / Else** or **+ While** inside
   its report. You can also drag a node from the toolbar, double-click a wire
   to remove it and drag between sockets to reconnect it.
4. **Preview** shows which path each step took. It uses example statuses
   when a matching execution is unavailable. **Save decisions** keeps the
   reporting graph under your account on this workstation.
5. In **My results**, open a run of that pipeline. Expand **Decision reports**
   under **Steps**. Choose a report or all branches and download the
   CSV. The report uses the complete recorded run before any screen filters.
   Changing the saved decisions also changes how earlier runs are displayed.

**While** reads the incoming steps in order. With **Completed or cached** and
a limit of two, a sequence of completed, pending and completed steps sends
the first step to **Matched** and the last two to **Remaining**. The pending
step ends the loop. Each incoming row reaches one report. No job is submitted
or repeated. Decisions stay separate from the pipeline’s saved versions and
are specific to its ID. A new copy starts with its own reporting setup.

## Investigate a run

Start in **My results → Overview**. Search by name or run ID, or select a
project and **Result type**. Use **Filters** for a specific tool, job status,
workstation or sort order. Select **Needs attention** to find failed, lost
or partially completed runs. **All** clears the quick status choice.
**Clear filters** also clears your search, project and result type.

Open a row to inspect the run. Highlights show up to two recorded measurements
or a progress summary. A completed run can include failed items. Check its
details before interpreting the results. **Last known** identifies cached
information when a workstation could not be reached.

On shared workstations, a match in a child job includes its whole run. The
status buttons count runs and use the overall status. **Steps** opens linked
pipeline jobs, while **Jobs** opens a collection. Returning to the overview
keeps your filters and page. For large lists you can enter a page number.

Choose **Calendar** to browse submission dates or **Table** to export or
manage the matching runs. A selection can span several pages, so review
the listed job references before confirming a bulk action.

On shared workstations, open **History** to see removed jobs or check when
the list was last refreshed. When a workstation reports missing job folders,
**Job records** separates
historical entries from **Current** runs. The counts are individual jobs before
filters. Search by original run ID or narrow the list by workstation or project.
The original execution status stays visible.

- **Migrated** means the owning workstation verified a copy in Studio’s workdir.
  **Open replacement** opens the current job containing the replicate if it is
  online and you have access. Retained prerequisites have no separate job.
- **Retired** means an administrator confirmed intentional retirement.
- **Test** covers verified temporary runs and jobs an administrator marked as tests.
- **Unavailable** means the original folder was missing at the last storage
  check and the reason is unknown. A temporarily offline computer alone does
  not move its jobs here.
- **Unconfirmed** covers queued, paused or running records last updated at
  least 24 hours before the owning computer reported an empty scheduler.
  The scheduler report must be recent when the list is fetched. Refresh to
  check again. An idle report cannot establish the final outcome. Use **Open
  record** if the folder is available and check with the owner before retrying.
  Hidden records stay under **Show removed jobs**.

For an unavailable job, administrators can use **Change label** to mark it
retired or test. **Clear label** reverses the choice. Other workstations get
these changes on their next successful sync, including after reconnecting.
Reopen **My results** or use **Refresh** to see changes. Only people with
access to the job see its label. Files, job status and project access stay
unchanged. A returning folder for a finished job appears under **Current** on the next refresh.

Administrators can open **Settings → Overview → Check queues** to distinguish
waiting work, paused campaigns and running jobs by application. A missing
workstation report leaves the totals incomplete. **Storage & synchronisation
→ Catalog** shows saved statuses separately. Expand **Local records without
a final status** to check how many also appear in shared history. **No match**
means the shared catalog lacks the same workstation and run reference.
**Unchecked** means Studio could not compare them. The overview reuses workstation
checks for up to 15 seconds in the same session. **Refresh** requests new
reports. Low space means at most 5% free or less than 20 GiB available.
Locations can share a disk. Verify a separate backup before removing any files.

### Inside a run

Start with the status, project and headline measurements. Expand **What to
review** for guidance where available. Open **All measurements and run info**
or **Run info** for the run ID, times and other reported values.

| What you want to do | Where to go |
| --- | --- |
| Review the outputs | **Results** opens the available viewer, plots or tables. If a pipeline saved outputs on individual steps, select a name under **Step results**. |
| Trace a pipeline | **Steps** shows the recorded graph execution, batches and links to tool results. Return from a linked job to continue reviewing that step. |
| Find or download data | **Files** lists indexed files. Larger lists support filename search and file type filters. Local runs also offer a ZIP and a run record when available. |
| Investigate a problem | Expand **Technical details** for the error. **Logs** shows the last 200 KB of the chosen log. Find the full log in **Files**. |
| Check how a run was configured | **Run details** shows recorded inputs and settings, with separate sections for metrics and citations. |
| Compare, collect or continue | Open **Use results** to see actions available for this run. Review any selection before saving it in the Data Browser. |

For a job on another workstation, **Load full results from workstation**
requests its saved report. Select a file and choose **Prepare file for viewing
or download** to request that file. When the workstation is offline you can
still read the last reported measurements. Refresh after it reconnects to
regain access to the full report and files.

In **Steps**, **Inspect first issue** opens the first step with
a recorded problem, including a failed worker batch. For five or more steps,
use **Find a step** or **Step status**. Download the steps CSV to keep a record
of the listing. A preview CSV contains only the preview rows.

For a local run with a **Compound set** step, select **View saved inputs**.
If the run has several input sets, select the input step you want. The table
shows the first 100 rows from the copy saved with that run. **Download all
input rows (CSV)** includes every row in the set. The app verifies the file
checksum before displaying the data. A run that only passes inputs to
**Results & comparison** can finish with zero generated results.

The preview supports files up to 8 MiB and tables up to 500 columns and
500,000 cells. Larger inputs are available as JSON under **Files**. The app
leaves missing or changed snapshots unavailable instead of substituting a
newer database selection.

For a failed local run, **Logs** prioritizes nonempty error logs.
An interrupted process can
leave some rows behind. Check the run status before using those rows.

### Compare saved records in 3D

When a run has several poses, models or designs, choose a record by name,
select a row, or click a point. The table highlights the selection and the
plot marks it in orange. The viewer follows the selected record when an
accessible structure is linked. A missing measurement leaves an empty cell.
The record stays in the table even when it has no point on the plot.

- Use **Both** for the table and plot together. Choose **Plot** to compare
  two measurements with **Horizontal axis**. **Focus** hides the comparison
  so the viewer has more room. Go to **Files** or **Run details** and return
  to **Results** to continue reviewing your selection.
- Lists over 100 records support search and pages. The plot covers the
  current page. For docking, a row identifies a saved pose. One compound
  may have several poses. Energy units remain specific to each method.
- In a prediction batch, choose **All inputs** or narrow to one input.
  Model numbers can repeat across inputs. The selected input and model
  appear beside the structure. Use **Batch summary** for the per-input
  export and **Download metrics CSV** for the selected input.
- In **Trajectory analysis**, select a time-series point or a frame row
  to open the corresponding saved frame and contact map. Analyzed frame
  numbers start at 1. The original trajectory index starts at 0 and may
  skip frames when the analysis used a stride or time window. The link
  requires a matching frame archive and time series. The inline table
  covers up to 20,000 recorded rows.

### Evaluate a result and keep a private selection

Open **My results → Results** for a run and turn on **Evaluate** beside its
records. A pose, model, cluster member or frame counts as one record.
Select **All inputs** or **All designs** first if you want to review the
whole batch. The current input, scope and ranked range determine which
records can be compared.

1. Choose **Add filter** and a measurement or property. For an interval,
   add the same measurement twice and use **All**. Choose **Any** to keep
   a record matching either condition. Each row reports its own matches
   and missing values. Ordinary comparisons skip missing measurements.
   Use **is missing** or **is present** to inspect them explicitly.
2. Open **Score distribution** to compare measured and matching values.
   The dashed lines show your thresholds. When extreme values would
   flatten the chart, a caption counts values outside the focused range.
   **Show full range** includes them on the plot. Filters always use all
   records in the stated scope. Search and paging only narrow the display.
3. Pick **Shortlist** or **Exclude** while inspecting a record. Turn on
   **Pick several** to check rows or drag a box around points. **Shortlist
   matches** adds matches across pages and respects explicit exclusions.
   **Unreviewed** shows matches you have yet to decide on. **Shortlist**
   and **Excluded** include your decisions outside the current filters.
   **Clear list** affects only the current draft.
4. Choose **Save evaluation** to name a snapshot and optionally add a note.
   Check whether you are saving all matches except exclusions or the entire
   shortlist. Both choices keep the filters and your decisions. Saving
   leaves native acceptance, pipeline selections and Data Browser membership
   unchanged. Unsaved changes last only for this session.
5. Under **Saved**, inspect the selection, download the selected rows or
   **Edit a copy**. This replaces the draft and keeps the original version.
   With two versions, open **Compare** and pick **Both**, **Only A**,
   **Only B** or **Either**. The table, plot and linked viewer follow this
   choice. The CSV includes all pages in the chosen set.
6. Use **Filter presets** to save criteria separately and apply them to
   another compatible run. Only the conditions transfer. Check the meaning
   and units of the measurements before reusing a preset.

Evaluations and presets are private on the workstation serving this page.
To reopen an evaluation, return to the same run and record scope. Studio
checks the current source, order, labels and measurements before applying
saved positions. Changed or unavailable records can make a snapshot
unavailable.

Local external screening rankings support ranges of 20,000 rows. A peer
review covers only the returned ranking preview. Pipeline pose CSV review
and MD time-series review cover up to the first 20,000 rows. Check the
range before saving. For MD, switch between trajectory measurements to keep
reviewing the same frame set. Without a matching frame archive only the
measurements are available.

**Prepare CSV export** captures all matching local jobs in one database read.
Refresh and prepare again to include later changes. On a cluster, **Run
summary CSV** includes job references and workstation IDs. A matching job can
bring its whole group into the list. Counts describe the resulting runs.

## Continue with selected results

1. Open a completed result on any connected workstation. If you see a
   summary, choose **Load full results from workstation**. In a supported
   design, prediction or docking view, choose **Continue with…** on the
   current record. For a ranked screen, turn on **Evaluate** first.
   **Use results → Choose records** returns you to the selection. For
   several records, turn on **Evaluate** and open **Shortlist**,
   **Saved** or **Compare**. The action uses the entire selection across
   pages. Open **Review selected records** to check the source IDs and
   models, score rows or ranks.
2. Choose a destination. **Analysis** keeps individual candidates or poses
   in the source project. Choose a method and **Review analysis**. Check
   the selection before **Queue analysis**. The shortcut uses the method's
   standard settings. Methods requiring the whole run are omitted. Use
   **Back to Results** to change the selection.
3. For **Tool** or **Pipeline**, check the input counts and destination
   project. Name a private dataset and choose **Prepare inputs**. Switching
   between these destinations reuses the same dataset during the session.
   Find it later in **Datasets → From results**. The source measurements
   and private evaluation notes stay in Results.
4. In **Tool**, choose a compatible input and tool. For a tool that takes a
   single receptor, select its exact structure. Review the tool settings
   before submitting. In **Pipeline**, choose input types. Add steps with
   **+** and connect Results. If another canvas is open, you can add inputs
   to a copy with its connections intact. Save any changes to the original
   first.

Two models of one molecule give two files and one molecular input. For
designs, the sequence may describe the designed chains while the primary
structure includes the target. For repeated docking poses, new calculations
use distinct compounds and the saved receptor when available. Choose
**Pipeline → Saved poses** to keep the exact positions in the original project.
You can choose a first analysis to open a connected draft. This route uses a
Run results node and requires no dataset. Opening a tool or pipeline never
starts a job.

### Pick up a selection on another workstation

In **Continue with…**, choose **Save for later**, give the selection a name
and choose **Save selection**. On the other workstation, sign in with the
same account, open the same job and choose **Use results → Saved selections**.
Pick a name and choose **Open selection**. You can do this before loading the
full results. Check the records, then choose your next action.
**Use the whole source job** applies to all records.

The original workstation keeps the selection name and record fingerprints
privately. Evaluation notes, filter presets and unsaved review decisions stay
where you reviewed them. Saving the same records in the same order again
updates the name. **Forget…** removes the selection and leaves the original
job and any prepared datasets intact.

Both workstations must be updated and online. Studio checks your current
access and the original records before reuse. If a check fails, reconnect
and refresh My Results. If the records changed, make a fresh selection.
Only the job owner or an administrator with access can continue. **Prepare inputs**
creates a personal dataset on the workstation you are using.

Remote selections and ranked screens support up to 1,000 selected records
at a time. Larger rankings show ranges of up to 20,000 rows. Filters and
selections apply to the displayed range. A score alone cannot be analyzed as
a pose. Use the existing trajectory analysis controls for MD.

## Save selected results to the Data Browser

1. Open a completed result on its owning workstation. In a supported design,
   prediction or docking view, inspect a single record with **Evaluate** off.
   To collect several records, turn on **Evaluate** and open **Shortlist**,
   **Saved** or **Compare**. For ranked screens use the evaluation controls.
2. Choose **Save to Data Browser**. Check the source, record count, unique
   molecules and structures. Two models of one molecule keep separate
   measurements. Review the selected records and any linked analyses.
   A score without a retained pose has no 3D coordinates. Ranked screens
   accept up to 1,000 exact compound IDs per save.
3. Check who can see the collection. Project runs stay in their project.
   Private review notes and evaluation names stay private. For a saved
   evaluation or comparison you can include its criteria and date.
   Choose **Save selection**. Repeating the same selection reopens it.
   **Add analyses to saved collection** attaches newly available measurements.
4. To return later, open **Use results** and choose the saved selection.
   **Open in Data Browser** opens the collection. Under **Scores & analyses**
   open a retained native interaction report and choose **Inspect saved
   contacts** to see its diagram, Mol* view and contact pairs.
5. In **Saved selection details**, choose **Check saved files** to verify this
   workstation's copy, including the shared docking receptor. A pending copy
   may still be synchronizing. **Back to source result** opens the original
   job subject to your current access.

The original files stay in Results. The full screening ranking, training
data and MD or BioEmu trajectories stay outside these collections. The
existing specialist import controls remain available for other output types.

## Check workstation reports

Expand **Workstation resources** in the sidebar. A cached report shows the
last known state. Current totals exclude offline and disabled workstations,
offline schedulers and workstations with new jobs paused. An unreserved GPU
can still be unsuitable for a particular job.

Administrators can compare the scheduler state, last report time and Studio
revision in **Settings → Workstations**. The revision is a fingerprint of
Studio source files. A warning appears when the workstations in the pool
report different revisions. Jobs that require a specific revision may wait.

If a connection drops during a refresh, **My results** retains the last
complete workstation report and shows its synchronization time in UTC when
available. Current local records remain accessible. A warning indicates when
Studio cannot save the latest report for offline use.

## Import from Results

1. **Choose run**. Find a run or pipeline by name, ID, project, tool, target
   or workstation. Check the counts before opening it. If a completed job
   is missing, expand **Missing a run?** and open **My results**. The picker
   shows saved outputs available in Data browser. A completed calculation
   alone does not qualify a design for import.
2. **Choose outputs**. Use **Preview** to inspect a model, sequence or
   compound without adding it. Check the rows you want or choose **Add to
   selection**. Each model has its own row. Checks survive searches and
   page changes. **Selected only** still respects the search, so clear the
   search to see every checked row. Choosing a different run starts a new
   selection.
3. **Review selection**. Read the row for each unique molecule. Repeated
   molecules use the first selected name and metadata. To keep fewer
   models, go **Back** and uncheck them. To save only the molecules, clear
   **Include selected 3D structures**. An entry without coordinates can
   supply its sequence or chemical identity to compatible tools.
4. **Save dataset**. Enter a name or use the suggested one. Studio records
   the source projects of the selected outputs for search. Add another
   project reference if needed. The selection starts as **Personal**.
   **Create dataset** opens the new selection in **Datasets → From results**.
   Expand **Source results** to check the run ID and tools and open the
   accessible original collection in Data browser. Scores and analyses
   remain with the original results. A shared selection stays usable if the
   source project becomes unavailable to you.

## Reopen a result selection

Select the rows in **Data browser**, then choose **Data actions → Save
result selection**. Name the selection and choose **Save selection**.
Look for it under **Datasets → From results** or **Data browser →
Saved selections**. If the same molecule appears several times, Studio
keeps one membership with the first selected row’s name and metadata. For
the individual measurements, keep a separate results table export.

## Investigate saved measurements

Open **Data browser** and select a project, folder or experiment. Turn on
**Explore measurements across pages**. Choose a method and a measurement.
Check how many values are available before filtering. **Missing value** finds
gaps. **Within range** uses inclusive limits. Choose an order and inspect a
result's scores, parameters or history.

Use **Table columns & CSV export → Prepare CSV** to export matches across
pages. The [table guide](data-browser-tables.md) describes the two export
modes, chart limits and handling of missing measurements.

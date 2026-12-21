# My Results workflow inventory

## Check complete tool coverage

Run the following commands in the Studio environment. The first checks the complete menu and pipeline catalog. The second prints the detailed JSON inventory.

```sh
python -m mn_molecular_design_studio.result_coverage
python -m mn_molecular_design_studio.result_coverage --json
```

The inventory includes all tool modes regardless of the current user's menu preferences. A mode links its workflow, engine and saved producer to an output family. Multiple tiles can share a workflow. For example, the optimized prediction modes save different engine names.

| Inventory section | What to look up |
| --- | --- |
| `tiles` | Each tile mode, the processor name stored on its jobs, its matching pipeline operations, review guidance and reusable views |
| `workflows` | Output types, formats, supported actions, run and candidate measurements, shared views and specialist functions |
| `operations` | All canvas kinds, including hidden ones retained for saved runs. Inline operations have no separate child workflow |
| `decisions` | Private reporting nodes evaluated over recorded steps |
| `direct_producers` | Additional producer names including campaign controllers, accepted imports, benchmark scoring and legacy records |
| `views` | Component functions and their required evidence, including tables, plots, sequences, 3D views and evaluations |

View entries describe reusable components. Their prerequisites, authorization and local or peer reader determine what opens for an individual run. A workflow with several possible views may produce only a subset of the supporting files. The inventory never loads a result or changes a menu.

In My Results, expand **What to review** under the recorded measurements for guidance. In **Steps**, the Outputs column reports the actual units saved for each step. Select a step and use the help beside its heading for the corresponding review question. A recorded zero on a filter branch is different from a missing output. These summaries leave the underlying job counts and worker receipts intact.

See [Inside a run](manual-workflows.md#inside-a-run) for navigation, workstation reports and file downloads. The local and workstation views share the same section selector. Each run keeps its selection during the session. If a section becomes unavailable, the view returns to **Results**.

## Inspect registered workflows

Use the installed Studio environment from the repository root to list the registered workflows.

```sh
python -m mn_molecular_design_studio.result_profiles
```

The command prints JSON to standard output. It does not open a job, contact a workstation or run a tool. Each entry identifies the workflow, producer, task group and job type. It lists the family, possible outputs, file formats, evidence fields, actions, run measurements, candidate metric definitions and reusable viewer functions. A viewer may require a particular method, file, model or workstation. An empty viewer list means the general presentation is available.

## Reading a result

1. Start with an authorized catalog row. Use `result_profiles.for_job` to match the saved workflow ID or an unambiguous producer. For example, RFD4 design and RFD4 refolding share a tool name. Unknown producers retain the general file view.
2. Pass the row and optional inspection to `result_summary.summarize`. Local inspection and the agent's nested `results` response share this reader. The catalog view requires no downloads. Inspection can add details, and conflicting job identities are rejected.
3. Display reported measurements with their own units. Training compounds, verified poses, candidate records, validation decisions and simulation frames are distinct. An absent value stays absent. A saved zero is meaningful. A preparation may supply just a system archive.
4. Use `Summary.outputs` for recorded output kinds. `Summary.supports` checks evidence and availability against the presentation vocabulary. The authorized reader still has to resolve the actual files and check access, job status, selection and project. A profile alone can never enable a submission or an import.
5. Keep the existing specialized viewers. For docking, both readers preserve the original score row, compound, pose rank and units. A local file must be inside its run. A peer sends a relative reference to its authorized artifact reader. A legacy pose without an exact score row can be previewed only.

My Results reads existing jobs. Opening a result does not register it in the Data Browser, change dataset access, move trajectories or start an analysis.

## Collecting exact records

See [Save selected results to the Data Browser](manual-workflows.md#save-selected-results-to-the-data-browser).
Pass a `result_registration.Source` in the same order as the selector.
The save dialog reopens the authorized source at preview and confirmation.
The collection key includes the reviewed identities, measurements and file
digests. Molecular identity is separate from the record and coordinate keys.

- Keep score indices from the original docking CSV, including offsets for
  missing rows. Reuse the retained-pose validator for ranked screens.
- Discover only directly linked, completed analysis jobs in the same owner
  and project scope. Check the model, chains and coordinate evidence. Docking
  analysis requires the original score table, pose and receptor checksums.
  Unverified relationships stay out. Native contact bundles include the
  analyzed complex and pairs. Other supported analyses contribute measurements.
- The verification control reads existing local bytes without requesting
  peer downloads. It reports pending peer structures separately. It cannot
  certify the contents of other computers.
- Exercise `tests/test_result_registration.py` for repeated selections, stale
  sources, access boundaries, rollback, peer identity mapping and file checks.

## Adding a tool

- Assign its exact workflow ID to a family in `result_profiles.py`. Add a family if the outputs have different meanings. Include any specialist views in the inventory.
- Check the saved task group and producer, including engine variants. Declare direct producers that bypass the launcher. New dynamic job factories also need a coverage review.
- Map inline pipeline operations in `result_operations.py`. Add guidance and view prerequisites in `result_views.py`. Workflow-backed operations inherit the workflow review.
- Map new kinds and producer fields in `result_outputs.py`. Add run labels and units in `result_summary.METRICS`. Candidate definitions live in `output_vocabulary`.
- Test catalog, inspection and peer shapes with small anonymous examples. Include missing outputs and a meaningful zero. Keep original IDs, private data, large artifacts and credentials out of the repository.

```sh
python -m pytest -q tests/test_result_{profiles,summary,producers,operations,views,coverage}.py tests/test_docking_results.py tests/test_cluster_ui.py
```

## Regression checks on an isolated preview

See [Compare saved records in 3D](manual-workflows.md#compare-saved-records-in-3d).
For a new specialist view, keep the authorized source list intact and pass
matching display rows and labels to `specialist_results_ui.select_record`.
Use the returned source index for the existing viewer and downloads. Keep
separate rows for repeated names. Expose measured numeric fields with their
units and leave absent values empty.

Use a private, authenticated test root. Verify that home, database, Results, cluster and scheduler settings are isolated before loading samples. Compare saved counts against the detail header and the same inspection wrapped by `saved_job_results`. Check at least the following cases.

| Saved output | What to check |
| --- | --- |
| Docking and screening | Compounds and poses stay distinct. Check the initial selection and change it. Rosetta scores use REU. Training and docking counts stay separate. |
| Design, sequence and prediction | Distinguish candidates, sequences and completed tasks. Keep the selected model and its confidence data together. |
| Assessment and validation | Preserve explicit acceptance, rejection and unresolved counts. A missing collection cannot be paged. |
| MD, ensemble and preparation | Keep frames, samples, durations and a prepared system distinct. Do not copy trajectory files. |
| Pipeline and analysis | Keep steps, reports and child measurements separate. Offline sources retain catalog facts without remote actions. |

Remove private samples after the test and confirm the regular preview opens again.

## Selection handoff

The [continuation controls](manual-workflows.md#continue-with-selected-results)
use the same source rows and access checks as the Data Browser save dialog.
`result_registration.review` verifies the original records without collecting
them. `result_continuation` resolves native analysis IDs and workstation-specific
Run references. `result_input_dataset` creates a personal input dataset on
explicit request and checks the retained identities before reuse.
`dataset_handoff_ui` opens the same editable tools and pipeline inputs as
Datasets. A destination can accept fewer distinct molecules than there are
result records. The review shows both counts.

For remote results, `result_peer` sends ordered record fingerprints to the
workstation that stores the job. The agent checks the account, project,
job and record version. Analysis keeps the cluster job reference. A saved
pose pipeline keeps the original Run reference and workstation-specific
pose IDs. A ranked screen fetches a single projected range on demand.
Only **Prepare inputs** requests structure files for reuse in a dataset.
The existing temporary transfer channel verifies each file and the whole
transfer, with limits of 100 MiB per structure and 512 MiB in total.

`result_selections` stores private **Save for later** selections under
`result-selections` in the originating workstation's application directory.
The account, source job, workstation, owner and project determine which
selections are visible. Reopening resolves the exact source records again.
A selection carries neither evaluation notes nor file paths. The original
run stays in place. Saving to the Data Browser is a separate action.

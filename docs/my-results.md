# My Results workflow inventory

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

## Adding a tool

- Assign its exact workflow ID to a family in `result_profiles.py`. Add a family if the outputs have different meanings. Include any specialist views in the inventory.
- Map new kinds and producer fields in `result_outputs.py`. Add run labels and units in `result_summary.METRICS`. Candidate definitions live in `output_vocabulary`.
- Test catalog, inspection and peer shapes with small anonymous examples. Include missing outputs and a meaningful zero. Keep original IDs, private data, large artifacts and credentials out of the repository.

```sh
python -m pytest -q tests/test_result_profiles.py tests/test_result_summary.py tests/test_docking_results.py tests/test_cluster_ui.py
```

## Regression checks on an isolated preview

Use a private, authenticated test root. Verify that home, database, Results, cluster and scheduler settings are isolated before loading samples. Compare saved counts against the detail header and the same inspection wrapped by `saved_job_results`. Check at least the following cases.

| Saved output | What to check |
| --- | --- |
| Docking and screening | Compounds and poses stay distinct. Check the initial selection and change it. Rosetta scores use REU. Training and docking counts stay separate. |
| Design, sequence and prediction | Distinguish candidates, sequences and completed tasks. Keep the selected model and its confidence data together. |
| Assessment and validation | Preserve explicit acceptance, rejection and unresolved counts. A missing collection cannot be paged. |
| MD, ensemble and preparation | Keep frames, samples, durations and a prepared system distinct. Do not copy trajectory files. |
| Pipeline and analysis | Keep steps, reports and child measurements separate. Offline sources retain catalog facts without remote actions. |

Remove private samples after the test and confirm the regular preview opens again.

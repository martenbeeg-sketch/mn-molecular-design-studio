# MN-Ligand campaign recovery

Use this recovery for grouped docking and refolding jobs that have several successful
attempts or matching validation and interaction runs. Jobs with a merged OpenVS
retry manifest use the separate `scripts.recover_legacy_rosetta` recovery.

## Review on the owning workstation

Run the following command from the Studio repository in its Python environment.
Use the active database directory, the active runs directory, and the IDs of one
project and its owner. The default action reads the sources and prints a plan.

```sh
python -m scripts.recover_legacy_campaigns \
  --root "$database" --base "$runs" --project "$project" --admin-id "$owner"
```

- `poses` counts all checked RosettaLigand score and coordinate pairs. `add`
  counts new observations. `update` counts existing observations that gain provenance or reports.
- The four method counts are completed analysis attempts. `exact` and `related`
  count individual report rows. A single attempt can cover multiple compounds,
  replicates and models.
- `forms` counts docking observations with an attempt-specific input.
  Several observations can use one compound form.
- Only completed attempts enter the plan. The importer checks the prepared target
  ID and the actual receptor bytes against an independently saved receptor in the
  same local owner and project. It retains the historical artifact checksum and
  its match status separately. The compound ID and the attempt's input SMILES
  must identify one local ligand for each new RosettaLigand pose.

## Publish and verify

For an approved import, first create a consistent SQLite snapshot of the molecular
library outside the database directory. Add `--backup "$snapshot" --apply-digest "$digest"`
to the same command using the reviewed plan digest. A changed project, missing
backup, ambiguous match or conflicting partial recovery stops publication. The
importer verifies content-addressed files before committing the project in one
transaction. An interrupted attempt can leave unreferenced files. Retry with a
fresh plan after checking the cause.

Re-run the plan and confirm `add` and `update` are zero. On each workstation,
check a saved pose, its report and its analyzed coordinates after replication.
Only registered bundles from the originating workstation are eligible for
synchronization. Access is checked again on read.

In **Datasets**, open a compound and expand **Docking inputs for this dataset**
to see its forms and the original selection notes. In **Data Browser**, choose
the pose in the small-molecule view, then open **Compound form** and **Saved analyses**.
Different coordinate files for the same attempt, compound and replicate remain
available under **Related model**. Only byte-identical coordinates contribute
to the selected pose's saved checks. Salt or isotope variants never receive a
separate score solely because they share an ID or a parent.

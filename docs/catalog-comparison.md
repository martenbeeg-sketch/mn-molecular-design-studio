# Comparing workstation catalogs

Administrators can open **Settings → Tools & presets → Tool catalog → Compare workstation catalogs**.
Every workstation uses its own live UI registry and a dated snapshot of the other installations.
The reference column identifies the baseline. Clear **Differences only** to show the full list.

The comparison uses stable identities. Two entries with the same title can represent
different registrations. A short suffix distinguishes repeated titles. A difference
counts once per entry, including a changed name or a change to the set of linked nodes.
An old node replaced by two new nodes contributes three differences even though
the total node count grows by one.

The report covers the full registered catalog, before account and preset filters.
It cannot verify that jobs run. Opening the comparison leaves menus, accounts,
stored graphs, access settings and job routing unchanged.

## Snapshot format

The deployment inventory is stored in `catalog-comparison.json` in the Studio
cluster settings directory. The file is local to the installation and separate
from the shared preset document. If it is absent or unreadable the comparison
shows a notice. A warning appears when the live local inventory has changed.

Schema 1 stores a capture time in `captured` (ISO 8601 with timezone), a
`reference` workstation name, and a `stations` object keyed by lowercase host
name. Each station contains the result of `catalog_comparison.snapshot()`.
Only display names and fingerprints of registry identities and links appear in
the inventory. The report excludes job data, configuration values and secrets.
Refresh the snapshot when comparing a new release. The timestamp identifies
the last inventory capture, independent of workstation uptime or activity.

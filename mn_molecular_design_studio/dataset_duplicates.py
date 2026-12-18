"""Look up incoming identities only within the caller's current Datasets library."""
from __future__ import annotations

import json

from mn_molecular_design_studio import dataset_inventory as inventory, datasets


def matches(database, user, identities, *, by_id=False):
    """Count each identity once across all accessible datasets, and once per matching dataset."""
    if not identities or not database.path.is_file():
        return 0, []
    groups = {g["id"]: g for g in database.groups(user, collection="all", scope="all")
              if datasets.is_dataset(g) or inventory.recorded_project_inputs(g)}
    if not groups:
        return 0, []
    filtered = [key for key, group in groups.items() if inventory.filtered_project_inputs(group)]
    field = "id" if by_id else "fingerprint"
    with database.connection() as connection:
        counts = dict(connection.execute(f"""
            WITH hits AS (
                SELECT mm.group_id,mm.molecule_id
                FROM json_each(?) incoming CROSS JOIN molecules m ON m.{field}=incoming.value
                JOIN molecule_members mm ON mm.molecule_id=m.id
                WHERE mm.group_id IN (SELECT value FROM json_each(?))
                  AND (mm.group_id NOT IN (SELECT value FROM json_each(?)) OR ({inventory.PROJECT_MEMBER}))
            )
            SELECT group_id,count(*) FROM hits GROUP BY group_id
            UNION ALL SELECT NULL,count(DISTINCT molecule_id) FROM hits
        """, (json.dumps(list(set(identities))), json.dumps(list(groups)), json.dumps(filtered))))
    total = counts.pop(None)
    return total, sorted(((groups[gid], count) for gid, count in counts.items()),
                         key=lambda item: (-item[1], item[0]["name"].casefold(), item[0]["id"]))

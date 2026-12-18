// A tab can lose an edit during the debounce or while the server is saving.
// Keep only canvas metadata here. Settings and input records stay on the server.
export function canvasRecord(graph, saved, revision) {
  const savedIds = new Set(saved.nodes.map(node => node.id));
  const nodes = graph.nodes.map(({id, position, data}) => {
    const entry = {id, position, kind: data.kind};
    if (!savedIds.has(id)) {
      // A duplicate may refer to a configured step. Recover that step's saved settings by id.
      const source = saved.nodes.find(node => node.data.kind === data.kind &&
        JSON.stringify(node.data) === JSON.stringify(data));
      if (source) entry.copyOf = source.id;
    }
    return entry;
  });
  return {revision, name: graph.name, nodes, edges: graph.edges, groups: graph.layout_groups || []};
}

export function recoverCanvas(record, saved, revision, catalog) {
  if (!record || !revision || record.revision !== revision || typeof record.name !== 'string'
      || !Array.isArray(record.nodes) || record.nodes.length > 100 || !Array.isArray(record.groups)
      || !Array.isArray(record.edges) || record.edges.length > 250) return null;
  const originals = new Map(saved.nodes.map(node => [node.id, node]));
  const ids = new Set();
  const nodes = [];
  for (const {id, kind, position, copyOf} of record.nodes) {
    if (ids.has(id) || !catalog[kind] || !Number.isFinite(position?.x) || !Number.isFinite(position?.y)) return null;
    ids.add(id);
    const original = originals.get(id) || originals.get(copyOf);
    if (original && original.data.kind !== kind) return null;
    const spec = catalog[kind];
    const data = original?.data || {kind, label: spec.label, params: Object.fromEntries(spec.fields.map(f => [f.name, f.default]))};
    nodes.push({id, type: 'studio', position, data});
  }
  if (record.edges.some(edge => !ids.has(edge.source) || !ids.has(edge.target))) return null;
  return {...saved, name: record.name, nodes, edges: record.edges, layout_groups: record.groups};
}

export function readRecovery(key, graph, revision, catalog) {
  if (!key) return null;
  try {
    const record = JSON.parse(sessionStorage.getItem(key));
    if (!record) return null;
    const recovered = recoverCanvas(record, graph, revision, catalog);
    if (recovered && JSON.stringify(record) !== JSON.stringify(canvasRecord(graph, graph, revision))) return recovered;
    sessionStorage.removeItem(key);
  } catch { /* Storage is optional in private or restricted browser sessions. */ }
  return null;
}

export function writeRecovery(key, record) {
  if (!key) return;
  try {
    if (record) sessionStorage.setItem(key, JSON.stringify(record));
    else sessionStorage.removeItem(key);
  } catch { /* Autosave and explicit Save still work without tab storage. */ }
}

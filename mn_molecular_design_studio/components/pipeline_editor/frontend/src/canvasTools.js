// The canvas also runs over HTTP on teaching LANs, where randomUUID is unavailable.
export function uid() {
  const bytes = crypto.getRandomValues(new Uint8Array(16));
  return Array.from(bytes, byte => byte.toString(16).padStart(2, '0')).join('');
}

export const fitsCanvas = (nodes, edges, extraNodes, extraEdges) =>
  nodes.length + extraNodes <= 100 && edges.length + extraEdges <= 250;

export function missingInputs(nodes, edges, catalog) {
  const wired = new Set(edges.map(edge => edge.target + '/' + (edge.targetHandle || 'in')));
  return nodes.flatMap(node => {
    const ports = catalog[node.data.kind]?.capabilities?.inputs || [];
    return ports.filter(port => port.required && !wired.has(node.id + '/' + port.id))
      .map(port => ({node, port}));
  });
}

export function arrangeNodes(nodes, edges) {
  const incoming = new Map(nodes.map(node => [node.id, []]));
  for (const edge of edges) {
    if (!edge.loop_back) incoming.get(edge.target)?.push(edge.source);
  }
  const levels = new Map();
  function level(id) {
    if (levels.has(id)) return levels.get(id);
    levels.set(id, 0);
    const parents = incoming.get(id) || [];
    const result = parents.length ? 1 + Math.max(...parents.map(level)) : 0;
    levels.set(id, result);
    return result;
  }
  const columns = new Map();
  for (const node of nodes) {
    const column = level(node.id);
    if (!columns.has(column)) columns.set(column, []);
    columns.get(column).push(node);
  }
  const spacing = node => (node.measured?.height || 220) + 52;
  const height = group => group.reduce((sum, node) => sum + spacing(node), 0);
  const total = Math.max(0, ...Array.from(columns.values(), height));
  const positions = new Map();
  for (const [column, group] of columns) {
    let y = 110 + (total - height(group)) / 2;
    group.sort((a, b) => a.position.y - b.position.y || a.id.localeCompare(b.id));
    for (const node of group) {
      positions.set(node.id, {x: 70 + column * 360, y});
      y += spacing(node);
    }
  }
  return nodes.map(node => ({...node, position: positions.get(node.id)}));
}

export function freePosition(position, nodes) {
  const {x} = position;
  let y = position.y;
  // Move past every obstacle in this column, even in a long parallel branch.
  const neighbors = nodes.filter(node => Math.abs(node.position.x - x) < 310)
    .sort((a, b) => a.position.y - b.position.y);
  for (const node of neighbors) {
    const bottom = node.position.y + (node.measured?.height || 220) + 32;
    if (y < bottom && y + 252 > node.position.y) y = bottom;
  }
  return {x, y};
}

// Translate the entire selection together so repeated paste keeps every wire
// in the same relative position and never stacks several copies in one place.
export function pasteOffset(selection, occupied) {
  const box = node => ({
    left: node.position.x, right: node.position.x + (node.measured?.width || 286),
    top: node.position.y, bottom: node.position.y + (node.measured?.height || 220),
  });
  const copies = selection.map(box);
  const x = 36;
  const intervals = [];
  for (const other of occupied.map(box)) {
    for (const copy of copies) {
      if (copy.left + x >= other.right + 32 || copy.right + x <= other.left - 32) continue;
      intervals.push([other.top - copy.bottom - 36, other.bottom - copy.top + 36]);
    }
  }
  let y = 36;
  for (const [start, end] of intervals.sort((a, b) => a[0] - b[0])) {
    if (y < start) break;
    if (y < end) y = Math.ceil(end / 12) * 12;
  }
  return {x, y};
}

export function matchesStep(node, query, catalog, pending) {
  const normalize = value => value.toLowerCase().replaceAll('_', ' ');
  const spec = catalog[node.data.kind];
  const text = normalize([node.data.label, spec?.label, node.data.kind, node.id,
    ...(pending.get(node.id) || [])].join(' '));
  return normalize(query).trim().split(/\s+/).every(word => text.includes(word));
}


// Scope only discovery. Existing steps keep their ports, settings and connections.
export function canAddTool(spec, preset) {
  return Boolean(spec && !spec.hidden && (!preset || preset.nodes.includes(spec.key)));
}

export function libraryTools(catalog, preset, branch) {
  return Object.values(catalog).filter(spec =>
    canAddTool(spec, preset) && (!branch || branch.inlets[spec.key]));
}

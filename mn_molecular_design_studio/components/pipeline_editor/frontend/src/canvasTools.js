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
    if (node.data.enabled === false || node.data.retained_run_dir) return [];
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
  const rows = new Map();
  for (const node of nodes) {
    const rank = level(node.id);
    if (!rows.has(rank)) rows.set(rank, []);
    rows.get(rank).push(node);
  }
  const gap = 64;
  const width = row => row.reduce((sum, node) => sum + nodeSize(node).width, gap * (row.length - 1));
  const widest = Math.max(0, ...Array.from(rows.values(), width));
  const positions = new Map();
  let y = 100;
  for (const rank of [...rows.keys()].sort((a, b) => a - b)) {
    const row = rows.get(rank);
    let x = 70 + (widest - width(row)) / 2;
    row.sort((a, b) => a.position.x - b.position.x || a.position.y - b.position.y || a.id.localeCompare(b.id));
    for (const node of row) {
      positions.set(node.id, {x, y});
      x += nodeSize(node).width + gap;
    }
    y += Math.max(...row.map(node => nodeSize(node).height)) + gap;
  }
  return nodes.map(node => ({...node, position: positions.get(node.id)}));
}

export function nodeSize(node) {
  return {
    width: node.measured?.width || node.width || node.style?.width || 278,
    height: node.measured?.height || node.height || node.style?.height || 220,
  };
}

export function cardsOverlap(nodes) {
  const boxes = nodes.filter(node => node.type !== 'frame' && !node.hidden).map(node => {
    const {x,y} = node.position;
    const {width,height} = nodeSize(node);
    return {x,y,right:x+width,bottom:y+height};
  });
  return boxes.some((a,i) => boxes.some((b,j) =>
    i < j && a.x < b.right && b.x < a.right && a.y < b.bottom && b.y < a.bottom));
}

export function freePosition(position, nodes, size = nodeSize({})) {
  const {x} = position;
  let y = position.y;
  const gap = 32;
  const {width, height} = size;
  const neighbors = nodes.filter(node => x < node.position.x + nodeSize(node).width + gap &&
    x + width + gap > node.position.x)
    .sort((a, b) => a.position.y - b.position.y);
  for (const node of neighbors) {
    const bottom = node.position.y + nodeSize(node).height + gap;
    if (y < bottom && y + height + gap > node.position.y) y = bottom;
  }
  return {x, y};
}

export function nextStepPosition(source, nodes, upstream = false) {
  const {width, height} = nodeSize(source);
  const newWidth = nodeSize({}).width;
  const origin = source.position.x + (width - newWidth) / 2;
  const y = source.position.y + (upstream ? -nodeSize({}).height - 64 : height + 64);
  for (let lane = 0; lane <= nodes.length; lane++) {
    const offset = Math.ceil(lane / 2) * (lane % 2 ? 1 : -1);
    const x = origin + offset * (newWidth + 64);
    if (freePosition({x, y}, nodes).y === y) return {x, y};
  }
  return freePosition({x: origin, y}, nodes);
}

// A row can have several shared outputs. Keep branches of each output
// together, but give separate outputs their own horizontal tracks.
export function wireTracks(nodes, edges) {
  const positions = new Map(nodes.map(node => [node.id, node.position]));
  const rows = new Map(), incoming = new Map(), outgoing = new Map(), tracks = new Map();
  for (const edge of edges) {
    const from = positions.get(edge.source), to = positions.get(edge.target);
    if (!from || !to || edge.loop_back || from.y >= to.y) continue;
    const row = from.y + '/' + to.y;
    const source = edge.source + '/' + (edge.sourceHandle || 'out');
    const target = edge.target + '/' + (edge.targetHandle || 'in');
    if (!rows.has(row)) rows.set(row, new Map());
    const outputs = rows.get(row);
    if (!outputs.has(source)) outputs.set(source, {x:from.x, wires:[]});
    outputs.get(source).wires.push({id:edge.id, source, target});
    outgoing.set(source, (outgoing.get(source) || 0) + 1);
    incoming.set(target, (incoming.get(target) || 0) + 1);
  }
  for (const row of rows.values()) {
    const outputs = [...row.values()].sort((a,b) => a.x - b.x);
    outputs.forEach(({wires}, index) => {
      const fraction = outputs.length === 1 ? .5 : .28 + .44 * index / (outputs.length - 1);
      for (const {id, source, target} of wires) {
        tracks.set(id, {fraction, lane: outputs.length > 1 ? index : null,
          fanOut: outgoing.get(source) > 1, fanIn: incoming.get(target) > 1});
      }
    });
  }
  return tracks;
}

export function downwardWire({sourceX, sourceY, targetX, targetY}, obstacles, fraction = .5) {
  if (targetY <= sourceY) return null;
  const crosses = ([x, y], [nextX, nextY], box) => (
    Math.min(x, nextX) < box.right && Math.max(x, nextX) > box.left &&
    Math.min(y, nextY) < box.bottom && Math.max(y, nextY) > box.top
  );
  const clear = points => points.slice(1).every((point, index) =>
    obstacles.every(box => !crosses(points[index], point, box)));
  const path = points => points.map(([x, y], index) => `${index ? 'L' : 'M'}${x} ${y}`).join('');

  const source = [sourceX, sourceY], target = [targetX, targetY];
  const middleY = sourceY + (targetY - sourceY) * fraction;
  const direct = [source, [sourceX, middleY], [targetX, middleY], target];
  if (clear(direct)) return [path(direct), (sourceX + targetX) / 2, middleY];

  const lead = Math.min(20, (targetY - sourceY) / 3);
  const exitY = sourceY + lead, enterY = targetY - lead;
  const lanes = [...new Set(obstacles.flatMap(box => [box.left, box.right]))];
  const distance = x => Math.abs(x - sourceX) + Math.abs(x - targetX);
  lanes.sort((a, b) => distance(a) - distance(b) || a - b);
  for (const x of lanes) {
    const bypass = [source, [sourceX, exitY], [x, exitY], [x, enterY], [targetX, enterY], target];
    if (clear(bypass)) return [path(bypass), x, middleY];
  }
  return null;
}

export function wireActionAnchor(path, track) {
  // React Flow's square step path can include zero-radius Q commands at bends.
  const points = Array.from(path.matchAll(/[MLQ]([^MLQ]+)/g), ([, coordinates]) =>
    coordinates.trim().split(/[\s,]+/).slice(-2).map(Number));
  const segments = [];
  for (let index = 1; index < points.length; index++) {
    const [x, y] = points[index - 1];
    const [endX, endY] = points[index];
    const dx = endX - x, dy = endY - y;
    const length = Math.abs(dx) + Math.abs(dy);
    if (!length) continue;
    const direction = `${Math.sign(dx)},${Math.sign(dy)}`;
    const previous = segments.at(-1);
    if (previous?.direction === direction) {
      previous.endX = endX;
      previous.endY = endY;
      previous.length += length;
    } else {
      segments.push({x, y, endX, endY, length, direction, horizontal: dy === 0});
    }
  }
  // For a shared destination, put the action on the independent vertical
  // run rather than the shared approach to the port.
  if (track?.fanIn) {
    const stem = segments.filter(s => !s.horizontal && s.length >= 46)
      .sort((a, b) => b.length - a.length)[0];
    if (stem) return {x:stem.x, y:(stem.y + stem.endY) / 2};
  }
  const bridges = segments.filter(segment => segment.horizontal && segment.length >= 24);
  if (track?.fanOut && bridges.length) {
    const branch = bridges.at(-1);
    return {x:branch.endX + Math.sign(branch.x - branch.endX) * Math.min(28, branch.length / 2), y:branch.y};
  }
  const best = (bridges.length ? bridges : segments).reduce((longest, segment) =>
    !longest || segment.length > longest.length ? segment : longest, null);
  return best && {x: (best.x + best.endX) / 2, y: (best.y + best.endY) / 2};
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

// Highlight one hop in each direction without changing the saved graph.
export function stepContext(id, edges) {
  const neighbors = new Set([id]), wires = new Set();
  for (const edge of edges) {
    if (edge.source !== id && edge.target !== id) continue;
    neighbors.add(edge.source);
    neighbors.add(edge.target);
    wires.add(edge.id);
  }
  return {neighbors, wires};
}

export function cardStatus({kind, readiness}) {
  const issue = readiness?.issues?.[0] || '';
  if (!['Invalid','Needs attention'].includes(readiness?.status)) return readiness?.status;
  if (issue.startsWith('Set the docking box center')) return 'Set docking box';
  if (issue.startsWith('Load a target structure')) return 'Choose structure';
  if (issue.startsWith('Choose an available compound set')) return 'Choose compounds';
  if (issue.startsWith('Choose a completed MD job')) return 'Choose MD results';
  if (issue.startsWith('Select a Run output')) return 'Choose results';
  if (issue.startsWith('Select molecules in Database')) return 'Choose proteins';
  if (kind === 'sequence_set_input' && issue.includes('empty sequence')) return 'Choose sequences';
  return readiness.status;
}

export function socketLabel(label, number) {
  if (number < 3) return label;
  return ({'Target structure':'Structure', 'Target sequences':'Target seq.', 'Partner sequences':'Partners',
           'Compound set':'Compounds', 'Reference ligand (SDF)':'Ligand SDF'})[label] || label;
}

// Two short lines remain readable in a fitted overview. Keep requests distinct from results.
export function overviewLines({facts, batching, readiness, count, kind}) {
  const status = readiness?.status;
  if (status === 'Disabled' || status === 'Reusing results') return [status];
  if (status === 'Invalid' || status === 'Needs attention') return [cardStatus({kind, readiness})];
  const {counts = [], settings = []} = facts || {};
  const input = counts[0]?.replace(/sequence–compound pair(s?)/, 'pair$1');
  const batch = batching?.find(text => text.includes('per scheduler batch')) || batching?.[0];
  const batchSize = batch?.match(/^([\d,]+) .*per scheduler batch/)?.[1] ||
    batch?.match(/batch.* · ([\d,]+)$/i)?.[1];
  const design = settings.find(text => text.startsWith('Designs requested'));
  const requested = counts.find(text => text.endsWith('predictions requested') || text.endsWith('prediction requested'));
  const setting = design?.replace('Designs requested · ', 'Designs · ') ||
    requested?.replace(/ predictions? requested$/, ' requested') ||
    (batchSize ? batchSize + ' per batch' : '') ||
    settings[0]?.replace(' per input · ', ' · ');
  const actual = count !== undefined ? count + (count === 1 ? ' candidate' : ' candidates') : '';
  const rule = kind === 'filter' || kind === 'shared_filter';
  return [actual || input || (rule && facts?.name), setting].filter(Boolean);
}

export function pendingSteps(nodes, missing, readiness) {
  const pending = new Map();
  for (const {node, port} of missing) {
    if (!pending.has(node.id)) pending.set(node.id, []);
    pending.get(node.id).push('Connect ' + port.label);
  }
  for (const node of nodes) {
    if (readiness[node.id]?.issues.length) pending.set(node.id, readiness[node.id].issues);
  }
  return pending;
}

// Route each hint to an existing editor. The server still owns readiness and submission.
export function guidedHint(nodes, missing, pending, generalIssues, ready, nextOutput) {
  if (!nodes.length) return null;
  if (missing.length) {
    const {node, port} = missing[0];
    return {action:'connect', id:node.id, label:'Choose source', text:node.data.label+' needs '+port.label+'.'};
  }
  const problem = nodes.find(node => pending.get(node.id)?.length);
  if (problem) return {action:'configure', id:problem.id, label:'Configure '+problem.data.label,
    text:pending.get(problem.id)[0]};
  if (generalIssues.length) return {action:'issues', label:'Show issues', text:generalIssues[0]};
  if (nextOutput) return {action:'append', id:nextOutput.id, port:nextOutput.port,
    label:'Choose next step', text:'Add a compatible step after '+nextOutput.label+'.'};
  if (ready) return {action:'review', label:'Review run', text:'Check inputs and expected work before submitting.'};
  return {action:'steps', label:'Show steps', text:'Use + on an output to add a compatible step.'};
}

// Index displayed names, tile labels and internal keys consistently. Keep word
// boundaries so short aliases cannot match across unrelated metadata fields.
export function searchText(value) {
  return String(value || '').toLowerCase().replace(/[_·\-–—]+/g,' ')
    .replace(/\b(?:alpha\s*fold|af)\s*3\b/g,'af3')
    .replace(/\brf\s*d?\s*4\b/g,'rfd4')
    .replace(/\buni\s*dock\b/g,'unidock')
    .replace(/\brosetta\s*ligand\b/g,'rosettaligand')
    .replace(/\s+/g,' ').trim();
}

export function searchMatches(fields, query) {
  const text = fields.filter(Boolean).map(searchText).join(' ');
  return searchText(query).split(' ').every(word => text.includes(word));
}

export function matchesStep(node, query, catalog, pending) {
  const spec = catalog[node.data.kind];
  return searchMatches([node.data.displayLabel, node.data.label, spec?.label, node.data.kind, node.id,
    node.data.facts?.name, ...(node.data.facts?.settings || []), ...(node.data.batching || []),
    ...(spec?.tile_labels || []), ...(spec?.capabilities?.inputs || []).map(port => port.label),
    ...(pending.get(node.id) || [])], query);
}

// Scope only discovery. Existing steps keep their ports, settings and connections.
export function canAddTool(spec, preset) {
  return Boolean(spec && !spec.hidden && (!preset || preset.nodes.includes(spec.key)));
}

export function canCopySteps(nodes, preset) {
  return !preset || nodes.every(node => preset.nodes.includes(node.data.kind));
}

export function compatibleSources(catalog, wires, targetKind, input) {
  const sources = {};
  for (const spec of Object.values(catalog)) {
    if (spec.hidden) continue;
    const matches = (spec.capabilities?.outputs || []).filter(output =>
      wires[spec.key]?.[output.id]?.[targetKind]?.[input.id] &&
      output.artifact_types.some(type => input.artifact_types.includes(type)));
    if (matches.length) sources[spec.key] = matches;
  }
  return sources;
}

export function toolRank(spec, query) {
  const term = searchText(query);
  const names = [spec.label, ...(spec.tile_labels || [])].map(searchText);
  // A standalone tile may be exposed by multiple nodes with different roles.
  // An exact node name should also win when explaining why it is unavailable.
  if (names[0] === term) return -1;
  if (names.includes(term)) return 0;
  if (names.some(name => name.startsWith(term))) return 1;
  if (names.some(name => name.includes(term)) || searchText(spec.key) === term) return 2;
  return 3;
}

export function libraryTools(catalog, preset, branch) {
  return Object.values(catalog).filter(spec =>
    canAddTool(spec, preset) && (!branch || branch.inlets[spec.key]));
}

export function acceptsTarget(source, kind, matrix) {
  return source.data.kind !== 'target' || source.data.params?.target_input !== 'idr'
    || matrix.sequence_target_steps.includes(kind);
}

export function taskProblem(params, spec, inputs=[]) {
  const task = params?.task_type;
  if (!task || !spec?.molecule_tasks?.length) return '';
  if (!spec.molecule_tasks.includes(task)) {
    return spec.label+' does not support '+task.replaceAll('_','–')+'. Choose another model or edit Molecular inputs.';
  }
  const connected = handle => inputs.some(wire => wire.targetHandle === handle);
  if (spec.requires_target_structure && (params.sequence_file || connected('sequences'))) {
    return spec.label+' needs a fixed target structure. Start from a structure or use the collection as partner sequences.';
  }
  const format = connected('compounds') || params.compound_set_file ? 'smiles' : params.ligand_input_type || 'smiles';
  if (task==='protein_ligand' && spec.ligand_input_formats?.length && !spec.ligand_input_formats.includes(format)) {
    return spec.label+' does not accept '+format.toUpperCase()+' inputs. Choose another model.';
  }
  return '';
}

// Disambiguate repeated steps using canvas order, including unconfigured copies.
export function stepLabels(nodes) {
  const counts = new Map(), labels = new Map();
  for (const {data} of nodes) counts.set(data.label, (counts.get(data.label) || 0) + 1);
  const ordinal = new Map();
  for (const {id,data} of nodes) {
    const number = (ordinal.get(data.label) || 0) + 1;
    ordinal.set(data.label, number);
    labels.set(id, counts.get(data.label) > 1 ? data.label + ' · ' + number : data.label);
  }
  return labels;
}

export function nextIssue(nodes, pending, selected) {
  const index = nodes.findIndex(node => node.id === selected);
  for (let offset=1; offset<nodes.length; offset++) {
    const node = nodes[(index+offset) % nodes.length];
    if (pending.has(node.id)) return node;
  }
}

export function connectionProblem(wire, nodes, edges, catalog, matrix, emittedTypes, replaceId) {
  const {source, target, sourceHandle, targetHandle} = wire;
  if (replaceId) {
    const current = edges.find(e => e.id === replaceId);
    if (!current || current.target !== target || (current.targetHandle || 'in') !== targetHandle)
      return 'This input has changed. Choose a source again.';
    if (current.source === source && (current.sourceHandle || 'out') === sourceHandle)
      return 'These ports are already connected.';
    edges = edges.filter(e => e.id !== replaceId);
  }
  const from = nodes.find(node => node.id === source), to = nodes.find(node => node.id === target);
  if (!from || !to || source === target) return 'Connect two different steps.';
  const a = from.data.kind, b = to.data.kind;
  if (!acceptsTarget(from, b, matrix)) return to.data.label + ' needs a structure instead of a target sequence.';
  if (a === 'cofold_input') {
    const reason = taskProblem(from.data.params, catalog[b], edges.filter(e=>e.target===source));
    if (reason) return reason;
  }
  const input = catalog[b].capabilities.inputs.find(port => port.id === targetHandle);
  if (!input || !matrix.wires[a]?.[sourceHandle]?.[b]?.[targetHandle] ||
      !emittedTypes(from, sourceHandle, edges, nodes).some(type => input.artifact_types.includes(type))) {
    const output = catalog[a]?.capabilities?.outputs?.find(port=>port.id===sourceHandle);
    const needsAssembly = input?.artifact_types.includes('molecule_task') &&
      ['sequence_set_input','compound_set_input','target'].includes(a);
    const hint = needsAssembly ? ' Add Molecular inputs between these steps.' :
      input ? ' Accepts '+input.artifact_types.map(type=>type.replaceAll('_',' ')).join(', ')+'.' : '';
    return (output?.label || from.data.label) + ' cannot supply ' + (input?.label || 'this input') + ' on ' + to.data.label + '.' + hint;
  }
  const occupied = edges.filter(e => e.target === target && (e.targetHandle || 'in') === targetHandle);
  if (occupied.some(e => e.source === source && (e.sourceHandle || 'out') === sourceHandle))
    return 'These ports are already connected.';
  if (occupied.length && !input.multiple) return input.label + ' accepts one wire. Disconnect its current source first.';
  if (matrix.screening_feedback?.join('/') === [a, sourceHandle, b, targetHandle].join('/')) return '';
  const seen = new Set();
  function reachesSource(id) {
    if (id === source) return true;
    if (seen.has(id)) return false;
    seen.add(id);
    return edges.some(e => e.source === id && !e.loop_back && reachesSource(e.target));
  }
  return reachesSource(target) ? 'This connection would create a cycle. Choose an earlier source.' : '';
}


// Keep parallel producers at the same distance from their shared result.
// A short branch must not appear to pass through a longer branch's tool.
export function monitorLayout(nodes, edges) {
  const links = edges.filter(e => !e.loop_back);
  const inverse = links.map(e => ({source:e.target, target:e.source}));
  const arranged = arrangeNodes(nodes, inverse);
  const bottom = Math.max(0, ...arranged.map(n => n.position.y));
  const result = arranged.map(n => ({...n, position:{
    x:n.position.x, y:(bottom - n.position.y) * .8,
  }}));
  const byId = new Map(result.map(n => [n.id,n]));
  for (const n of [...result].sort((a,b) => a.position.y-b.position.y)) {
    const parents = links.filter(e => e.target===n.id).map(e => byId.get(e.source)).filter(Boolean);
    if (!parents.length) continue;
    const x = parents.reduce((sum,p) => sum+p.position.x,0)/parents.length;
    const collision = result.some(peer => peer!==n && peer.position.y===n.position.y &&
      Math.abs(x-peer.position.x) < nodeSize(n).width+24);
    if (!collision) n.position.x=x;
  }
  return result;
}

import {canAddTool, freePosition, nodeSize} from './canvasTools.js';
import {activityFor, selectedSource, sourcesForInput} from './guidedSteps.js';

const families = {
  dock: ['Compare docking methods', 'docking_result'],
  predict: ['Compare prediction models', 'prediction'],
  sequence: ['Compare sequence designers', 'sequence'],
};

// Intersect the actual sockets. An optional template or reference ligand
// cannot stand in for the primary input to a method.
export function comparisonOptions(context, branch, activity, route) {
  const {catalog, matrix, preset} = context;
  const results = catalog.results;
  if (!branch || branch.upstream || !families[activity] || !canAddTool(results, preset) ||
      !results.capabilities.inputs.some(port => port.id === 'in' && port.multiple)) return null;
  const [label, type] = families[activity];
  const assembly = activity === 'predict' ? route : null;
  const methods = [];
  for (const [kind, ports] of Object.entries(assembly?.models || branch.inlets)) {
    const spec = catalog[kind];
    if (ports.length !== 1 || !canAddTool(spec, preset) || spec.screening_stage ||
        activityFor(spec) !== activity) continue;
    const input = ports[0].id;
    const inputs = spec.capabilities.inputs;
    if (activity === 'dock') {
      if (!['target','compounds'].includes(input) ||
          !['target','compounds'].every(id => inputs.some(p => p.id === id))) continue;
    } else if (input !== 'in') continue;
    if (inputs.some(p => p.required && p.id !== input && !(activity === 'dock' &&
        ['target','compounds'].includes(p.id)))) continue;
    const outputs = spec.capabilities.outputs.filter(p => matrix.wires[kind]?.[p.id]?.results?.in === type);
    if (outputs.length === 1) methods.push({spec, input, output:outputs[0].id});
  }
  if (methods.length < 2) return null;
  methods.sort((a,b) => a.spec.label.localeCompare(b.spec.label));
  let shared;
  if (activity === 'dock') {
    const role = methods[0].input === 'target' ? 'compounds' : 'target';
    const input = methods[0].spec.capabilities.inputs.find(port => port.id === role);
    const choices = sourcesForInput(context, methods[0].spec, input).filter(choice =>
      methods.every(({spec}) => matrix.wires[choice.node.data.kind][choice.port.id][spec.key]?.[role]));
    const source = catalog[role === 'target' ? 'target' : 'compound_set_input'];
    const create = canAddTool(source,preset) && methods.every(({spec}) =>
      matrix.wires[source.key]?.out?.[spec.key]?.[role]) ? source : null;
    shared = {input, choices, create};
  }
  return {label, methods, assembly, shared};
}

// Keep parallel branches on one row and Results underneath them, even on a
// populated canvas. Never rearrange existing cards to make room.
export function comparisonSteps(context, branch, options, selection, sourceKey) {
  const {assembly, shared} = options;
  const methods = options.methods.filter(({spec}) => selection.includes(spec.key));
  if (methods.length < 2) return [];
  const {nodes} = context;
  const steps = [];
  const {width, height} = nodeSize({});
  const gap = 64;
  let source = {source:branch.node.id, sourceHandle:branch.port};
  let other;
  const parents = [branch.node];
  if (shared) {
    const choice = selectedSource(shared, sourceKey);
    if (choice) {
      parents.push(choice.node);
      other = {source:choice.node.id,sourceHandle:choice.port.id};
    } else if (sourceKey === 'new' && shared.create) {
      const {x,y} = branch.node.position;
      const position = freePosition({x:x+width+gap,y},nodes);
      parents.push({position});
      steps.push({kind:shared.create.key,position,wires:[]});
      other = {fromStep:0,sourceHandle:'out'};
    } else return [];
    other.targetHandle = shared.input.id;
  }
  if (assembly) {
    for (const wire of assembly.wires.slice(1)) {
      parents.push(nodes.find(n => n.id === wire.source));
    }
  }
  const center = parents.reduce((sum,n) => sum+n.position.x,0)/parents.length;
  let y = Math.max(...parents.map(n => n.position.y+nodeSize(n).height))+gap;
  if (assembly) {
    const position = freePosition({x:center,y},nodes);
    steps.push({kind:assembly.adapter.key,task:assembly.task,position,wires:assembly.wires});
    source = {fromStep:0,sourceHandle:assembly.output.id};
    y = position.y+height+gap;
  }
  // Find the nearest clear row. Prefer a small sideways shift over
  // sending every wire through a crowded graph to its bottom.
  const offsets = methods.map((_,i) => (i-(methods.length-1)/2)*(width+gap));
  const size = {width:width+offsets.at(-1)-offsets[0], height:2*height+gap};
  let row;
  for (let lane=0; lane<=2*nodes.length; lane++) {
    const dx = Math.ceil(lane/2)*(lane%2 ? 1 : -1)*(width+gap);
    if (row && Math.abs(dx) >= row.cost) break;
    const x = center+dx;
    const top = freePosition({x:x+offsets[0],y},nodes,size).y;
    const cost = Math.abs(dx)+top-y;
    if (!row || cost < row.cost) row = {x,y:top,cost};
  }
  const results = [];
  methods.forEach(({spec,input,output},i) => {
    const wires = [{...source,targetHandle:input}];
    if (other) wires.push(other);
    results.push({fromStep:steps.length,sourceHandle:output,targetHandle:'in'});
    steps.push({kind:spec.key,position:{x:row.x+offsets[i],y:row.y},wires});
  });
  steps.push({kind:'results',position:{x:row.x,y:row.y+height+gap},wires:results});
  return steps;
}

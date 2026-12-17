import {acceptsTarget, taskProblem} from './canvasTools.js';

// Discovery groups are display hints. Only registered ports determine eligibility.
export const activities = {
  design:'Design a binder', sequence:'Redesign the sequence', predict:'Predict a complex',
  dock:'Dock compounds', prepare:'Prepare for molecular dynamics', analyze:'Analyze the structure',
  generate:'Generate compounds', simulate:'Run molecular dynamics', assemble:'Assemble molecular inputs',
  filter:'Filter or rank results', collect:'Collect results', other:'Other tools',
};

export function activityFor(spec) {
  const tags = [spec.category, ...(spec.palette?.functions || [])].join(' ').toLowerCase();
  if (spec.key === 'cofold_input') return 'assemble';
  if (spec.key === 'results') return 'collect';
  if (['filter','shared_filter'].includes(spec.key) || tags.includes('collection')) return 'filter';
  if (tags.includes('molecular docking') || spec.key.startsWith('tile_docking_')) return 'dock';
  if (/sequence design|inverse folding/.test(tags)) return 'sequence';
  if (/structure prediction|cofolding/.test(tags)) return 'predict';
  if (/de novo binder design|antibody design|design engine|design pipeline/.test(tags)) return 'design';
  if (/complex preparation|structure preparation/.test(tags)) return 'prepare';
  if (/ligand generation/.test(tags)) return 'generate';
  if (/molecular dynamics/.test(tags)) return 'simulate';
  if (/analysis|detection|scoring|quality|affinity|sampling|binderscope/.test(tags)) return 'analyze';
  return 'other';
}

export function sourcesForInput(context, spec, input) {
  const {nodes, edges, catalog, matrix, emittedTypes} = context;
  return nodes.flatMap(node => {
    const {kind, enabled, params} = node.data;
    const outputs = catalog[kind]?.capabilities?.outputs || [];
    if (enabled === false || !acceptsTarget(node, spec.key, matrix)) return [];
    if (kind === 'cofold_input' && taskProblem(params,spec,
      edges.some(edge => edge.target === node.id && edge.targetHandle === 'compounds'))) return [];
    return outputs.filter(port => matrix.wires[kind]?.[port.id]?.[spec.key]?.[input.id] &&
      emittedTypes(node,port.id,edges,nodes).some(type => input.artifact_types.includes(type)) &&
      matrix.screening_feedback?.join('/') !== [kind,port.id,spec.key,input.id].join('/'))
      .map(port => ({node,port}));
  });
}

// Only suggest wiring independent data inputs. Never choose a second branch
// of results, a reference/optional template or a feedback wire by proximity.
export function companionInputs(context, spec, fixed) {
  const inputs = spec.capabilities.inputs;
  if (!fixed || !['target','compounds'].includes(fixed.id) || spec.key === 'cofold_input') return [];
  const other = inputs.find(input => input.id === (fixed.id === 'target' ? 'compounds' : 'target'));
  if (!other || !inputs.some(input=>input.id==='target' && input.artifact_types.includes('target')) ||
      !inputs.some(input=>input.id==='compounds' && input.artifact_types.includes('compound_set'))) return [];
  const choices = sourcesForInput(context,spec,other);
  return choices.length ? [{input:other, choices}] : [];
}

export function groupActivities(specs, companions) {
  const groups = Object.keys(activities).map(id => {
    const tools = specs.filter(spec=>activityFor(spec)===id);
    const matches = tools.flatMap(spec => companions[spec.key] || []);
    const fit = matches.find(item=>item.choices.length===1);
    return {id,label:activities[id],tools,source:fit?.choices[0].node.data.label};
  });
  return groups.filter(group=>group.tools.length).sort((a,b)=>Number(!!b.source)-Number(!!a.source));
}

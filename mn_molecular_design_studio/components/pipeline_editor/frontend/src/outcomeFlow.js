import {uid} from './canvasTools.js';

export const outputs = {all:['out'],step:['out'],if:['then','else'],while:['matched','remaining'],report:[]};

export function block(kind, x, y, label = 'Report') {
  return {id:'decision-'+uid(), kind, x:Math.round(x), y:Math.round(y),
    ...(['if','while'].includes(kind) ? {test:'attention'} : {}),
    ...(kind==='while' ? {limit:10} : {}),
    ...(kind==='report' ? {label} : {})};
}

export function splitReport(flow, id, kind) {
  const prior = flow.nodes.find(node => node.id === id);
  const gate = block(kind, prior.x, prior.y);
  const other = block('report', prior.x+305, prior.y+108, kind==='if' ? 'Other outcomes' : 'Remaining');
  const moved = {...prior, x:prior.x+305, y:prior.y-90};
  const nodes = flow.nodes.filter(node => node.id!==id).map(node =>
    node.x>=prior.x && node.y>prior.y ? {...node,y:node.y+180} : node);
  const edges = flow.edges.map(edge => edge.target===id ? {...edge,target:gate.id} : edge);
  outputs[kind].forEach((port, i) => edges.push({source:gate.id, port, target:i ? other.id : id}));
  return {nodes:[...nodes,gate,moved,other],edges};
}

export function visibleDecisions(preset) {
  return ['if', 'while', 'report'].filter(kind => !preset?.decisions || preset.decisions.includes(kind));
}

export function starter(x, y, step = '', allowed = visibleDecisions()) {
  const source = block('all',x,y);
  if (step) Object.assign(source,{kind:'step',step});
  if (!allowed.includes('report')) return {nodes:[],edges:[]};
  const report = block('report',x+294,y,allowed.includes('if') ? 'Needs review' : 'Outcomes');
  if (!allowed.includes('if')) return {nodes:[source,report],edges:[{source:source.id,port:'out',target:report.id}]};
  const flow = splitReport({nodes:[source,report],edges:[{source:source.id,port:'out',target:report.id}]},report.id,'if');
  flow.nodes.at(-1).label='Other steps';
  return flow;
}

// Reconnecting an output replaces that one branch. Cycles must never bypass While's bound.
export function connectRoute(flow, {source,sourceHandle:port,target}) {
  const from = flow.nodes.find(node => node.id===source);
  const to = flow.nodes.find(node => node.id===target);
  if (!from || !to || ['all','step'].includes(to.kind) || !outputs[from.kind].includes(port)) return null;
  const edges = flow.edges.filter(edge=>edge.source!==source || edge.port!==port);
  const seen = new Set();
  function reaches(id) {
    if (id===source) return true;
    if (seen.has(id)) return false;
    seen.add(id);
    return edges.some(edge => edge.source===id && reaches(edge.target));
  }
  if (reaches(target)) return null;
  return {...flow,edges:[...edges,{source,port,target}]};
}
